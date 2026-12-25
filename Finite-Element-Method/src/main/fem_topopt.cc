// Topology optimization: minimum-compliance design of elastic structures (SIMP)
//
// Where should a limited amount of material be put so that a structure is as
// stiff as possible under a given load? Divide the design domain into cells and
// give every cell a density 0 <= rho_e <= 1. The problem is
//
//     minimize    c(rho) = f . u(rho)                     (compliance = 2 x strain energy)
//     subject to  K(rho) u = f,
//                 (1/N) sum_e rho_e = V*,                 (volume fraction)
//                 0 <= rho_e <= 1.
//
// SIMP ("solid isotropic material with penalization") makes intermediate
// densities uneconomical by interpolating Young's modulus as
//
//     E(rho) = E_min + rho^p (E_0 - E_min),   p = 3,
//
// so that half-dense material costs half the volume but gives only an eighth of
// the stiffness, and the optimizer is pushed towards black-and-white designs.
//
// On its own the problem is ill-posed: refining the mesh produces ever finer
// members, and the P1 discretization rewards checkerboards. Two standard fixes,
// applied in sequence to the design variables x:
//
//   density filter       rho~_e = sum_f w_ef x_f / sum_f w_ef,   w_ef = max(0, r_min - |c_e - c_f|),
//                        imposes a minimum length scale r_min;
//   Heaviside projection rho_e = [tanh(beta eta) + tanh(beta (rho~_e - eta))]
//                                / [tanh(beta eta) + tanh(beta (1 - eta))],   eta = 1/2,
//                        sharpens the grey transition zone the filter leaves
//                        behind; beta is doubled step by step (continuation).
//
// The gradient follows from the adjoint method. The problem is self-adjoint
// (the adjoint solution is u itself), so
//
//     dc/drho_e = -p rho_e^(p-1) (E_0 - E_min) u_e^T k_e u_e,
//
// with k_e the unit-modulus element stiffness, and the chain rule through the
// projection and the (symmetric) filter gives dc/dx. The design is updated with
// the optimality criteria (OC) method: the fixed-point iteration
//
//     x_e <- x_e * sqrt( -dc/dx_e / (lambda dV/dx_e) ),
//
// clamped to a move limit, with the multiplier lambda found by bisection so
// that the volume constraint holds exactly.
//
// Every iteration solves a full plane-stress elasticity problem whose modulus
// jumps by nine orders of magnitude between solid and void. Jacobi-preconditioned
// CG struggles with that contrast, so the system is solved directly: nodes are
// numbered column by column, which keeps the stiffness matrix inside a band
// of half-width about 2 (n_y + 2), and a banded Cholesky factorization does the
// rest (fem/banded.hpp). The adjoint gradient is checked against central finite
// differences before anything else is run.
//
// Three classical design problems:
//
//   MBB beam    a simply supported beam with a central point load; by symmetry
//               only the right half is computed (u_x = 0 on the symmetry line);
//   cantilever  clamped on the left, point load at mid-height on the right
//               (the Michell-type truss);
//   bridge      a deck (passive, always solid) with a uniform load, pinned at one
//               end and on a roller at the other: the optimizer rediscovers the
//               tied arch, a compression arch hanging the deck from tension rods.

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <format>
#include <functional>
#include <iostream>
#include <string>
#include <vector>

#include "fem/banded.hpp"
#include "fem/gnuplot_io.hpp"
#include "fem/mesh.hpp"
#include "fem/p1.hpp"

namespace {

constexpr double nu = 0.3;
constexpr double E_min = 1e-9;  // E_0 = 1
constexpr double penal = 3.0;
constexpr double eta = 0.5;

using Mat6 = std::array<std::array<double, 6>, 6>;
using Mat36 = std::array<std::array<double, 6>, 3>;

// Plane-stress constitutive matrix (E = 1) acting on (eps_xx, eps_yy, gamma_xy).
constexpr double c0 = 1.0 / (1 - nu * nu);
constexpr std::array<std::array<double, 3>, 3> Cmat = {{{c0, c0 * nu, 0}, {c0 * nu, c0, 0}, {0, 0, c0 * (1 - nu) / 2}}};

// Strain-displacement matrix of a P1 triangle; columns (u_x, u_y) of vertex 0, 1, 2.
Mat36 strain_matrix(const fem::P1Geometry& g) {
    Mat36 B{};
    for (int i = 0; i < 3; ++i) {
        B[0][2 * i] = g.dx[i];
        B[1][2 * i + 1] = g.dy[i];
        B[2][2 * i] = g.dy[i];
        B[2][2 * i + 1] = g.dx[i];
    }
    return B;
}

Mat6 unit_stiffness(const fem::P1Geometry& g) {
    const Mat36 B = strain_matrix(g);
    Mat6 k{};
    for (int a = 0; a < 6; ++a) {
        for (int b = 0; b < 6; ++b) {
            for (int i = 0; i < 3; ++i) {
                for (int j = 0; j < 3; ++j) {
                    k[a][b] += g.area * B[i][a] * Cmat[i][j] * B[j][b];
                }
            }
        }
    }
    return k;
}

// Structured mesh of [0, lx] x [0, ly] whose nodes are numbered column by column,
// node(i, j) = i (ny + 1) + j, so that the stiffness band stays narrow. Cell
// (i, j) has index i ny + j and owns triangles 2 cell and 2 cell + 1.
struct Grid {
    double lx, ly;
    std::size_t nx, ny;
    double h;
    fem::TriMesh mesh;

    Grid(double lx_, double ly_, std::size_t nx_, std::size_t ny_)
        : lx(lx_), ly(ly_), nx(nx_), ny(ny_), h(lx_ / static_cast<double>(nx_)) {
        for (std::size_t i = 0; i <= nx; ++i) {
            for (std::size_t j = 0; j <= ny; ++j) {
                mesh.nodes.push_back({static_cast<double>(i) * h, static_cast<double>(j) * h});
            }
        }
        for (std::size_t i = 0; i < nx; ++i) {
            for (std::size_t j = 0; j < ny; ++j) {
                const std::size_t a = node(i, j), b = node(i + 1, j), c = node(i + 1, j + 1), d = node(i, j + 1);
                mesh.triangles.push_back({a, b, c});
                mesh.triangles.push_back({a, c, d});
            }
        }
        fem::mark_boundary(mesh);
    }

    std::size_t node(std::size_t i, std::size_t j) const { return i * (ny + 1) + j; }
    std::size_t cells() const { return nx * ny; }
    fem::Point centre(std::size_t cell) const {
        const std::size_t i = cell / ny, j = cell % ny;
        return {(static_cast<double>(i) + 0.5) * h, (static_cast<double>(j) + 0.5) * h};
    }
};

struct Problem {
    std::string name;
    double lx, ly;
    std::size_t nx, ny;
    double volfrac;
    double rmin_cells;  // filter radius in cell widths
    // Supports and loads: sets fixed[dof] and f[dof] (dof = 2 node + component).
    std::function<void(const Grid&, std::vector<bool>&, std::vector<double>&)> boundary;
    // Cells that must stay solid.
    std::function<bool(const Grid&, std::size_t)> passive;
};

struct Evaluation {
    double c;                // compliance
    double volume;           // mean physical density
    std::vector<double> dc;  // dc/dx
    std::vector<double> dv;  // dV/dx
};

class TopOpt {
public:
    explicit TopOpt(const Problem& pb)
        : pb_(pb), grid_(pb.lx, pb.ly, pb.nx, pb.ny), ndof_(2 * grid_.mesh.num_nodes()),
          bw_(2 * (pb.ny + 2) + 1), K_(ndof_, bw_), fixed_(ndof_, false), f_(ndof_, 0.0) {
        const fem::TriMesh& m = grid_.mesh;
        for (int t = 0; t < 2; ++t) {
            const fem::Triangle& tri = m.triangles[t];
            ke_[t] = unit_stiffness(fem::p1_geometry(m.nodes[tri[0]], m.nodes[tri[1]], m.nodes[tri[2]]));
        }
        pb_.boundary(grid_, fixed_, f_);
        passive_.resize(grid_.cells());
        for (std::size_t e = 0; e < grid_.cells(); ++e) {
            passive_[e] = pb_.passive && pb_.passive(grid_, e);
        }
        build_filter();
    }

    const Grid& grid() const { return grid_; }
    std::size_t dofs() const { return ndof_; }
    std::size_t bandwidth() const { return bw_; }
    const std::vector<double>& u() const { return u_; }
    bool passive(std::size_t e) const { return passive_[e]; }

    // x -> filtered -> projected physical densities.
    std::vector<double> filtered(const std::vector<double>& x) const {
        std::vector<double> xt(x.size(), 0.0);
        for (std::size_t e = 0; e < x.size(); ++e) {
            for (std::size_t k = nb_ptr_[e]; k < nb_ptr_[e + 1]; ++k) {
                xt[e] += nb_w_[k] * x[nb_[k]];
            }
        }
        return xt;
    }
    std::vector<double> physical(const std::vector<double>& xt, double beta) const {
        std::vector<double> xp(xt.size());
        for (std::size_t e = 0; e < xt.size(); ++e) {
            xp[e] = passive_[e] ? 1.0 : project(xt[e], beta);
        }
        return xp;
    }

    // Objective, constraint and their gradients with respect to x.
    Evaluation evaluate(const std::vector<double>& x, double beta) {
        const std::size_t ne = grid_.cells();
        const std::vector<double> xt = filtered(x);
        const std::vector<double> xp = physical(xt, beta);
        solve_state(xp);

        Evaluation ev{0.0, 0.0, std::vector<double>(ne, 0.0), std::vector<double>(ne, 0.0)};
        for (std::size_t i = 0; i < ndof_; ++i) {
            ev.c += f_[i] * u_[i];
        }
        // Sensitivities with respect to the physical, then the filtered density.
        std::vector<double> dc_t(ne), dv_t(ne);
        for (std::size_t e = 0; e < ne; ++e) {
            ev.volume += xp[e] / static_cast<double>(ne);
            if (passive_[e]) {
                dc_t[e] = dv_t[e] = 0.0;
                continue;
            }
            const double dp = project_derivative(xt[e], beta);
            dc_t[e] = -penal * std::pow(xp[e], penal - 1) * (1.0 - E_min) * cell_energy(e) * dp;
            dv_t[e] = dp / static_cast<double>(ne);
        }
        // Transpose of the filter: the normalized weights are not symmetric, so
        // scatter from every e to its neighbours f.
        for (std::size_t e = 0; e < ne; ++e) {
            for (std::size_t k = nb_ptr_[e]; k < nb_ptr_[e + 1]; ++k) {
                ev.dc[nb_[k]] += nb_w_[k] * dc_t[e];
                ev.dv[nb_[k]] += nb_w_[k] * dv_t[e];
            }
        }
        return ev;
    }

    // Optimality-criteria update with bisection on the volume multiplier.
    std::vector<double> oc_update(const std::vector<double>& x, const Evaluation& ev, double beta,
                                  double move) const {
        const std::size_t ne = x.size();
        std::vector<double> xn(ne);
        double l1 = 0.0, l2 = 1e9;
        while ((l2 - l1) / (l1 + l2) > 1e-9) {
            const double lmid = 0.5 * (l1 + l2);
            for (std::size_t e = 0; e < ne; ++e) {
                if (passive_[e]) {
                    xn[e] = 1.0;
                    continue;
                }
                const double be = std::max(0.0, -ev.dc[e]) / (lmid * std::max(ev.dv[e], 1e-30));
                const double cand = x[e] * std::sqrt(be);
                xn[e] = std::clamp(cand, std::max(0.0, x[e] - move), std::min(1.0, x[e] + move));
            }
            const std::vector<double> xp = physical(filtered(xn), beta);
            double vol = 0.0;
            for (double v : xp) {
                vol += v;
            }
            (vol / static_cast<double>(ne) > pb_.volfrac ? l1 : l2) = lmid;
        }
        return xn;
    }

    // Strain of the solid material (E = 1 stress) on triangle t.
    std::array<double, 3> triangle_stress(std::size_t t) const {
        const fem::TriMesh& m = grid_.mesh;
        const fem::Triangle& tri = m.triangles[t];
        const Mat36 B = strain_matrix(fem::p1_geometry(m.nodes[tri[0]], m.nodes[tri[1]], m.nodes[tri[2]]));
        std::array<double, 3> eps{}, sig{};
        for (int i = 0; i < 3; ++i) {
            for (int a = 0; a < 6; ++a) {
                eps[i] += B[i][a] * u_[2 * tri[a / 2] + a % 2];
            }
        }
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                sig[i] += Cmat[i][j] * eps[j];
            }
        }
        return sig;
    }

private:
    static double project(double v, double beta) {
        return (std::tanh(beta * eta) + std::tanh(beta * (v - eta))) /
               (std::tanh(beta * eta) + std::tanh(beta * (1 - eta)));
    }
    static double project_derivative(double v, double beta) {
        const double th = std::tanh(beta * (v - eta));
        return beta * (1 - th * th) / (std::tanh(beta * eta) + std::tanh(beta * (1 - eta)));
    }

    void build_filter() {
        const auto nx = static_cast<long>(grid_.nx), ny = static_cast<long>(grid_.ny);
        const double r = pb_.rmin_cells;
        const long reach = static_cast<long>(std::ceil(r)) - 1;
        nb_ptr_.push_back(0);
        for (long i = 0; i < nx; ++i) {
            for (long j = 0; j < ny; ++j) {
                double sum = 0.0;
                const std::size_t start = nb_.size();
                for (long ii = std::max(0L, i - reach); ii <= std::min(nx - 1, i + reach); ++ii) {
                    for (long jj = std::max(0L, j - reach); jj <= std::min(ny - 1, j + reach); ++jj) {
                        const double w = r - std::hypot(static_cast<double>(ii - i), static_cast<double>(jj - j));
                        if (w > 0) {
                            nb_.push_back(static_cast<std::size_t>(ii * ny + jj));
                            nb_w_.push_back(w);
                            sum += w;
                        }
                    }
                }
                for (std::size_t k = start; k < nb_.size(); ++k) {
                    nb_w_[k] /= sum;
                }
                nb_ptr_.push_back(nb_.size());
            }
        }
    }

    std::array<std::size_t, 6> triangle_dofs(std::size_t t) const {
        const fem::Triangle& tri = grid_.mesh.triangles[t];
        return {2 * tri[0], 2 * tri[0] + 1, 2 * tri[1], 2 * tri[1] + 1, 2 * tri[2], 2 * tri[2] + 1};
    }

    void solve_state(const std::vector<double>& xp) {
        K_.clear();
        for (std::size_t e = 0; e < grid_.cells(); ++e) {
            const double E = E_min + std::pow(xp[e], penal) * (1.0 - E_min);
            for (std::size_t t = 2 * e; t < 2 * e + 2; ++t) {
                const std::array<std::size_t, 6> d = triangle_dofs(t);
                const Mat6& k = ke_[t % 2];
                for (int a = 0; a < 6; ++a) {
                    if (fixed_[d[a]]) {
                        continue;
                    }
                    for (int b = 0; b < 6; ++b) {
                        if (!fixed_[d[b]]) {
                            K_.add(d[a], d[b], E * k[a][b]);
                        }
                    }
                }
            }
        }
        for (std::size_t i = 0; i < ndof_; ++i) {
            if (fixed_[i]) {
                K_.add(i, i, 1.0);
            }
        }
        K_.factorize();
        u_ = f_;
        K_.solve(u_);
    }

    // u_e^T k_e u_e summed over the two triangles of a cell (unit modulus).
    double cell_energy(std::size_t e) const {
        double s = 0.0;
        for (std::size_t t = 2 * e; t < 2 * e + 2; ++t) {
            const std::array<std::size_t, 6> d = triangle_dofs(t);
            const Mat6& k = ke_[t % 2];
            for (int a = 0; a < 6; ++a) {
                for (int b = 0; b < 6; ++b) {
                    s += u_[d[a]] * k[a][b] * u_[d[b]];
                }
            }
        }
        return s;
    }

    Problem pb_;
    Grid grid_;
    std::size_t ndof_;
    std::size_t bw_;
    fem::BandMatrix K_;
    std::array<Mat6, 2> ke_{};
    std::vector<bool> fixed_;
    std::vector<double> f_;
    std::vector<double> u_;
    std::vector<bool> passive_;
    std::vector<std::size_t> nb_ptr_, nb_;
    std::vector<double> nb_w_;
};

// Physical density per cell as a regular grid of cell centres for `with image`.
void write_density(std::ostream& out, const Grid& g, const std::vector<double>& xp) {
    for (std::size_t j = 0; j < g.ny; ++j) {
        for (std::size_t i = 0; i < g.nx; ++i) {
            const fem::Point c = g.centre(i * g.ny + j);
            out << c.x << ' ' << c.y << ' ' << xp[i * g.ny + j] << '\n';
        }
        out << '\n';
    }
}

// Signed principal stress of largest magnitude: negative in compression.
double dominant_principal(const std::array<double, 3>& s) {
    const double m = 0.5 * (s[0] + s[1]);
    const double r = std::hypot(0.5 * (s[0] - s[1]), s[2]);
    return std::abs(m + r) >= std::abs(m - r) ? m + r : m - r;
}

struct Outcome {
    std::size_t iterations;
    double compliance;
    double volume;
    double grey;
    double seconds;
    double sigma_scale;  // 98th percentile of |dominant principal stress| over solid cells
    double plate;        // compliance of a uniform plate of the same mass
};

Outcome optimize(const Problem& pb, bool record_frames) {
    const auto start = std::chrono::steady_clock::now();
    TopOpt opt(pb);
    const Grid& g = opt.grid();
    const std::size_t ne = g.cells();
    // Reference: the full solid domain. A uniform plate of the same mass is
    // V* times thinner, so its compliance is c_solid / V*.
    const double plate = opt.evaluate(std::vector<double>(ne, 1.0), 1.0).c / pb.volfrac;
    std::vector<double> x(ne);
    for (std::size_t e = 0; e < ne; ++e) {
        x[e] = opt.passive(e) ? 1.0 : pb.volfrac;
    }

    auto hist = fem::open_output("results/topopt_" + pb.name + "_history.dat");
    hist << "# iter  compliance  volume  change  beta  grey_measure\n";
    std::ofstream frames;
    std::vector<std::array<double, 3>> frame_meta;  // iteration, beta, compliance
    if (record_frames) {
        frames = fem::open_output("results/topopt_" + pb.name + "_frames.dat");
        frames.precision(3);
    }

    constexpr double beta_max = 32.0;
    constexpr std::size_t max_stage = 50;
    constexpr double move = 0.2;
    double beta = 1.0;
    std::size_t iter = 0, stage_iter = 0;
    Evaluation ev{};
    std::vector<double> xp;
    double grey = 1.0;
    std::vector<double> compliance;
    for (;;) {
        ++iter;
        ++stage_iter;
        ev = opt.evaluate(x, beta);
        const std::vector<double> xn = opt.oc_update(x, ev, beta, move);
        double change = 0.0;
        for (std::size_t e = 0; e < ne; ++e) {
            change = std::max(change, std::abs(xn[e] - x[e]));
        }
        xp = opt.physical(opt.filtered(x), beta);
        grey = 0.0;
        for (double v : xp) {
            grey += 4.0 * v * (1.0 - v) / static_cast<double>(ne);
        }
        hist << iter << ' ' << ev.c << ' ' << ev.volume << ' ' << change << ' ' << beta << ' ' << grey << '\n';
        if (record_frames && (iter <= 20 || iter % 3 == 0)) {
            frames << "# iteration " << iter << '\n';
            write_density(frames, g, xp);
            frames << '\n';
            frame_meta.push_back({static_cast<double>(iter), beta, ev.c});
        }
        // A stage ends when the design has settled, when the objective has
        // stopped improving (the OC update keeps flipping a few cells near the
        // boundary of the structure at large beta), or after max_stage steps.
        compliance.push_back(ev.c);
        const bool flat = stage_iter > 15 &&
                          std::abs(ev.c - compliance[compliance.size() - 11]) < 1e-3 * ev.c;
        const bool stalled = change < 0.01 || flat || stage_iter >= max_stage;
        if (stalled && beta >= beta_max) {
            break;
        }
        x = xn;
        if (stalled) {
            beta *= 2.0;
            stage_iter = 0;
        }
    }

    // Final design: density, stresses in the solid, metadata for the plots.
    {
        auto out = fem::open_output("results/topopt_" + pb.name + "_density.dat");
        out.precision(4);
        write_density(out, g, xp);
    }
    std::vector<double> mags;
    {
        auto out = fem::open_output("results/topopt_" + pb.name + "_stress.dat");
        out.precision(5);
        const fem::TriMesh& m = g.mesh;
        for (std::size_t t = 0; t < m.triangles.size(); ++t) {
            if (xp[t / 2] < 0.5) {
                continue;
            }
            const double s = dominant_principal(opt.triangle_stress(t));
            mags.push_back(std::abs(s));
            const fem::Triangle& tri = m.triangles[t];
            const fem::Point &p0 = m.nodes[tri[0]], &p1 = m.nodes[tri[1]], &p2 = m.nodes[tri[2]];
            out << p0.x << ' ' << p0.y << ' ' << s << '\n'
                << p1.x << ' ' << p1.y << ' ' << s << "\n\n"
                << p2.x << ' ' << p2.y << ' ' << s << '\n'
                << p2.x << ' ' << p2.y << ' ' << s << "\n\n\n";
        }
    }
    std::sort(mags.begin(), mags.end());
    const double sigma_scale = mags.empty() ? 1.0 : mags[mags.size() * 98 / 100];

    if (record_frames) {
        auto meta = fem::open_output("results/topopt_" + pb.name + "_frames.gp");
        meta << "nframes = " << frame_meta.size() << '\n';
        for (const char* name : {"fit", "fbeta", "fc"}) {
            meta << "array " << name << "[" << frame_meta.size() << "]\n";
        }
        for (std::size_t k = 0; k < frame_meta.size(); ++k) {
            meta << "fit[" << k + 1 << "] = " << frame_meta[k][0] << "; fbeta[" << k + 1
                 << "] = " << frame_meta[k][1] << "; fc[" << k + 1 << "] = " << frame_meta[k][2] << '\n';
        }
    }

    const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    auto meta = fem::open_output("results/topopt_" + pb.name + "_meta.gp");
    meta << pb.name << "_lx = " << pb.lx << '\n'
         << pb.name << "_ly = " << pb.ly << '\n'
         << pb.name << "_vol = " << pb.volfrac << '\n'
         << pb.name << "_c = " << ev.c << '\n'
         << pb.name << "_iter = " << iter << '\n'
         << pb.name << "_smax = " << sigma_scale << '\n';
    return {iter, ev.c, ev.volume, grey, seconds, sigma_scale, plate};
}

// Adjoint gradient against central differences on a small MBB problem with a
// non-uniform design and a sharp projection, so every link of the chain
// (projection, filter transpose, SIMP, the state solve) is exercised.
void gradient_check(const Problem& mbb) {
    Problem small = mbb;
    small.nx = 24;
    small.ny = 8;
    TopOpt opt(small);
    const std::size_t ne = opt.grid().cells();
    std::vector<double> x(ne);
    unsigned long long s = 12345;
    for (double& v : x) {
        s = s * 6364136223846793005ULL + 1442695040888963407ULL;
        v = 0.2 + 0.6 * static_cast<double>(s >> 11) / 9007199254740992.0;
    }
    const double beta = 4.0;
    const Evaluation ev = opt.evaluate(x, beta);
    double err_c = 0.0, err_v = 0.0, max_c = 0.0, max_v = 0.0;
    for (std::size_t e = 0; e < ne; e += 7) {
        constexpr double d = 1e-6;
        std::vector<double> xp = x, xm = x;
        xp[e] += d;
        xm[e] -= d;
        const Evaluation ep = opt.evaluate(xp, beta);
        const Evaluation em = opt.evaluate(xm, beta);
        const double fd_c = (ep.c - em.c) / (2 * d);
        const double fd_v = (ep.volume - em.volume) / (2 * d);
        err_c = std::max(err_c, std::abs(fd_c - ev.dc[e]));
        err_v = std::max(err_v, std::abs(fd_v - ev.dv[e]));
        max_c = std::max(max_c, std::abs(ev.dc[e]));
        max_v = std::max(max_v, std::abs(ev.dv[e]));
    }
    std::cout << std::format(
        "gradient check (24 x 8 MBB, beta = {}, {} variables): max |adjoint - finite difference| / max |adjoint|"
        " = {:.2e} (compliance), {:.2e} (volume)\n\n",
        beta, (ne + 6) / 7, err_c / max_c, err_v / max_v);
}

}  // namespace

int main() {
    // MBB half-beam: x = 0 is the symmetry line, the support sits at the bottom
    // right corner and the load P = 1 (half of it here) at the top of x = 0.
    const Problem mbb{
        "mbb", 3.0, 1.0, 180, 60, 0.5, 2.5,
        [](const Grid& g, std::vector<bool>& fixed, std::vector<double>& f) {
            for (std::size_t j = 0; j <= g.ny; ++j) {
                fixed[2 * g.node(0, j)] = true;
            }
            fixed[2 * g.node(g.nx, 0) + 1] = true;
            f[2 * g.node(0, g.ny) + 1] = -0.5;
        },
        nullptr};

    // Cantilever: clamped at x = 0, unit load at the middle of x = lx.
    const Problem cantilever{
        "cantilever", 2.0, 1.0, 120, 60, 0.4, 2.5,
        [](const Grid& g, std::vector<bool>& fixed, std::vector<double>& f) {
            for (std::size_t j = 0; j <= g.ny; ++j) {
                fixed[2 * g.node(0, j)] = fixed[2 * g.node(0, j) + 1] = true;
            }
            f[2 * g.node(g.nx, g.ny / 2) + 1] = -1.0;
        },
        nullptr};

    // Bridge: the two bottom rows of cells form a solid deck carrying a uniform
    // load of total 1; pinned at the left end, roller at the right end.
    const Problem bridge{
        "bridge", 4.0, 1.6, 160, 64, 0.2, 2.5,
        [](const Grid& g, std::vector<bool>& fixed, std::vector<double>& f) {
            for (std::size_t i = 0; i <= 2; ++i) {
                fixed[2 * g.node(i, 0)] = fixed[2 * g.node(i, 0) + 1] = true;
                fixed[2 * g.node(g.nx - i, 0) + 1] = true;
            }
            for (std::size_t i = 0; i <= g.nx; ++i) {
                const double w = (i == 0 || i == g.nx) ? 0.5 : 1.0;
                f[2 * g.node(i, 0) + 1] = -w / static_cast<double>(g.nx);
            }
        },
        [](const Grid& g, std::size_t cell) { return cell % g.ny < 2; }};

    std::cout << std::format(
        "Minimum-compliance topology optimization: SIMP p = {}, E_min = {:g}, nu = {}, density filter + "
        "Heaviside projection (beta = 1 ... 32)\n\n",
        penal, E_min, nu);
    gradient_check(mbb);

    std::cout << std::format("{:>11} {:>9} {:>7} {:>5} {:>6} {:>7} {:>12} {:>8} {:>7} {:>11} {:>8}\n", "problem",
                             "mesh", "dofs", "band", "V*", "iters", "compliance", "volume", "grey", "plate c", "time [s]");
    for (const Problem* pb : {&mbb, &cantilever, &bridge}) {
        const TopOpt probe(*pb);
        const Outcome r = optimize(*pb, pb == &mbb);
        std::cout << std::format(
            "{:>11} {:>4} x {:<3} {:>7} {:>5} {:>6.2f} {:>7} {:>12.5f} {:>8.4f} {:>7.4f} {:>11.5f} {:>8.1f}\n", pb->name,
            pb->nx, pb->ny, probe.dofs(), probe.bandwidth(), pb->volfrac, r.iterations, r.compliance, r.volume, r.grey,
            r.plate, r.seconds);
    }
    std::cout << "\nData written to results/topopt_*\n";
    return 0;
}
