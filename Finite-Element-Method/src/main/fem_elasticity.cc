// Linear elasticity: a cantilever beam under an end shear load (plane stress)
//
//     -div sigma(u) = 0                in  Omega = (0, L) x (-D/2, D/2),
//     sigma = C : eps(u),   eps(u) = (grad u + grad u^T) / 2,
//
// with Young's modulus E and Poisson ratio nu. The beam is held at x = 0, loaded
// by a parabolic shear traction of resultant P at x = L, and free on top and
// bottom. For exactly this loading Timoshenko and Goodier give a closed-form
// solution of the full 2D elasticity equations,
//
//     u_x = -P y / (6 E I) [ (6L - 3x) x + (2 + nu)(y^2 - D^2/4) ],
//     u_y =  P / (6 E I) [ 3 nu y^2 (L - x) + (4 + 5 nu) D^2 x / 4 + (3L - x) x^2 ],
//     sigma_xx = -P (L - x) y / I,   sigma_yy = 0,   sigma_xy = P (D^2/4 - y^2) / (2I),
//
// I = D^3 / 12, so the program prescribes that displacement on x = 0 and that
// traction on x = L and measures the true error. Its tip deflection is the
// Euler-Bernoulli value P L^3 / (3 E I) plus a shear correction.
//
// The unknowns are the two displacement components at every node of a P1 mesh.
// On a triangle the strain is constant, eps = B u_T, and the element stiffness
// is |T| B^T C B. Linear triangles are much too stiff in bending ("shear
// locking"): on coarse meshes the beam deflects far less than it should, and
// the error only becomes small once each element is small compared with D.

#include <array>
#include <cmath>
#include <format>
#include <iostream>
#include <vector>

#include "fem/gnuplot_io.hpp"
#include "fem/mesh.hpp"
#include "fem/p1.hpp"
#include "fem/sparse.hpp"

namespace {

constexpr double E = 1000.0, nu = 0.3;
constexpr double L = 5.0, D = 1.0;
constexpr double P = -1.0;  // downward
constexpr double I = D * D * D / 12.0;

fem::Point u_exact(const fem::Point& p) {
    const double x = p.x, y = p.y;
    return {-P * y / (6 * E * I) * ((6 * L - 3 * x) * x + (2 + nu) * (y * y - D * D / 4)),
            P / (6 * E * I) * (3 * nu * y * y * (L - x) + (4 + 5 * nu) * D * D * x / 4 + (3 * L - x) * x * x)};
}

std::array<double, 3> stress_exact(const fem::Point& p) {
    return {-P * (L - p.x) * p.y / I, 0.0, P / (2 * I) * (D * D / 4 - p.y * p.y)};
}

// Plane-stress constitutive matrix acting on (eps_xx, eps_yy, gamma_xy).
constexpr double c0 = E / (1 - nu * nu);
constexpr std::array<std::array<double, 3>, 3> Cmat = {{{c0, c0 * nu, 0}, {c0 * nu, c0, 0}, {0, 0, c0 * (1 - nu) / 2}}};

std::array<double, 3> stress_of_strain(const std::array<double, 3>& e) {
    std::array<double, 3> s{};
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            s[i] += Cmat[i][j] * e[j];
        }
    }
    return s;
}

// Strain (eps_xx, eps_yy, gamma_xy) of the P1 displacement on one triangle.
std::array<double, 3> element_strain(const fem::P1Geometry& g, const fem::Triangle& t, const std::vector<double>& u) {
    std::array<double, 3> e{};
    for (int i = 0; i < 3; ++i) {
        const double ux = u[2 * t[i]];
        const double uy = u[2 * t[i] + 1];
        e[0] += g.dx[i] * ux;
        e[1] += g.dy[i] * uy;
        e[2] += g.dy[i] * ux + g.dx[i] * uy;
    }
    return e;
}

double von_mises(const std::array<double, 3>& s) {
    return std::sqrt(s[0] * s[0] - s[0] * s[1] + s[1] * s[1] + 3 * s[2] * s[2]);
}

struct Result {
    fem::TriMesh mesh;
    std::vector<double> u;  // interleaved (u_x, u_y) per node
    double l2;              // ||u - u_h||_L2
    double energy;          // sqrt( int (sigma - sigma_h) : (eps - eps_h) )
    double tip;             // u_y at (L, 0)
    std::size_t iterations;
};

Result solve(std::size_t ny) {
    Result r{fem::rectangle_mesh(0.0, L, -D / 2, D / 2, 5 * ny, ny), {}, 0, 0, 0, 0};
    const fem::TriMesh& mesh = r.mesh;
    const std::size_t nn = mesh.num_nodes();
    const std::size_t ndof = 2 * nn;

    std::vector<fem::Triplet> Kt;
    Kt.reserve(36 * mesh.triangles.size());
    for (const fem::Triangle& t : mesh.triangles) {
        const fem::P1Geometry g = fem::p1_geometry(mesh.nodes[t[0]], mesh.nodes[t[1]], mesh.nodes[t[2]]);
        // B is 3 x 6: columns (u_x, u_y) of vertex 0, 1, 2.
        std::array<std::array<double, 6>, 3> B{};
        for (int i = 0; i < 3; ++i) {
            B[0][2 * i] = g.dx[i];
            B[1][2 * i + 1] = g.dy[i];
            B[2][2 * i] = g.dy[i];
            B[2][2 * i + 1] = g.dx[i];
        }
        for (int a = 0; a < 6; ++a) {
            for (int b = 0; b < 6; ++b) {
                double kab = 0.0;
                for (int i = 0; i < 3; ++i) {
                    for (int j = 0; j < 3; ++j) {
                        kab += B[i][a] * Cmat[i][j] * B[j][b];
                    }
                }
                Kt.push_back({2 * t[a / 2] + a % 2, 2 * t[b / 2] + b % 2, g.area * kab});
            }
        }
    }

    // Traction on x = L, integrated with 2-point Gauss on each edge (exact here).
    std::vector<double> rhs(ndof, 0.0);
    for (const fem::Edge& e : fem::mesh_edges(mesh)) {
        const fem::Point& a = mesh.nodes[e.a];
        const fem::Point& b = mesh.nodes[e.b];
        if (!e.on_boundary() || std::abs(a.x - L) > 1e-12 || std::abs(b.x - L) > 1e-12) {
            continue;
        }
        const double len = std::abs(b.y - a.y);
        for (double s : {0.5 - 0.5 / std::sqrt(3.0), 0.5 + 0.5 / std::sqrt(3.0)}) {
            const fem::Point q{L, a.y + s * (b.y - a.y)};
            const std::array<double, 3> sig = stress_exact(q);  // traction = sigma n, n = (1, 0)
            for (auto [node, phi] : {std::pair{e.a, 1.0 - s}, std::pair{e.b, s}}) {
                rhs[2 * node] += 0.5 * len * phi * sig[0];
                rhs[2 * node + 1] += 0.5 * len * phi * sig[2];
            }
        }
    }

    std::vector<bool> fixed(ndof, false);
    std::vector<double> g(ndof, 0.0);
    for (std::size_t i = 0; i < nn; ++i) {
        if (std::abs(mesh.nodes[i].x) < 1e-12) {
            const fem::Point ue = u_exact(mesh.nodes[i]);
            fixed[2 * i] = fixed[2 * i + 1] = true;
            g[2 * i] = ue.x;
            g[2 * i + 1] = ue.y;
        }
    }
    const fem::CsrMatrix A = fem::apply_dirichlet(ndof, Kt, fixed, g, rhs);
    const fem::SolveResult sr = fem::solve_pcg(A, rhs, r.u, 1e-12);
    if (!sr.converged) {
        std::cerr << "warning: CG did not converge for ny = " << ny << '\n';
    }
    r.iterations = sr.iterations;

    // Errors with the degree-5 rule.
    for (const fem::Triangle& t : mesh.triangles) {
        const fem::Point& p0 = mesh.nodes[t[0]];
        const fem::Point& p1 = mesh.nodes[t[1]];
        const fem::Point& p2 = mesh.nodes[t[2]];
        const fem::P1Geometry geo = fem::p1_geometry(p0, p1, p2);
        const std::array<double, 3> eh = element_strain(geo, t, r.u);
        const std::array<double, 3> sh = stress_of_strain(eh);
        for (const fem::TriQuadPoint& q : fem::tri_rule_degree5()) {
            const fem::Point p = fem::bary_to_point(q.bary, p0, p1, p2);
            const fem::Point ue = u_exact(p);
            double uhx = 0.0, uhy = 0.0;
            for (int i = 0; i < 3; ++i) {
                uhx += q.bary[i] * r.u[2 * t[i]];
                uhy += q.bary[i] * r.u[2 * t[i] + 1];
            }
            const std::array<double, 3> se = stress_exact(p);
            // eps from sigma through the compliance (plane stress).
            const std::array<double, 3> ee = {(se[0] - nu * se[1]) / E, (se[1] - nu * se[0]) / E,
                                              2 * (1 + nu) / E * se[2]};
            const double w = q.weight * geo.area;
            r.l2 += w * ((ue.x - uhx) * (ue.x - uhx) + (ue.y - uhy) * (ue.y - uhy));
            for (int k = 0; k < 3; ++k) {
                r.energy += w * (se[k] - sh[k]) * (ee[k] - eh[k]);
            }
        }
    }
    r.l2 = std::sqrt(r.l2);
    r.energy = std::sqrt(r.energy);
    for (std::size_t i = 0; i < nn; ++i) {
        if (std::abs(mesh.nodes[i].x - L) < 1e-12 && std::abs(mesh.nodes[i].y) < 1e-12) {
            r.tip = r.u[2 * i + 1];
        }
    }
    return r;
}

// Deformed configuration (displacements magnified by scale), each triangle
// coloured by its own von Mises stress.
void write_deformed(const std::string& path, const Result& r, double scale) {
    auto out = fem::open_output(path);
    const fem::TriMesh& mesh = r.mesh;
    for (const fem::Triangle& t : mesh.triangles) {
        const fem::P1Geometry g = fem::p1_geometry(mesh.nodes[t[0]], mesh.nodes[t[1]], mesh.nodes[t[2]]);
        const double vm = von_mises(stress_of_strain(element_strain(g, t, r.u)));
        std::array<fem::Point, 3> p;
        for (int i = 0; i < 3; ++i) {
            p[i] = {mesh.nodes[t[i]].x + scale * r.u[2 * t[i]], mesh.nodes[t[i]].y + scale * r.u[2 * t[i] + 1]};
        }
        out << p[0].x << ' ' << p[0].y << ' ' << vm << '\n'
            << p[1].x << ' ' << p[1].y << ' ' << vm << "\n\n"
            << p[2].x << ' ' << p[2].y << ' ' << vm << '\n'
            << p[2].x << ' ' << p[2].y << ' ' << vm << "\n\n\n";
    }
}

}  // namespace

int main() {
    const double tip_exact = u_exact({L, 0.0}).y;
    const double tip_beam = P * L * L * L / (3 * E * I);
    std::cout << std::format(
        "Cantilever, plane stress, P1:  L = {}, D = {}, E = {}, nu = {}, P = {}\n"
        "exact tip deflection {:.6f}  (Euler-Bernoulli {:.6f}, shear correction {:+.6f})\n\n",
        L, D, E, nu, P, tip_exact, tip_beam, tip_exact - tip_beam);
    std::cout << std::format("{:>9} {:>7} {:>12} {:>6} {:>12} {:>6} {:>11} {:>8} {:>7}\n", "mesh", "dofs",
                             "L2 error", "rate", "energy err", "rate", "tip", "tip/ex", "CG its");

    auto conv = fem::open_output("results/elasticity_convergence.dat");
    conv << "# h  dofs  L2_error  energy_error  tip  tip/tip_exact\n";
    double prev_l2 = 0.0, prev_en = 0.0;
    for (std::size_t ny = 2; ny <= 64; ny *= 2) {
        const Result r = solve(ny);
        const double h = D / static_cast<double>(ny);
        const std::string rl = prev_l2 > 0 ? std::format("{:6.2f}", std::log2(prev_l2 / r.l2)) : "     -";
        const std::string re = prev_en > 0 ? std::format("{:6.2f}", std::log2(prev_en / r.energy)) : "     -";
        std::cout << std::format("{:>4} x {:<3} {:>7} {:>12.4e} {} {:>12.4e} {} {:>11.6f} {:>8.4f} {:>7}\n",
                                 5 * ny, ny, 2 * r.mesh.num_nodes(), r.l2, rl, r.energy, re, r.tip,
                                 r.tip / tip_exact, r.iterations);
        conv << h << ' ' << 2 * r.mesh.num_nodes() << ' ' << r.l2 << ' ' << r.energy << ' ' << r.tip << ' '
             << r.tip / tip_exact << '\n';
        prev_l2 = r.l2;
        prev_en = r.energy;

        if (ny == 8) {
            constexpr double scale = 2.0;
            write_deformed("results/elasticity_deformed.dat", r, scale);
            fem::write_mesh_edges("results/elasticity_mesh.dat", r.mesh);
            // Exact centreline deflection, magnified by the same factor.
            auto line = fem::open_output("results/elasticity_centreline.dat");
            line << "# x  x+s*ux  s*uy (exact, y = 0)   u_y,h on the centreline\n";
            for (std::size_t i = 0; i < r.mesh.num_nodes(); ++i) {
                const fem::Point& p = r.mesh.nodes[i];
                if (std::abs(p.y) < 1e-12) {
                    const fem::Point ue = u_exact(p);
                    line << p.x << ' ' << p.x + scale * ue.x << ' ' << scale * ue.y << ' ' << r.u[2 * i + 1]
                         << ' ' << ue.y << '\n';
                }
            }
            auto meta = fem::open_output("results/elasticity_meta.gp");
            meta << "scale = " << scale << "\nL = " << L << "\nD = " << D << "\ntip_exact = " << tip_exact
                 << "\ntip_beam = " << tip_beam << '\n';
        }
    }
    std::cout << "\nData written to results/elasticity_*\n";
    return 0;
}
