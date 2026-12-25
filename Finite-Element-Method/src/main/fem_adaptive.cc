// Adaptive finite elements for a corner singularity
//
//     -laplace(u) = 0   in  Omega = [-1,1]^2 minus (0,1] x [-1,0),
//      u = g            on the boundary,
//
// with g taken from the exact solution  u = r^(2/3) sin(2 theta / 3),
// theta in [0, 3 pi / 2]. This is the leading singular term at a re-entrant
// corner of angle 3 pi / 2: u is in H^(1+2/3-eps) only, its gradient blows up
// like r^(-1/3) at the origin, and on uniform meshes the energy error decays
// like h^(2/3) = N^(-1/3) instead of h = N^(-1/2).
//
// The adaptive loop SOLVE -> ESTIMATE -> MARK -> REFINE recovers the optimal
// rate N^(-1/2):
//
//   ESTIMATE  residual estimator. For f = 0 and P1 elements only the jumps of
//             the normal derivative across interior edges remain:
//                 eta_T^2 = 1/2 sum_{E in T, interior} h_E ||[du_h/dn]||^2_{L2(E)}
//             with eta^2 = sum_T eta_T^2 an upper bound of |u - u_h|_H1^2 up to a
//             constant (reliability), and a lower bound locally (efficiency).
//   MARK      Doerfler bulk criterion with theta = 0.3.
//   REFINE    newest-vertex bisection with conforming closure.

#include <cmath>
#include <format>
#include <iostream>
#include <numbers>
#include <string>
#include <vector>

#include "fem/gnuplot_io.hpp"
#include "fem/mesh.hpp"
#include "fem/p1.hpp"
#include "fem/refine.hpp"
#include "fem/sparse.hpp"

namespace {

constexpr double pi = std::numbers::pi;
constexpr double bulk = 0.3;
constexpr std::size_t max_nodes = 60000;

bool in_l_shape(const fem::Point& p) { return !(p.x > 0.0 && p.y < 0.0); }

// Polar angle measured counter-clockwise from the positive x axis, in [0, 2 pi).
// The domain covers theta in [0, 3 pi / 2].
double angle(const fem::Point& p) {
    const double t = std::atan2(p.y, p.x);
    return t < 0.0 ? t + 2.0 * pi : t;
}

double u_exact(const fem::Point& p) {
    const double r = std::hypot(p.x, p.y);
    return std::pow(r, 2.0 / 3.0) * std::sin(2.0 * angle(p) / 3.0);
}

// Cartesian gradient from the polar components  u_r = (2/3) r^(-1/3) sin(2 theta / 3)
// and  (1/r) u_theta = (2/3) r^(-1/3) cos(2 theta / 3).
fem::Point grad_exact(const fem::Point& p) {
    const double r = std::hypot(p.x, p.y);
    const double t = angle(p);
    const double ur = (2.0 / 3.0) * std::pow(r, -1.0 / 3.0) * std::sin(2.0 * t / 3.0);
    const double ut = (2.0 / 3.0) * std::pow(r, -1.0 / 3.0) * std::cos(2.0 * t / 3.0);  // (1/r) du/dtheta
    return {ur * std::cos(t) - ut * std::sin(t), ur * std::sin(t) + ut * std::cos(t)};
}

struct Solution {
    std::vector<double> u;
    fem::ErrorNorms error;
    std::vector<double> eta2;  // per triangle
    double eta;
    std::size_t iterations;
};

Solution solve_and_estimate(const fem::TriMesh& mesh) {
    const std::size_t nn = mesh.num_nodes();
    const auto K = fem::stiffness_triplets(mesh, [](const fem::Point&) { return 1.0; });
    std::vector<double> rhs(nn, 0.0);
    std::vector<double> g(nn, 0.0);
    for (std::size_t i = 0; i < nn; ++i) {
        if (mesh.boundary[i]) {
            g[i] = u_exact(mesh.nodes[i]);
        }
    }
    const fem::CsrMatrix A = fem::apply_dirichlet(nn, K, mesh.boundary, g, rhs);
    Solution s;
    const fem::SolveResult sr = fem::solve_pcg(A, rhs, s.u, 1e-11);
    s.iterations = sr.iterations;
    s.error = fem::p1_errors(mesh, s.u, u_exact, grad_exact);

    // Element gradients, then the normal jump on every interior edge.
    std::vector<fem::Point> grad(mesh.triangles.size());
    for (std::size_t k = 0; k < mesh.triangles.size(); ++k) {
        const auto& t = mesh.triangles[k];
        const fem::P1Geometry geo = fem::p1_geometry(mesh.nodes[t[0]], mesh.nodes[t[1]], mesh.nodes[t[2]]);
        grad[k] = {0.0, 0.0};
        for (int i = 0; i < 3; ++i) {
            grad[k].x += s.u[t[i]] * geo.dx[i];
            grad[k].y += s.u[t[i]] * geo.dy[i];
        }
    }
    s.eta2.assign(mesh.triangles.size(), 0.0);
    for (const fem::Edge& e : fem::mesh_edges(mesh)) {
        if (e.on_boundary()) {
            continue;
        }
        const fem::Point& a = mesh.nodes[e.a];
        const fem::Point& b = mesh.nodes[e.b];
        const double h = std::hypot(b.x - a.x, b.y - a.y);
        const double nx = (b.y - a.y) / h;  // a unit normal; the sign drops out of the square
        const double ny = (a.x - b.x) / h;
        const double jump = (grad[e.left].x - grad[e.right].x) * nx + (grad[e.left].y - grad[e.right].y) * ny;
        const double contribution = 0.5 * h * (jump * jump * h);  // 1/2 h_E ||J||^2_{L2(E)}
        s.eta2[e.left] += contribution;
        s.eta2[e.right] += contribution;
    }
    double total = 0.0;
    for (double v : s.eta2) {
        total += v;
    }
    s.eta = std::sqrt(total);
    return s;
}

// Writes eta_T as a piecewise-constant field: every vertex of a triangle gets
// that triangle's value, so pm3d colours each triangle by its own indicator.
void write_indicator(const std::string& path, const fem::TriMesh& mesh, const std::vector<double>& eta2) {
    auto out = fem::open_output(path);
    for (std::size_t k = 0; k < mesh.triangles.size(); ++k) {
        const auto& t = mesh.triangles[k];
        const double e = std::sqrt(eta2[k]);
        const fem::Point& a = mesh.nodes[t[0]];
        const fem::Point& b = mesh.nodes[t[1]];
        const fem::Point& c = mesh.nodes[t[2]];
        out << a.x << ' ' << a.y << ' ' << e << '\n'
            << b.x << ' ' << b.y << ' ' << e << "\n\n"
            << c.x << ' ' << c.y << ' ' << e << '\n'
            << c.x << ' ' << c.y << ' ' << e << "\n\n\n";
    }
}

}  // namespace

int main() {
    std::cout << "Adaptive P1 FEM on the L-shaped domain, exact u = r^(2/3) sin(2 theta / 3)\n";

    // Uniform refinement for comparison.
    auto uni = fem::open_output("results/adaptive_uniform.dat");
    uni << "# nodes  H1_error  L2_error  eta\n";
    std::cout << "\nuniform meshes\n"
              << std::format("{:>8} {:>12} {:>6} {:>12}\n", "nodes", "H1 error", "rate", "eta");
    double prev_err = 0.0;
    std::size_t prev_n = 0;
    for (std::size_t n = 4; n <= 256; n *= 2) {
        const fem::TriMesh mesh = fem::structured_mesh(-1.0, 1.0, -1.0, 1.0, n, n, in_l_shape);
        const Solution s = solve_and_estimate(mesh);
        const std::size_t nn = mesh.num_nodes();
        const std::string rate =
            prev_n ? std::format("{:6.2f}", -std::log(s.error.h1 / prev_err) /
                                                std::log(static_cast<double>(nn) / static_cast<double>(prev_n)))
                   : "     -";
        std::cout << std::format("{:>8} {:>12.4e} {} {:>12.4e}\n", nn, s.error.h1, rate, s.eta);
        uni << nn << ' ' << s.error.h1 << ' ' << s.error.l2 << ' ' << s.eta << '\n';
        if (n == 32) {
            write_indicator("results/adaptive_eta_uniform.dat", mesh, s.eta2);
        }
        prev_err = s.error.h1;
        prev_n = nn;
    }

    // Adaptive loop, from a coarse 4 x 4 mesh.
    fem::TriMesh mesh = fem::structured_mesh(-1.0, 1.0, -1.0, 1.0, 4, 4, in_l_shape);
    fem::choose_longest_edge(mesh);

    auto ada = fem::open_output("results/adaptive_history.dat");
    ada << "# step  nodes  H1_error  L2_error  eta  efficiency(eta/err)\n";
    std::cout << "\nadaptive meshes (Doerfler theta = " << bulk << ")\n"
              << std::format("{:>5} {:>8} {:>10} {:>12} {:>12} {:>8} {:>7}\n", "step", "nodes", "triangles",
                             "H1 error", "eta", "eta/err", "CG its");

    // Meshes to draw: the first one past each of these node counts.
    const std::vector<std::size_t> snapshots = {300, 2000, 12000};
    std::size_t next_snapshot = 0;
    std::size_t snapshot_nodes[3] = {0, 0, 0};

    for (std::size_t step = 0;; ++step) {
        const Solution s = solve_and_estimate(mesh);
        const std::size_t nn = mesh.num_nodes();
        std::cout << std::format("{:>5} {:>8} {:>10} {:>12.4e} {:>12.4e} {:>8.3f} {:>7}\n", step, nn,
                                 mesh.triangles.size(), s.error.h1, s.eta, s.eta / s.error.h1, s.iterations);
        ada << step << ' ' << nn << ' ' << s.error.h1 << ' ' << s.error.l2 << ' ' << s.eta << ' '
            << s.eta / s.error.h1 << '\n';

        if (next_snapshot < snapshots.size() && nn >= snapshots[next_snapshot]) {
            fem::write_mesh_edges(std::format("results/adaptive_mesh_{}.dat", next_snapshot), mesh);
            snapshot_nodes[next_snapshot] = nn;
            if (next_snapshot == 1) {
                fem::write_pm3d_triangles("results/adaptive_solution.dat", mesh, s.u);
                write_indicator("results/adaptive_eta.dat", mesh, s.eta2);
            }
            ++next_snapshot;
        }
        if (nn > max_nodes) {
            break;
        }
        fem::refine_nvb(mesh, fem::doerfler_marking(s.eta2, bulk));
    }

    auto meta = fem::open_output("results/adaptive_meta.gp");
    for (int k = 0; k < 3; ++k) {
        meta << "mesh_nodes_" << k << " = " << snapshot_nodes[k] << '\n';
    }
    std::cout << "\nData written to results/adaptive_*\n";
    return 0;
}
