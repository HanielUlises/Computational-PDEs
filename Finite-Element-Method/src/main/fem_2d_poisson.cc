// 2D finite elements for the Poisson equation on the unit square
//
//     -laplace(u) = f   in (0,1)^2,     u = g   on the boundary,
//
// discretised with P1 (linear) triangles. The manufactured solution
//
//     u(x, y) = sin(pi x) sin(2 pi y) + x y
//
// has a harmonic part x y, so f = 5 pi^2 sin(pi x) sin(2 pi y) while the
// boundary data g = x y is nonzero: the Dirichlet lifting is actually exercised.
//
// Expected rates for P1:  L2 error O(h^2),  H1 (energy) error O(h).

#include <cmath>
#include <format>
#include <iostream>
#include <numbers>
#include <vector>

#include "fem/gnuplot_io.hpp"
#include "fem/mesh.hpp"
#include "fem/p1.hpp"
#include "fem/sparse.hpp"

namespace {

constexpr double pi = std::numbers::pi;

double u_exact(const fem::Point& p) { return std::sin(pi * p.x) * std::sin(2 * pi * p.y) + p.x * p.y; }

fem::Point grad_exact(const fem::Point& p) {
    return {pi * std::cos(pi * p.x) * std::sin(2 * pi * p.y) + p.y,
            2 * pi * std::sin(pi * p.x) * std::cos(2 * pi * p.y) + p.x};
}

double f(const fem::Point& p) { return 5 * pi * pi * std::sin(pi * p.x) * std::sin(2 * pi * p.y); }

}  // namespace

int main() {
    std::cout << "2D FEM (P1 triangles):  -laplace(u) = f on (0,1)^2,  "
                 "exact u = sin(pi x) sin(2 pi y) + x y\n\n";
    std::cout << std::format("{:>6} {:>8} {:>11} {:>12} {:>6} {:>12} {:>6} {:>7}\n", "n", "nodes", "h", "L2 error",
                             "rate", "H1 error", "rate", "CG its");

    auto conv = fem::open_output("results/poisson_2d_convergence.dat");
    conv << "# h  L2_error  H1_error  nodes\n";

    constexpr std::size_t plot_n = 16;
    double prev_l2 = 0.0;
    double prev_h1 = 0.0;
    for (std::size_t n = 4; n <= 128; n *= 2) {
        const fem::TriMesh mesh = fem::rectangle_mesh(0.0, 1.0, 0.0, 1.0, n, n);
        const std::size_t nn = mesh.num_nodes();

        const auto K = fem::stiffness_triplets(mesh, [](const fem::Point&) { return 1.0; });
        std::vector<double> rhs = fem::load_vector(mesh, f);
        std::vector<double> g(nn, 0.0);
        for (std::size_t i = 0; i < nn; ++i) {
            if (mesh.boundary[i]) {
                g[i] = u_exact(mesh.nodes[i]);
            }
        }
        const fem::CsrMatrix A = fem::apply_dirichlet(nn, K, mesh.boundary, g, rhs);

        std::vector<double> uh;
        const fem::SolveResult sr = fem::solve_pcg(A, rhs, uh, 1e-12);
        if (!sr.converged) {
            std::cerr << "warning: CG did not converge for n = " << n << '\n';
        }

        const fem::ErrorNorms err = fem::p1_errors(mesh, uh, u_exact, grad_exact);
        const double h = 1.0 / static_cast<double>(n);
        const std::string rate_l2 = prev_l2 > 0 ? std::format("{:6.2f}", std::log2(prev_l2 / err.l2)) : "     -";
        const std::string rate_h1 = prev_h1 > 0 ? std::format("{:6.2f}", std::log2(prev_h1 / err.h1)) : "     -";
        std::cout << std::format("{:>6} {:>8} {:>11.4e} {:>12.4e} {} {:>12.4e} {} {:>7}\n", n, nn, h, err.l2,
                                 rate_l2, err.h1, rate_h1, sr.iterations);
        conv << h << ' ' << err.l2 << ' ' << err.h1 << ' ' << nn << '\n';
        prev_l2 = err.l2;
        prev_h1 = err.h1;

        if (n == plot_n) {
            std::vector<double> e(nn);
            for (std::size_t i = 0; i < nn; ++i) {
                e[i] = uh[i] - u_exact(mesh.nodes[i]);
            }
            fem::write_pm3d_triangles("results/poisson_2d_solution.dat", mesh, uh);
            fem::write_pm3d_triangles("results/poisson_2d_error.dat", mesh, e);
        }
    }

    std::cout << std::format("\nSolution and nodal error on the {0}x{0} mesh written to results/poisson_2d_*.dat\n",
                             plot_n);
    return 0;
}
