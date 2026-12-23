// 1D finite elements for a variable-coefficient diffusion problem
//
//     -(k(x) u'(x))' = f(x)   on (0, 1)
//     u(0) = 0                         (essential / Dirichlet)
//     k(1) u'(1) = 0                   (natural / Neumann)
//
// with k(x) = 1 + x and the manufactured solution u(x) = sin(3 pi x / 2), which
// satisfies both boundary conditions. The Neumann condition is never imposed
// explicitly: it falls out of the weak form, which is what "natural" means.
//
// Continuous piecewise-linear elements should give
//     ||u - u_h||_L2 = O(h^2)   and   |u - u_h|_H1 = O(h).

#include <array>
#include <cmath>
#include <format>
#include <iostream>
#include <numbers>
#include <vector>

#include "fem/gnuplot_io.hpp"
#include "fem/sparse.hpp"

namespace {

constexpr double pi = std::numbers::pi;
constexpr double w = 1.5 * pi;  // u = sin(w x)

double k(double x) { return 1.0 + x; }
double u_exact(double x) { return std::sin(w * x); }
double du_exact(double x) { return w * std::cos(w * x); }
// f = -(k u')' = -k' u' - k u''
double f(double x) { return -du_exact(x) + k(x) * w * w * std::sin(w * x); }

// 3-point Gauss-Legendre rule on [-1, 1], exact up to degree 5.
constexpr std::array<double, 3> gauss_x = {-0.7745966692414834, 0.0, 0.7745966692414834};
constexpr std::array<double, 3> gauss_w = {5.0 / 9.0, 8.0 / 9.0, 5.0 / 9.0};

struct Result {
    std::vector<double> x;
    std::vector<double> u;
    double l2;
    double h1;
    std::size_t iterations;
};

Result solve(std::size_t n_elements) {
    const std::size_t n = n_elements + 1;
    const double h = 1.0 / static_cast<double>(n_elements);

    std::vector<double> x(n);
    for (std::size_t i = 0; i < n; ++i) {
        x[i] = static_cast<double>(i) * h;
    }

    // Element loop: local 2x2 stiffness and 2-entry load, added into the global system.
    std::vector<fem::Triplet> entries;
    std::vector<double> rhs(n, 0.0);
    for (std::size_t e = 0; e < n_elements; ++e) {
        const double xl = x[e];
        double k_int = 0.0;  // integral of k over the element
        std::array<double, 2> f_loc{0.0, 0.0};
        for (std::size_t q = 0; q < 3; ++q) {
            const double s = 0.5 * (1.0 + gauss_x[q]);  // local coordinate in [0, 1]
            const double xq = xl + s * h;
            const double wq = 0.5 * h * gauss_w[q];
            k_int += wq * k(xq);
            f_loc[0] += wq * f(xq) * (1.0 - s);
            f_loc[1] += wq * f(xq) * s;
        }
        const double a = k_int / (h * h);  // phi' = -/+ 1/h
        entries.push_back({e, e, a});
        entries.push_back({e, e + 1, -a});
        entries.push_back({e + 1, e, -a});
        entries.push_back({e + 1, e + 1, a});
        rhs[e] += f_loc[0];
        rhs[e + 1] += f_loc[1];
    }

    std::vector<bool> fixed(n, false);
    fixed[0] = true;  // only the essential condition at x = 0
    const std::vector<double> g(n, 0.0);
    const fem::CsrMatrix A = fem::apply_dirichlet(n, entries, fixed, g, rhs);

    std::vector<double> u;
    const fem::SolveResult sr = fem::solve_pcg(A, rhs, u, 1e-13);

    double l2 = 0.0;
    double h1 = 0.0;
    for (std::size_t e = 0; e < n_elements; ++e) {
        const double slope = (u[e + 1] - u[e]) / h;
        for (std::size_t q = 0; q < 3; ++q) {
            const double s = 0.5 * (1.0 + gauss_x[q]);
            const double xq = x[e] + s * h;
            const double wq = 0.5 * h * gauss_w[q];
            const double err = u_exact(xq) - ((1.0 - s) * u[e] + s * u[e + 1]);
            const double derr = du_exact(xq) - slope;
            l2 += wq * err * err;
            h1 += wq * derr * derr;
        }
    }
    return {std::move(x), std::move(u), std::sqrt(l2), std::sqrt(h1), sr.iterations};
}

}  // namespace

int main() {
    std::cout << "1D FEM:  -((1+x) u')' = f,  u(0) = 0,  k u'(1) = 0,  exact u = sin(3 pi x / 2)\n\n";
    std::cout << std::format("{:>8} {:>12} {:>12} {:>6} {:>12} {:>6} {:>8}\n", "elements", "h", "L2 error",
                             "rate", "H1 error", "rate", "CG its");

    auto conv = fem::open_output("results/poisson_1d_convergence.dat");
    conv << "# h  L2_error  H1_error\n";

    double prev_l2 = 0.0;
    double prev_h1 = 0.0;
    for (std::size_t ne = 4; ne <= 1024; ne *= 2) {
        const Result r = solve(ne);
        const double h = 1.0 / static_cast<double>(ne);
        const std::string rate_l2 = prev_l2 > 0 ? std::format("{:6.2f}", std::log2(prev_l2 / r.l2)) : "     -";
        const std::string rate_h1 = prev_h1 > 0 ? std::format("{:6.2f}", std::log2(prev_h1 / r.h1)) : "     -";
        std::cout << std::format("{:>8} {:>12.4e} {:>12.4e} {} {:>12.4e} {} {:>8}\n", ne, h, r.l2, rate_l2, r.h1,
                                 rate_h1, r.iterations);
        conv << h << ' ' << r.l2 << ' ' << r.h1 << '\n';
        prev_l2 = r.l2;
        prev_h1 = r.h1;

        if (ne <= 16) {
            auto out = fem::open_output(std::format("results/poisson_1d_n{}.dat", ne));
            out << "# x  u_h\n";
            for (std::size_t i = 0; i < r.x.size(); ++i) {
                out << r.x[i] << ' ' << r.u[i] << '\n';
            }
        }
    }

    auto exact = fem::open_output("results/poisson_1d_exact.dat");
    exact << "# x  u\n";
    for (int i = 0; i <= 400; ++i) {
        const double x = i / 400.0;
        exact << x << ' ' << u_exact(x) << '\n';
    }

    std::cout << "\nData written to results/poisson_1d_*.dat\n";
    return 0;
}
