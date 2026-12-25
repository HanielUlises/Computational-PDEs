// Convection-dominated transport: standard Galerkin against SUPG
//
//     -eps laplace(u) + b . grad(u) = 0   in (0,1)^2,
//      u = g                              on the boundary,
//
// with eps = 1e-4 and a constant wind skewed to the mesh, b = (cos a, sin a),
// a = 1 rad (about 57 deg). The inflow data are discontinuous: g = 1 on the
// bottom edge and on the left edge below y = 0.3, g = 0 on the rest of the left
// edge and on the outflow edges (top and right). The jump at (0, 0.3) is carried
// into the domain along the streamline through that point and smeared only by
// the tiny diffusion, giving an interior layer of width O(sqrt(eps)). Where the
// plateau u = 1 reaches the outflow edges, u is forced back to 0 within a
// boundary layer of width O(eps).
//
// When the mesh Peclet number Pe_h = |b| h / (2 eps) exceeds 1, the Galerkin
// solution oscillates wildly: it is stable only in a norm that degenerates as
// eps -> 0. Streamline-upwind Petrov-Galerkin (Brooks and Hughes 1982) adds the
// residual tested against b . grad(v),
//
//     sum_T tau_T int_T (-eps laplace(u_h) + b . grad(u_h)) (b . grad(v)) dx,
//
// which is consistent (it vanishes for the exact solution) and adds diffusion
// only along the streamlines. For P1 elements laplace(u_h) = 0 on each triangle,
// and tau_T = h_T / (2|b|) (coth Pe_T - 1/Pe_T), the value that makes the scheme
// nodally exact in 1D. Both systems are nonsymmetric; they are solved with
// Jacobi-preconditioned restarted GMRES.

#include <algorithm>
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

constexpr double eps = 1e-4;
constexpr double angle = 1.0;
const fem::Point b{std::cos(angle), std::sin(angle)};
constexpr std::size_t n = 64;

double g(const fem::Point& p) {
    const bool bottom = p.y < 1e-12;
    const bool lower_left = p.x < 1e-12 && p.y < 0.3;
    return (bottom || lower_left) ? 1.0 : 0.0;
}

// Element diameter: the longest edge.
double diameter(const fem::Point& p0, const fem::Point& p1, const fem::Point& p2) {
    return std::max({std::hypot(p1.x - p0.x, p1.y - p0.y), std::hypot(p2.x - p1.x, p2.y - p1.y),
                     std::hypot(p0.x - p2.x, p0.y - p2.y)});
}

std::vector<double> solve(const fem::TriMesh& mesh, bool supg, std::size_t& iterations) {
    const std::size_t nn = mesh.num_nodes();
    const double bnorm = std::hypot(b.x, b.y);
    std::vector<fem::Triplet> At;
    At.reserve(9 * mesh.triangles.size());
    for (const fem::Triangle& t : mesh.triangles) {
        const fem::Point& p0 = mesh.nodes[t[0]];
        const fem::Point& p1 = mesh.nodes[t[1]];
        const fem::Point& p2 = mesh.nodes[t[2]];
        const fem::P1Geometry geo = fem::p1_geometry(p0, p1, p2);
        double tau = 0.0;
        if (supg) {
            const double h = diameter(p0, p1, p2);
            const double pe = bnorm * h / (2.0 * eps);
            tau = h / (2.0 * bnorm) * (1.0 / std::tanh(pe) - 1.0 / pe);
        }
        std::array<double, 3> bgrad{};  // b . grad(phi_i), constant on T
        for (int i = 0; i < 3; ++i) {
            bgrad[i] = b.x * geo.dx[i] + b.y * geo.dy[i];
        }
        for (int i = 0; i < 3; ++i) {      // test function
            for (int j = 0; j < 3; ++j) {  // trial function
                const double diffusion = eps * (geo.dx[i] * geo.dx[j] + geo.dy[i] * geo.dy[j]);
                const double convection = bgrad[j] / 3.0;  // int phi_i = |T|/3
                const double stabilisation = tau * bgrad[j] * bgrad[i];
                At.push_back({t[i], t[j], geo.area * (diffusion + convection + stabilisation)});
            }
        }
    }
    std::vector<double> rhs(nn, 0.0);
    std::vector<double> gv(nn, 0.0);
    for (std::size_t i = 0; i < nn; ++i) {
        if (mesh.boundary[i]) {
            gv[i] = g(mesh.nodes[i]);
        }
    }
    const fem::CsrMatrix A = fem::apply_dirichlet(nn, At, mesh.boundary, gv, rhs);
    std::vector<double> u;
    const fem::SolveResult sr = fem::solve_gmres(A, rhs, u, 1e-11);
    if (!sr.converged) {
        std::cerr << "warning: GMRES did not converge (" << (supg ? "SUPG" : "Galerkin") << ")\n";
    }
    iterations = sr.iterations;
    return u;
}

}  // namespace

int main() {
    const fem::TriMesh mesh = fem::rectangle_mesh(0.0, 1.0, 0.0, 1.0, n, n);
    const double h = 1.0 / static_cast<double>(n);
    std::cout << std::format("convection-diffusion, eps = {}, |b| = 1, {} x {} mesh, Pe_h = {:.0f}\n\n", eps, n, n,
                             h / (2.0 * eps));

    auto profile = fem::open_output("results/supg_profile.dat");
    profile << "# x along y = 0.75:  x  u_galerkin  u_supg\n";
    std::vector<std::vector<double>> sols;
    for (bool supg : {false, true}) {
        std::size_t its = 0;
        const std::vector<double> u = solve(mesh, supg, its);
        double lo = 0.0, hi = 0.0;
        for (double v : u) {
            lo = std::min(lo, v);
            hi = std::max(hi, v);
        }
        std::cout << std::format("{:>9}: min u = {:+.4f}, max u = {:+.4f}   ({} GMRES iterations)\n",
                                 supg ? "SUPG" : "Galerkin", lo, hi, its);
        fem::write_pm3d_triangles(std::format("results/supg_{}.dat", supg ? "stabilised" : "galerkin"), mesh, u);
        sols.push_back(u);
    }
    // Cross-section y = 0.75 (an exact grid row), through both layers.
    for (std::size_t i = 0; i < mesh.num_nodes(); ++i) {
        if (std::abs(mesh.nodes[i].y - 0.75) < 1e-12) {
            profile << mesh.nodes[i].x << ' ' << sols[0][i] << ' ' << sols[1][i] << '\n';
        }
    }
    std::cout << "\nData written to results/supg_*\n";
    return 0;
}
