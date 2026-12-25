// Vibration modes of the L-shaped membrane
//
//     -laplace(u) = lambda u   in  Omega = [-1,1]^2 minus (0,1] x [-1,0),
//      u = 0                   on the boundary.
//
// The Galerkin method turns this into the generalized matrix eigenproblem
//
//     K x = lambda_h M x,
//
// solved here for the twelve smallest eigenvalues by inverse subspace iteration
// (include/fem/eigen.hpp). Two reference values are known to many digits:
//
//   lambda_1 = 9.6397238440219...  (Fox, Henrici and Moler 1967; Betcke and
//              Trefethen 2005). Its mode is singular at the re-entrant corner,
//              u ~ r^(2/3) sin(2 theta / 3), so the P1 eigenvalue error decays
//              only like h^(4/3).
//   lambda_3 = 2 pi^2. Its mode is sin(pi x) sin(pi y) on each of the three unit
//              squares with alternating signs: smooth, hence an O(h^2) error.
//
// Galerkin eigenvalues always lie above the exact ones (min-max principle).

#include <cmath>
#include <format>
#include <iostream>
#include <numbers>
#include <vector>

#include "fem/eigen.hpp"
#include "fem/gnuplot_io.hpp"
#include "fem/mesh.hpp"
#include "fem/p1.hpp"
#include "fem/sparse.hpp"

namespace {

constexpr double pi = std::numbers::pi;
constexpr double lambda1_ref = 9.6397238440219;
constexpr double lambda3_ref = 2.0 * pi * pi;
constexpr std::size_t n_modes = 12;

bool in_l_shape(const fem::Point& p) { return !(p.x > 0.0 && p.y < 0.0); }

struct Modes {
    fem::TriMesh mesh;
    fem::EigenResult eig;
};

Modes compute(std::size_t cells_per_side, std::size_t wanted, std::size_t block) {
    Modes m{fem::structured_mesh(-1.0, 1.0, -1.0, 1.0, cells_per_side, cells_per_side, in_l_shape), {}};
    const std::size_t nn = m.mesh.num_nodes();
    const auto& fixed = m.mesh.boundary;

    // Homogeneous Dirichlet: identity rows in K, zero rows and columns in M. The
    // boundary unknowns then belong to an "infinite" eigenvalue and drop out.
    std::vector<double> rhs(nn, 0.0);
    const fem::CsrMatrix K = fem::apply_dirichlet(
        nn, fem::stiffness_triplets(m.mesh, [](const fem::Point&) { return 1.0; }), fixed,
        std::vector<double>(nn, 0.0), rhs);
    std::vector<fem::Triplet> mt;
    for (const fem::Triplet& t : fem::mass_triplets(m.mesh)) {
        if (!fixed[t.row] && !fixed[t.col]) {
            mt.push_back(t);
        }
    }
    const fem::CsrMatrix M(nn, std::move(mt));
    m.eig = fem::subspace_iteration(K, M, wanted, block, 1e-12);
    return m;
}

}  // namespace

int main() {
    std::cout << "Eigenmodes of the L-shaped membrane, P1 elements, inverse subspace iteration\n\n";

    // Convergence of lambda_1 (singular mode) and lambda_3 (smooth mode).
    auto conv = fem::open_output("results/eigen_convergence.dat");
    conv << "# h  nodes  lambda1  err1  lambda3  err3\n";
    std::cout << std::format("{:>6} {:>7} {:>16} {:>11} {:>5} {:>16} {:>11} {:>5}\n", "h", "nodes", "lambda_1",
                             "error", "rate", "lambda_3", "error", "rate");
    double prev1 = 0.0;
    double prev3 = 0.0;
    for (std::size_t n = 8; n <= 256; n *= 2) {
        const Modes m = compute(n, 3, 6);
        const double h = 2.0 / static_cast<double>(n);
        const double e1 = m.eig.values[0] - lambda1_ref;
        const double e3 = m.eig.values[2] - lambda3_ref;
        const std::string r1 = prev1 > 0 ? std::format("{:5.2f}", std::log2(prev1 / e1)) : "    -";
        const std::string r3 = prev3 > 0 ? std::format("{:5.2f}", std::log2(prev3 / e3)) : "    -";
        std::cout << std::format("{:>6.4f} {:>7} {:>16.10f} {:>11.3e} {} {:>16.10f} {:>11.3e} {}\n", h,
                                 m.mesh.num_nodes(), m.eig.values[0], e1, r1, m.eig.values[2], e3, r3);
        conv << h << ' ' << m.mesh.num_nodes() << ' ' << m.eig.values[0] << ' ' << e1 << ' ' << m.eig.values[2]
             << ' ' << e3 << '\n';
        prev1 = e1;
        prev3 = e3;
    }

    // The first twelve modes on a 64 x 64 grid, for plotting.
    const Modes m = compute(64, n_modes, 20);
    std::cout << std::format("\nfirst {} eigenvalues on the 64 x 64 mesh ({} nodes, {} sweeps):\n", n_modes,
                             m.mesh.num_nodes(), m.eig.iterations);
    auto list = fem::open_output("results/eigen_values.dat");
    list << "# k  lambda_h\n";
    for (std::size_t k = 0; k < n_modes; ++k) {
        std::vector<double> u = m.eig.vectors[k];
        // Normalise to max |u| = 1 with a positive largest value, so every panel
        // can share one colour scale.
        double peak = 0.0;
        for (double v : u) {
            if (std::abs(v) > std::abs(peak)) {
                peak = v;
            }
        }
        for (double& v : u) {
            v /= peak;
        }
        fem::write_pm3d_triangles(std::format("results/eigen_mode_{:02d}.dat", k + 1), m.mesh, u);
        list << k + 1 << ' ' << m.eig.values[k] << '\n';
        std::cout << std::format("  lambda_{:<2} = {:.6f}\n", k + 1, m.eig.values[k]);
    }
    std::cout << "\nData written to results/eigen_*\n";
    return 0;
}
