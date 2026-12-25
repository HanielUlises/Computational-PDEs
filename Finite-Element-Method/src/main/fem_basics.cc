// Anatomy of the method: the pieces that every other program in this project
// is built from, written out for plotting.
//
//   1. Hat functions on a non-uniform 1D mesh and the piecewise-linear
//      interpolant u_h = sum_i u(x_i) phi_i.
//   2. One 2D basis function phi_i on a locally refined triangulation: the
//      "tent" that is 1 at node i, 0 at every other node and supported only on
//      the triangles around i.
//   3. The sparsity pattern of the stiffness matrix of that mesh, in the order
//      in which refinement created the nodes and after reverse Cuthill-McKee
//      renumbering, which gathers the entries near the diagonal.
//   4. Conjugate gradient residual histories for the Poisson problem on finer
//      and finer meshes: cond(K) = O(h^-2), so CG needs O(h^-1) iterations.

#include <algorithm>
#include <cmath>
#include <format>
#include <iostream>
#include <numbers>
#include <queue>
#include <vector>

#include "fem/gnuplot_io.hpp"
#include "fem/mesh.hpp"
#include "fem/p1.hpp"
#include "fem/refine.hpp"
#include "fem/sparse.hpp"

namespace {

constexpr double pi = std::numbers::pi;

// Reverse Cuthill-McKee ordering of the graph of a symmetric sparse matrix.
// Returns perm with perm[new_index] = old_index.
std::vector<std::size_t> reverse_cuthill_mckee(const fem::CsrMatrix& A) {
    const std::size_t n = A.size();
    std::vector<std::vector<std::size_t>> adj(n);
    A.for_each([&](std::size_t i, std::size_t j, double) {
        if (i != j) {
            adj[i].push_back(j);
        }
    });
    auto degree = [&](std::size_t i) { return adj[i].size(); };
    for (auto& a : adj) {
        std::sort(a.begin(), a.end(), [&](std::size_t x, std::size_t y) { return degree(x) < degree(y); });
    }

    std::vector<std::size_t> order;
    std::vector<bool> seen(n, false);
    while (order.size() < n) {
        // Start each connected component from an unvisited node of minimum degree.
        std::size_t start = n;
        for (std::size_t i = 0; i < n; ++i) {
            if (!seen[i] && (start == n || degree(i) < degree(start))) {
                start = i;
            }
        }
        std::queue<std::size_t> q;
        q.push(start);
        seen[start] = true;
        while (!q.empty()) {
            const std::size_t i = q.front();
            q.pop();
            order.push_back(i);
            for (std::size_t j : adj[i]) {
                if (!seen[j]) {
                    seen[j] = true;
                    q.push(j);
                }
            }
        }
    }
    std::reverse(order.begin(), order.end());
    return order;
}

void write_hat_functions() {
    const std::vector<double> x = {0.0, 0.12, 0.3, 0.42, 0.55, 0.75, 0.86, 1.0};
    auto u = [](double s) { return std::sin(1.5 * pi * s) + 0.5 * s; };

    auto hats = fem::open_output("results/basics_hats.dat");
    hats << "# x  phi_0 ... phi_n   (one column per node)\n";
    auto interp = fem::open_output("results/basics_interp.dat");
    interp << "# x  u(x)  u_h(x)\n";
    for (int k = 0; k <= 1000; ++k) {
        const double s = k / 1000.0;
        hats << s;
        double uh = 0.0;
        for (std::size_t i = 0; i < x.size(); ++i) {
            double phi = 0.0;
            if (i > 0 && s >= x[i - 1] && s <= x[i]) {
                phi = (s - x[i - 1]) / (x[i] - x[i - 1]);
            } else if (i + 1 < x.size() && s >= x[i] && s <= x[i + 1]) {
                phi = (x[i + 1] - s) / (x[i + 1] - x[i]);
            }
            hats << ' ' << phi;
            uh += u(x[i]) * phi;
        }
        hats << '\n';
        interp << s << ' ' << u(s) << ' ' << uh << '\n';
    }
    auto nodes = fem::open_output("results/basics_nodes.dat");
    nodes << "# x_i  u(x_i)\n";
    for (double xi : x) {
        nodes << xi << ' ' << u(xi) << '\n';
    }
}

// A coarse mesh refined twice around (0.3, 0.7), so that it looks like a
// typical unstructured mesh and its node numbering is far from banded.
fem::TriMesh demo_mesh() {
    fem::TriMesh mesh = fem::rectangle_mesh(0.0, 1.0, 0.0, 1.0, 8, 8);
    fem::choose_longest_edge(mesh);
    for (double radius : {0.3, 0.15}) {
        std::vector<bool> marked(mesh.triangles.size(), false);
        for (std::size_t k = 0; k < mesh.triangles.size(); ++k) {
            const auto& t = mesh.triangles[k];
            const double cx = (mesh.nodes[t[0]].x + mesh.nodes[t[1]].x + mesh.nodes[t[2]].x) / 3.0;
            const double cy = (mesh.nodes[t[0]].y + mesh.nodes[t[1]].y + mesh.nodes[t[2]].y) / 3.0;
            marked[k] = std::hypot(cx - 0.3, cy - 0.7) < radius;
        }
        fem::refine_nvb(mesh, marked);
    }
    return mesh;
}

void write_basis_and_sparsity() {
    const fem::TriMesh mesh = demo_mesh();
    const std::size_t nn = mesh.num_nodes();

    std::size_t centre = 0;
    for (std::size_t i = 0; i < nn; ++i) {
        const auto& p = mesh.nodes[i];
        const auto& q = mesh.nodes[centre];
        if (std::hypot(p.x - 0.625, p.y - 0.375) < std::hypot(q.x - 0.625, q.y - 0.375)) {
            centre = i;
        }
    }
    std::vector<double> phi(nn, 0.0);
    phi[centre] = 1.0;
    fem::write_pm3d_triangles("results/basics_phi.dat", mesh, phi);

    const fem::CsrMatrix K(nn, fem::stiffness_triplets(mesh, [](const fem::Point&) { return 1.0; }));
    const std::vector<std::size_t> perm = reverse_cuthill_mckee(K);
    std::vector<std::size_t> inv(nn);
    for (std::size_t k = 0; k < nn; ++k) {
        inv[perm[k]] = k;
    }

    auto natural = fem::open_output("results/basics_spy_natural.dat");
    auto rcm = fem::open_output("results/basics_spy_rcm.dat");
    std::size_t band_natural = 0;
    std::size_t band_rcm = 0;
    K.for_each([&](std::size_t i, std::size_t j, double) {
        natural << j << ' ' << i << '\n';
        rcm << inv[j] << ' ' << inv[i] << '\n';
        band_natural = std::max(band_natural, i > j ? i - j : j - i);
        band_rcm = std::max(band_rcm, inv[i] > inv[j] ? inv[i] - inv[j] : inv[j] - inv[i]);
    });

    auto meta = fem::open_output("results/basics_meta.gp");
    meta << "nn = " << nn << "\nnnz = " << K.nnz() << "\nband_natural = " << band_natural
         << "\nband_rcm = " << band_rcm << "\nphi_x = " << mesh.nodes[centre].x
         << "\nphi_y = " << mesh.nodes[centre].y << '\n';

    std::cout << std::format("demo mesh: {} nodes, {} triangles, nnz(K) = {} ({:.1f}% of entries)\n", nn,
                             mesh.triangles.size(), K.nnz(),
                             100.0 * static_cast<double>(K.nnz()) / static_cast<double>(nn * nn));
    std::cout << std::format("bandwidth: {} in creation order, {} after reverse Cuthill-McKee\n", band_natural,
                             band_rcm);
}

void write_cg_histories() {
    auto f = [](const fem::Point& p) { return 5 * pi * pi * std::sin(pi * p.x) * std::sin(2 * pi * p.y); };
    auto summary = fem::open_output("results/basics_cg_summary.dat");
    summary << "# n  h  iterations\n";
    std::cout << "\nPCG on -laplace(u) = f, unit square:\n";
    for (std::size_t n : {16, 32, 64, 128, 256}) {
        const fem::TriMesh mesh = fem::rectangle_mesh(0.0, 1.0, 0.0, 1.0, n, n);
        const std::size_t nn = mesh.num_nodes();
        const auto K = fem::stiffness_triplets(mesh, [](const fem::Point&) { return 1.0; });
        std::vector<double> rhs = fem::load_vector(mesh, f);
        const std::vector<double> g(nn, 0.0);
        const fem::CsrMatrix A = fem::apply_dirichlet(nn, K, mesh.boundary, g, rhs);
        std::vector<double> u;
        std::vector<double> history;
        const fem::SolveResult sr = fem::solve_pcg(A, rhs, u, 1e-10, 0, &history);

        auto out = fem::open_output(std::format("results/basics_cg_n{}.dat", n));
        out << "# iteration  relative_residual\n";
        for (std::size_t k = 0; k < history.size(); ++k) {
            out << k << ' ' << history[k] << '\n';
        }
        summary << n << ' ' << 1.0 / static_cast<double>(n) << ' ' << sr.iterations << '\n';
        std::cout << std::format("  {:>4} x {:<4} {:>6} unknowns  {:>4} iterations\n", n, n, nn, sr.iterations);
    }
}

}  // namespace

int main() {
    write_hat_functions();
    write_basis_and_sparsity();
    write_cg_histories();
    std::cout << "\nData written to results/basics_*\n";
    return 0;
}
