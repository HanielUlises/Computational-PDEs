// Transient heat conduction on an L-shaped plate
//
//     du/dt = kappa laplace(u)   in  Omega = [-1,1]^2 minus (0,1] x [-1,0)
//     u = 1           on the bottom edge  y = -1   (heater)
//     u = 0           on the right edge   x = +1   (cold sink)
//     grad(u).n = 0   on every other wall          (insulated)
//     u(x, y, 0) = 0  inside
//
// The insulated walls are a natural boundary condition: the weak form imposes
// them on its own, so the code only has to pin the heater and sink nodes.
//
// Space: P1 triangles, giving the semi-discrete system  M u' + kappa K u = 0.
// Time:  backward Euler,  (M + dt kappa K) u^{n+1} = M u^n.
// Backward Euler is unconditionally stable and, unlike Crank-Nicolson, does not
// ring when the hot boundary is switched on suddenly at t = 0.
//
// Heat has to travel up the lower arm and turn the re-entrant corner at the
// origin to reach the sink. Near that corner the steady temperature behaves like
// r^(2/3), so its gradient (the heat flux) is singular there. The program also solves the steady problem
// K u = 0 with the same boundary data, so the plots can show the transient
// relaxing towards it.

#include <cmath>
#include <format>
#include <iostream>
#include <vector>

#include "fem/gnuplot_io.hpp"
#include "fem/mesh.hpp"
#include "fem/p1.hpp"
#include "fem/sparse.hpp"

namespace {

constexpr double kappa = 1.0;
constexpr std::size_t cells_per_side = 48;  // over [-1, 1]
constexpr double dt = 0.02;
constexpr double t_end = 5.0;
constexpr std::size_t steps_per_frame = 2;

bool in_l_shape(const fem::Point& p) { return !(p.x > 0.0 && p.y < 0.0); }

double integral(const fem::CsrMatrix& M, const std::vector<double>& u) {
    const std::vector<double> Mu = M.multiply(u);
    double s = 0.0;
    for (double v : Mu) {
        s += v;  // 1^T M u = integral of u_h
    }
    return s;
}

}  // namespace

int main() {
    const fem::TriMesh mesh =
        fem::structured_mesh(-1.0, 1.0, -1.0, 1.0, cells_per_side, cells_per_side, in_l_shape);
    const std::size_t nn = mesh.num_nodes();
    std::cout << std::format("L-shaped plate: {} nodes, {} triangles, dt = {}, t_end = {}\n", nn,
                             mesh.triangles.size(), dt, t_end);

    // Dirichlet nodes: heater on y = -1 (u = 1) and sink on x = 1 (u = 0). Every
    // other boundary node stays free, which makes that wall insulated.
    std::vector<bool> fixed(nn, false);
    std::vector<double> g(nn, 0.0);
    for (std::size_t i = 0; i < nn; ++i) {
        const fem::Point& p = mesh.nodes[i];
        if (std::abs(p.y + 1.0) < 1e-12) {
            fixed[i] = true;
            g[i] = 1.0;
        } else if (std::abs(p.x - 1.0) < 1e-12) {
            fixed[i] = true;
        }
    }

    const auto K = fem::stiffness_triplets(mesh, [](const fem::Point&) { return kappa; });
    const auto Mt = fem::mass_triplets(mesh);
    const fem::CsrMatrix M(nn, Mt);

    // Steady state: K u = 0 with the same Dirichlet data.
    std::vector<double> rhs_steady(nn, 0.0);
    const fem::CsrMatrix K_bc = fem::apply_dirichlet(nn, K, fixed, g, rhs_steady);
    std::vector<double> u_steady;
    fem::solve_pcg(K_bc, rhs_steady, u_steady, 1e-12);
    const double q_steady = integral(M, u_steady);

    // Time stepping matrix A = M + dt kappa K. The boundary data do not change in
    // time, so the Dirichlet lifting is a constant vector computed once.
    std::vector<fem::Triplet> At = Mt;
    fem::append_scaled(At, K, dt);
    std::vector<double> lift(nn, 0.0);
    const fem::CsrMatrix A = fem::apply_dirichlet(nn, At, fixed, g, lift);

    std::vector<double> u = g;  // cold plate, heater nodes already at u = 1

    auto history = fem::open_output("results/heat_2d_history.dat");
    history << "# t  integral(u)  u(0.5,0.5)\n";
    // Probe in the right arm, behind the corner.
    std::size_t probe = 0;
    for (std::size_t i = 0; i < nn; ++i) {
        const auto& p = mesh.nodes[i];
        const auto& q = mesh.nodes[probe];
        if (std::hypot(p.x - 0.5, p.y - 0.5) < std::hypot(q.x - 0.5, q.y - 0.5)) {
            probe = i;
        }
    }

    const auto n_steps = static_cast<std::size_t>(std::llround(t_end / dt));
    std::size_t frame = 0;
    std::size_t total_its = 0;
    for (std::size_t step = 0; step <= n_steps; ++step) {
        const double t = static_cast<double>(step) * dt;
        if (step % steps_per_frame == 0) {
            fem::write_pm3d_triangles(std::format("results/heat_2d/frame_{:04d}.dat", frame++), mesh, u);
        }
        history << t << ' ' << integral(M, u) << ' ' << u[probe] << '\n';
        if (step == n_steps) {
            break;
        }

        std::vector<double> b = M.multiply(u);
        for (std::size_t i = 0; i < nn; ++i) {
            b[i] = fixed[i] ? lift[i] : b[i] + lift[i];
        }
        const fem::SolveResult sr = fem::solve_pcg(A, b, u, 1e-10);  // warm start from u^n
        total_its += sr.iterations;
    }

    fem::write_pm3d_triangles("results/heat_2d_steady.dat", mesh, u_steady);

    // Small include file so the gnuplot script knows how many frames exist.
    auto meta = fem::open_output("results/heat_2d/frames.gp");
    meta << "nframes = " << frame << "\nframe_dt = " << dt * steps_per_frame << "\nq_steady = " << q_steady
         << "\nprobe_steady = " << u_steady[probe] << "\nprobe_x = " << mesh.nodes[probe].x
         << "\nprobe_y = " << mesh.nodes[probe].y << '\n';

    std::cout << std::format("{} time steps, {} frames, {:.1f} CG iterations per step on average\n", n_steps, frame,
                             static_cast<double>(total_its) / static_cast<double>(n_steps));
    std::cout << std::format("integral of u at t = {}: {:.5f}   (steady state: {:.5f})\n", t_end, integral(M, u),
                             q_steady);
    std::cout << "Data written to results/heat_2d*\n";
    return 0;
}
