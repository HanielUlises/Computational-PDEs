// Young's double slit: the scalar wave equation through two narrow openings
//
//     u_tt + sigma(x) u_t = c^2 laplace(u)
//
// in the region of interest [0,3] x [-1.5,1.5], padded on the right, top and
// bottom by an absorbing layer of width 0.4 (two wavelengths). A wall occupies
// 0.5 < x < 0.6 except for two slits of width 0.1 centred at y = +-0.3. A plane
// wave of wavelength 0.2 enters from the left.
//
// Every boundary condition is natural, so no node is ever pinned:
//
//   wall faces, and top and bottom
//   left of the wall                du/dn = 0                          (hard walls)
//   x = 0                           du/dn + (1/c) du/dt = (2/c) f'(t)
//   outer sides right of the wall   du/dn + (1/c) du/dt = 0
//
// The last two are the first-order absorbing (Engquist-Majda) condition. On
// x = 0 it also injects the incident wave f(t - x/c) while letting the waves
// reflected by the wall leave the domain. Left of the wall the domain is a
// waveguide, along whose walls a plane wave satisfies du/dn = 0 exactly.
// The absorbing condition is exact only at normal incidence, so beyond the wall
// the damping sigma rises quadratically from 0 to sigma_max inside the layer and
// swallows what the condition would reflect. In the weak form all of this adds a
// damping matrix and a boundary load,
//
//     M u'' + C u' + c^2 K u = F(t),
//     C_ij = c int_Gamma_abs phi_i phi_j ds + int sigma phi_i phi_j dx,
//     F_i  = 2 c f'(t) int_{x=0} phi_i ds,
//
// integrated in time with the average-acceleration Newmark scheme (beta = 1/4,
// gamma = 1/2): implicit, unconditionally stable and free of numerical damping.
//
// Beyond the wall the two slits act as coherent line sources. The time-averaged
// intensity <u^2> is maximal where the path difference to the slits is a whole
// number of wavelengths, |r_1 - r_2| = m lambda: a family of hyperbolae.

#include <algorithm>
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
constexpr double c = 1.0;
constexpr double wavelength = 0.2;
constexpr double omega = 2.0 * pi * c / wavelength;
constexpr double period = wavelength / c;

constexpr double layer = 0.4;  // absorbing layer around the region of interest
constexpr double view_x = 3.0, view_y = 1.5;
constexpr double x_min = 0.0, x_max = view_x + layer, y_min = -view_y - layer, y_max = view_y + layer;
constexpr std::size_t nx = 272, ny = 304;  // h = 0.0125 = wavelength / 16
constexpr double sigma_max = 30.0;
constexpr double wall_x0 = 0.5, wall_x1 = 0.6;
constexpr double slit_centre = 0.3, slit_half_width = 0.05;

constexpr double dt = period / 40.0;
constexpr double t_end = 6.0;
constexpr double t_movie = 4.0;         // animate 0 <= t <= t_movie
constexpr std::size_t steps_per_frame = 8;
constexpr double t_average = 4.0;       // average the intensity over [t_average, t_end]
constexpr double ramp_time = 2.0 * period;
constexpr double screen_x = 2.5;

bool in_domain(const fem::Point& p) {
    const bool in_wall = p.x > wall_x0 && p.x < wall_x1;
    const bool in_slit = std::abs(std::abs(p.y) - slit_centre) < slit_half_width;
    return !in_wall || in_slit;
}

// Incident signal f(t) with a smooth start, and its derivative.
double ramp(double t) { return t < ramp_time ? 0.5 * (1.0 - std::cos(pi * t / ramp_time)) : 1.0; }
double dramp(double t) { return t < ramp_time ? 0.5 * pi / ramp_time * std::sin(pi * t / ramp_time) : 0.0; }
double df(double t) { return dramp(t) * std::sin(omega * t) + ramp(t) * omega * std::cos(omega * t); }

double sigma(const fem::Point& p) {
    if (p.x < wall_x1) {
        return 0.0;
    }
    const double d = std::max({p.x - view_x, std::abs(p.y) - view_y, 0.0}) / layer;
    return sigma_max * d * d;
}

bool near(double s, double t) { return std::abs(s - t) < 1e-12; }

// True if the segment a-b carries the absorbing condition: it lies on x = 0, or
// on one of the other outer sides beyond the wall.
bool on_absorbing_side(const fem::Point& a, const fem::Point& b) {
    if (near(a.x, x_min) && near(b.x, x_min)) {
        return true;
    }
    if (a.x < wall_x1 - 1e-12 || b.x < wall_x1 - 1e-12) {
        return false;  // top and bottom of the waveguide left of the wall
    }
    return (near(a.x, x_max) && near(b.x, x_max)) || (near(a.y, y_min) && near(b.y, y_min)) ||
           (near(a.y, y_max) && near(b.y, y_max));
}

}  // namespace

int main() {
    const fem::TriMesh mesh = fem::structured_mesh(x_min, x_max, y_min, y_max, nx, ny, in_domain);
    const std::size_t nn = mesh.num_nodes();
    std::cout << std::format("double slit: {} nodes, {} triangles, {} points per wavelength, dt = T/{}\n", nn,
                             mesh.triangles.size(), static_cast<int>(wavelength / ((x_max - x_min) / nx)),
                             static_cast<int>(period / dt));

    const auto Kt = fem::stiffness_triplets(mesh, [](const fem::Point&) { return c * c; });
    const auto Mt = fem::mass_triplets(mesh);

    // Damping: the layer, plus the absorbing condition on the outer edges. Wall
    // faces are left alone (Neumann).
    std::vector<fem::Triplet> Ct = fem::weighted_mass_triplets(mesh, sigma);
    std::vector<double> inflow(nn, 0.0);  // int_{x=0} phi_i ds
    for (const fem::Edge& e : fem::mesh_edges(mesh)) {
        const fem::Point& a = mesh.nodes[e.a];
        const fem::Point& b = mesh.nodes[e.b];
        if (!e.on_boundary() || !on_absorbing_side(a, b)) {
            continue;
        }
        const double len = std::hypot(b.x - a.x, b.y - a.y);
        Ct.push_back({e.a, e.a, c * len / 3.0});
        Ct.push_back({e.b, e.b, c * len / 3.0});
        Ct.push_back({e.a, e.b, c * len / 6.0});
        Ct.push_back({e.b, e.a, c * len / 6.0});
        if (near(a.x, x_min) && near(b.x, x_min)) {
            inflow[e.a] += 0.5 * len;
            inflow[e.b] += 0.5 * len;
        }
    }

    const fem::CsrMatrix K(nn, Kt);
    const fem::CsrMatrix M(nn, Mt);
    const fem::CsrMatrix C(nn, Ct);

    // Newmark, average acceleration.
    constexpr double beta = 0.25, gamma = 0.5;
    std::vector<fem::Triplet> At = Mt;
    fem::append_scaled(At, Ct, gamma * dt);
    fem::append_scaled(At, Kt, beta * dt * dt);
    const fem::CsrMatrix A(nn, std::move(At));

    std::vector<double> u(nn, 0.0), v(nn, 0.0), a(nn, 0.0), a_new(nn, 0.0);
    std::vector<double> intensity(nn, 0.0);
    std::size_t n_average = 0;

    const auto n_steps = static_cast<std::size_t>(std::llround(t_end / dt));
    const auto movie_steps = static_cast<std::size_t>(std::llround(t_movie / dt));
    std::size_t frame = 0;
    std::size_t total_its = 0;
    for (std::size_t step = 0; step <= n_steps; ++step) {
        const double t = static_cast<double>(step) * dt;
        if (step <= movie_steps && step % steps_per_frame == 0) {
            fem::write_grid(std::format("results/wave/frame_{:04d}.dat", frame++), mesh, u, x_min, x_max, y_min,
                            y_max, nx, ny, 2);
        }
        if (t >= t_average - 1e-12) {
            for (std::size_t i = 0; i < nn; ++i) {
                intensity[i] += u[i] * u[i];
            }
            ++n_average;
        }
        if (step == n_steps) {
            break;
        }

        // Predictors, then A a_{n+1} = F_{n+1} - C v~ - K u~.
        std::vector<double> u_pred(nn), v_pred(nn);
        for (std::size_t i = 0; i < nn; ++i) {
            u_pred[i] = u[i] + dt * v[i] + (0.5 - beta) * dt * dt * a[i];
            v_pred[i] = v[i] + (1.0 - gamma) * dt * a[i];
        }
        const std::vector<double> Ku = K.multiply(u_pred);
        const std::vector<double> Cv = C.multiply(v_pred);
        const double load = 2.0 * c * df(t + dt);
        std::vector<double> rhs(nn);
        for (std::size_t i = 0; i < nn; ++i) {
            rhs[i] = load * inflow[i] - Cv[i] - Ku[i];
        }
        total_its += fem::solve_pcg(A, rhs, a_new, 1e-10).iterations;  // warm start from a_n
        for (std::size_t i = 0; i < nn; ++i) {
            u[i] = u_pred[i] + beta * dt * dt * a_new[i];
            v[i] = v_pred[i] + gamma * dt * a_new[i];
        }
        a = a_new;
    }

    for (double& s : intensity) {
        s /= static_cast<double>(n_average);
    }
    fem::write_grid("results/wave_intensity.dat", mesh, intensity, x_min, x_max, y_min, y_max, nx, ny);

    // Intensity along the screen x = screen_x.
    auto screen = fem::open_output("results/wave_screen.dat");
    screen << "# y  <u^2>\n";
    for (std::size_t i = 0; i < nn; ++i) {
        if (std::abs(mesh.nodes[i].x - screen_x) < 1e-9) {
            screen << mesh.nodes[i].y << ' ' << intensity[i] << '\n';
        }
    }

    auto meta = fem::open_output("results/wave/frames.gp");
    meta << "nframes = " << frame << "\nframe_dt = " << dt * steps_per_frame << "\nwavelength = " << wavelength
         << "\nslit_c = " << slit_centre << "\nslit_w = " << 2 * slit_half_width << "\nwall_x0 = " << wall_x0
         << "\nwall_x1 = " << wall_x1 << "\nscreen_x = " << screen_x << "\nview_x = " << view_x
         << "\nview_y = " << view_y << '\n';

    std::cout << std::format("{} steps, {} frames, {:.1f} CG iterations per step\n", n_steps, frame,
                             static_cast<double>(total_its) / static_cast<double>(n_steps));
    std::cout << "Data written to results/wave*\n";
    return 0;
}
