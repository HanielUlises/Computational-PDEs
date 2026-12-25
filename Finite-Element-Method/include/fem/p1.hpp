#pragma once

// Continuous piecewise-linear (P1) finite elements on triangles.
//
// On a triangle with vertices p0, p1, p2 the local basis functions are the
// barycentric coordinates lambda_i, whose gradients are constant. That gives the
// closed-form element matrices
//     stiffness  K_ij = |T| grad(lambda_i) . grad(lambda_j)
//     mass       M_ij = |T| / 12 * (1 + delta_ij)

#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <vector>

#include "fem/mesh.hpp"
#include "fem/sparse.hpp"

namespace fem {

struct P1Geometry {
    double area;
    std::array<double, 3> dx;  // d(lambda_i)/dx
    std::array<double, 3> dy;  // d(lambda_i)/dy
};

inline P1Geometry p1_geometry(const Point& p0, const Point& p1, const Point& p2) {
    const double det = (p1.x - p0.x) * (p2.y - p0.y) - (p2.x - p0.x) * (p1.y - p0.y);
    if (det <= 0.0) {
        throw std::runtime_error("p1_geometry: degenerate or clockwise triangle");
    }
    return {0.5 * det,
            {(p1.y - p2.y) / det, (p2.y - p0.y) / det, (p0.y - p1.y) / det},
            {(p2.x - p1.x) / det, (p0.x - p2.x) / det, (p1.x - p0.x) / det}};
}

// Quadrature on the reference triangle in barycentric coordinates; weights sum
// to 1 and are multiplied by the triangle area.
struct TriQuadPoint {
    std::array<double, 3> bary;
    double weight;
};

// Exact for polynomials of degree 2.
inline const std::vector<TriQuadPoint>& tri_rule_degree2() {
    static const std::vector<TriQuadPoint> rule = {
        {{2.0 / 3.0, 1.0 / 6.0, 1.0 / 6.0}, 1.0 / 3.0},
        {{1.0 / 6.0, 2.0 / 3.0, 1.0 / 6.0}, 1.0 / 3.0},
        {{1.0 / 6.0, 1.0 / 6.0, 2.0 / 3.0}, 1.0 / 3.0},
    };
    return rule;
}

// Dunavant's 7-point rule, exact for polynomials of degree 5. Used to measure
// errors, so that quadrature error does not pollute the convergence study.
inline const std::vector<TriQuadPoint>& tri_rule_degree5() {
    constexpr double a1 = 0.059715871789770, b1 = 0.470142064105115, w1 = 0.132394152788506;
    constexpr double a2 = 0.797426985353087, b2 = 0.101286507323456, w2 = 0.125939180544827;
    static const std::vector<TriQuadPoint> rule = {
        {{1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0}, 0.225},
        {{a1, b1, b1}, w1}, {{b1, a1, b1}, w1}, {{b1, b1, a1}, w1},
        {{a2, b2, b2}, w2}, {{b2, a2, b2}, w2}, {{b2, b2, a2}, w2},
    };
    return rule;
}

inline Point bary_to_point(const std::array<double, 3>& l, const Point& p0, const Point& p1, const Point& p2) {
    return {l[0] * p0.x + l[1] * p1.x + l[2] * p2.x, l[0] * p0.y + l[1] * p1.y + l[2] * p2.y};
}

// Triplets of the stiffness matrix  integral of kappa grad(phi_i) . grad(phi_j),
// with the conductivity kappa evaluated at each triangle's centroid.
template <class Kappa>
std::vector<Triplet> stiffness_triplets(const TriMesh& mesh, Kappa kappa) {
    std::vector<Triplet> out;
    out.reserve(9 * mesh.triangles.size());
    for (const Triangle& t : mesh.triangles) {
        const Point& p0 = mesh.nodes[t[0]];
        const Point& p1 = mesh.nodes[t[1]];
        const Point& p2 = mesh.nodes[t[2]];
        const P1Geometry g = p1_geometry(p0, p1, p2);
        const double k = kappa(Point{(p0.x + p1.x + p2.x) / 3.0, (p0.y + p1.y + p2.y) / 3.0});
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                out.push_back({t[i], t[j], k * g.area * (g.dx[i] * g.dx[j] + g.dy[i] * g.dy[j])});
            }
        }
    }
    return out;
}

// Triplets of the weighted mass matrix  integral of rho phi_i phi_j, with rho
// evaluated at each triangle's centroid. Triangles where rho vanishes are skipped.
template <class Rho>
std::vector<Triplet> weighted_mass_triplets(const TriMesh& mesh, Rho rho) {
    std::vector<Triplet> out;
    out.reserve(9 * mesh.triangles.size());
    for (const Triangle& t : mesh.triangles) {
        const Point& p0 = mesh.nodes[t[0]];
        const Point& p1 = mesh.nodes[t[1]];
        const Point& p2 = mesh.nodes[t[2]];
        const double r = rho(Point{(p0.x + p1.x + p2.x) / 3.0, (p0.y + p1.y + p2.y) / 3.0});
        if (r == 0.0) {
            continue;
        }
        const P1Geometry g = p1_geometry(p0, p1, p2);
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                out.push_back({t[i], t[j], r * g.area / 12.0 * (i == j ? 2.0 : 1.0)});
            }
        }
    }
    return out;
}

// Triplets of the consistent mass matrix  integral of phi_i phi_j.
inline std::vector<Triplet> mass_triplets(const TriMesh& mesh) {
    return weighted_mass_triplets(mesh, [](const Point&) { return 1.0; });
}

// Load vector  integral of f phi_i, with the degree-2 rule.
template <class F>
std::vector<double> load_vector(const TriMesh& mesh, F f) {
    std::vector<double> b(mesh.num_nodes(), 0.0);
    for (const Triangle& t : mesh.triangles) {
        const Point& p0 = mesh.nodes[t[0]];
        const Point& p1 = mesh.nodes[t[1]];
        const Point& p2 = mesh.nodes[t[2]];
        const double area = p1_geometry(p0, p1, p2).area;
        for (const TriQuadPoint& q : tri_rule_degree2()) {
            const double fq = f(bary_to_point(q.bary, p0, p1, p2));
            for (int i = 0; i < 3; ++i) {
                b[t[i]] += q.weight * area * fq * q.bary[i];
            }
        }
    }
    return b;
}

// Scales a list of triplets and appends it to another: builds combinations such
// as M + dt K without materialising either matrix.
inline void append_scaled(std::vector<Triplet>& dst, const std::vector<Triplet>& src, double scale) {
    dst.reserve(dst.size() + src.size());
    for (const Triplet& t : src) {
        dst.push_back({t.row, t.col, scale * t.value});
    }
}

struct ErrorNorms {
    double l2;  // ||u - u_h||_{L2}
    double h1;  // |u - u_h|_{H1}, the energy seminorm
};

// Errors of a P1 solution against an exact solution and its gradient, measured
// with the degree-5 rule. grad_u must return a Point holding (du/dx, du/dy).
template <class U, class GradU>
ErrorNorms p1_errors(const TriMesh& mesh, const std::vector<double>& uh, U u, GradU grad_u) {
    double l2 = 0.0;
    double h1 = 0.0;
    for (const Triangle& t : mesh.triangles) {
        const Point& p0 = mesh.nodes[t[0]];
        const Point& p1 = mesh.nodes[t[1]];
        const Point& p2 = mesh.nodes[t[2]];
        const P1Geometry g = p1_geometry(p0, p1, p2);
        double uhx = 0.0;
        double uhy = 0.0;
        for (int i = 0; i < 3; ++i) {
            uhx += uh[t[i]] * g.dx[i];
            uhy += uh[t[i]] * g.dy[i];
        }
        for (const TriQuadPoint& q : tri_rule_degree5()) {
            const Point p = bary_to_point(q.bary, p0, p1, p2);
            const double uhq = q.bary[0] * uh[t[0]] + q.bary[1] * uh[t[1]] + q.bary[2] * uh[t[2]];
            const Point du = grad_u(p);
            const double e = u(p) - uhq;
            l2 += q.weight * g.area * e * e;
            h1 += q.weight * g.area * ((du.x - uhx) * (du.x - uhx) + (du.y - uhy) * (du.y - uhy));
        }
    }
    return {std::sqrt(l2), std::sqrt(h1)};
}

}  // namespace fem
