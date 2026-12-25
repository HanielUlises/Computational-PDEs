#pragma once

#include <cmath>
#include <filesystem>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <vector>

#include "fem/mesh.hpp"

namespace fem {

inline std::ofstream open_output(const std::filesystem::path& path) {
    if (path.has_parent_path()) {
        std::filesystem::create_directories(path.parent_path());
    }
    std::ofstream out(path);
    if (!out) {
        throw std::runtime_error("cannot open " + path.string() + " for writing");
    }
    out.precision(10);
    return out;
}

// Writes a nodal field on a triangle mesh in a form gnuplot's pm3d can draw.
//
// pm3d colours quadrilaterals made of two consecutive scan lines, so each
// triangle is written as its own 2x2 block with the last vertex repeated:
//
//     x0 y0 u0
//     x1 y1 u1
//                (one blank line: next scan line)
//     x2 y2 u2
//     x2 y2 u2
//                (two blank lines: next, independent surface)
//
// This degenerate quad is the triangle itself, so any triangulation, however
// irregular the domain, can be plotted with  splot 'file' with pm3d.
inline void write_pm3d_triangles(const std::filesystem::path& path, const TriMesh& mesh,
                                 const std::vector<double>& u) {
    std::ofstream out = open_output(path);
    for (const Triangle& t : mesh.triangles) {
        const Point& a = mesh.nodes[t[0]];
        const Point& b = mesh.nodes[t[1]];
        const Point& c = mesh.nodes[t[2]];
        out << a.x << ' ' << a.y << ' ' << u[t[0]] << '\n'
            << b.x << ' ' << b.y << ' ' << u[t[1]] << "\n\n"
            << c.x << ' ' << c.y << ' ' << u[t[2]] << '\n'
            << c.x << ' ' << c.y << ' ' << u[t[2]] << "\n\n\n";
    }
}

// Writes every edge of the mesh as a separate two-point segment, for drawing the
// triangulation with  plot 'file' with lines.
inline void write_mesh_edges(const std::filesystem::path& path, const TriMesh& mesh) {
    std::ofstream out = open_output(path);
    for (const Edge& e : mesh_edges(mesh)) {
        out << mesh.nodes[e.a].x << ' ' << mesh.nodes[e.a].y << '\n'
            << mesh.nodes[e.b].x << ' ' << mesh.nodes[e.b].y << "\n\n";
    }
}

// Writes a nodal field of a mesh built by structured_mesh over [x0,x1] x [y0,y1]
// with nx-by-ny cells as a full (nx+1)-by-(ny+1) gnuplot grid, one scan line per
// row of constant y. Grid points that are not mesh nodes (inside a hole) get NaN,
// which gnuplot leaves blank. Much smaller than the per-triangle format, which
// matters for long animations; stride > 1 keeps only every stride-th grid line.
inline void write_grid(const std::filesystem::path& path, const TriMesh& mesh, const std::vector<double>& u,
                       double x0, double x1, double y0, double y1, std::size_t nx, std::size_t ny,
                       std::size_t stride = 1) {
    std::vector<double> grid((nx + 1) * (ny + 1), std::numeric_limits<double>::quiet_NaN());
    const double hx = (x1 - x0) / static_cast<double>(nx);
    const double hy = (y1 - y0) / static_cast<double>(ny);
    for (std::size_t k = 0; k < mesh.num_nodes(); ++k) {
        const auto i = static_cast<std::size_t>(std::lround((mesh.nodes[k].x - x0) / hx));
        const auto j = static_cast<std::size_t>(std::lround((mesh.nodes[k].y - y0) / hy));
        grid[j * (nx + 1) + i] = u[k];
    }
    std::ofstream out = open_output(path);
    out.precision(5);
    for (std::size_t j = 0; j <= ny; j += stride) {
        for (std::size_t i = 0; i <= nx; i += stride) {
            out << x0 + static_cast<double>(i) * hx << ' ' << y0 + static_cast<double>(j) * hy << ' ';
            const double v = grid[j * (nx + 1) + i];
            if (std::isnan(v)) {
                out << "NaN\n";
            } else {
                out << v << '\n';
            }
        }
        out << '\n';
    }
}

}  // namespace fem
