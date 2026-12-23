#pragma once

#include <filesystem>
#include <fstream>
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

}  // namespace fem
