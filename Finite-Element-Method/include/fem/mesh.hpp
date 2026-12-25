#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
#include <limits>
#include <map>
#include <utility>
#include <vector>

namespace fem {

struct Point {
    double x;
    double y;
};

using Triangle = std::array<std::size_t, 3>;

struct TriMesh {
    std::vector<Point> nodes;
    std::vector<Triangle> triangles;  // vertex indices, counter-clockwise
    std::vector<bool> boundary;       // boundary[i]: node i lies on the domain boundary

    std::size_t num_nodes() const { return nodes.size(); }
};

// Sets mesh.boundary from the topology alone: an edge owned by a single
// triangle is a boundary edge, and both of its vertices are boundary nodes.
inline void mark_boundary(TriMesh& mesh) {
    std::map<std::pair<std::size_t, std::size_t>, int> edge_count;
    for (const Triangle& t : mesh.triangles) {
        for (int e = 0; e < 3; ++e) {
            const std::size_t p = t[e];
            const std::size_t q = t[(e + 1) % 3];
            ++edge_count[{std::min(p, q), std::max(p, q)}];
        }
    }
    mesh.boundary.assign(mesh.nodes.size(), false);
    for (const auto& [edge, count] : edge_count) {
        if (count == 1) {
            mesh.boundary[edge.first] = true;
            mesh.boundary[edge.second] = true;
        }
    }
}

// Triangulates the cells of an nx-by-ny grid over [x0,x1] x [y0,y1] whose centre
// satisfies keep(centre). Each kept cell is split into two triangles.
//
// Boundary nodes are found topologically (an edge owned by a single triangle is a
// boundary edge), so any domain carved out with keep(), for example an L shape or
// a plate with a hole, gets the right boundary flags.
template <class Keep>
TriMesh structured_mesh(double x0, double x1, double y0, double y1, std::size_t nx, std::size_t ny,
                        Keep keep) {
    constexpr std::size_t none = std::numeric_limits<std::size_t>::max();
    const double hx = (x1 - x0) / static_cast<double>(nx);
    const double hy = (y1 - y0) / static_cast<double>(ny);

    TriMesh mesh;
    std::vector<std::size_t> id((nx + 1) * (ny + 1), none);
    auto node = [&](std::size_t i, std::size_t j) {
        std::size_t& k = id[j * (nx + 1) + i];
        if (k == none) {
            k = mesh.nodes.size();
            mesh.nodes.push_back({x0 + static_cast<double>(i) * hx, y0 + static_cast<double>(j) * hy});
        }
        return k;
    };

    for (std::size_t j = 0; j < ny; ++j) {
        for (std::size_t i = 0; i < nx; ++i) {
            const Point centre{x0 + (static_cast<double>(i) + 0.5) * hx, y0 + (static_cast<double>(j) + 0.5) * hy};
            if (!keep(centre)) {
                continue;
            }
            const std::size_t a = node(i, j);
            const std::size_t b = node(i + 1, j);
            const std::size_t c = node(i + 1, j + 1);
            const std::size_t d = node(i, j + 1);
            mesh.triangles.push_back({a, b, c});
            mesh.triangles.push_back({a, c, d});
        }
    }

    mark_boundary(mesh);
    return mesh;
}

inline TriMesh rectangle_mesh(double x0, double x1, double y0, double y1, std::size_t nx, std::size_t ny) {
    return structured_mesh(x0, x1, y0, y1, nx, ny, [](const Point&) { return true; });
}

// An edge of the triangulation with the (one or two) triangles that own it.
// For a boundary edge right == none.
struct Edge {
    static constexpr std::size_t none = std::numeric_limits<std::size_t>::max();
    std::size_t a;      // vertex indices, a < b
    std::size_t b;
    std::size_t left;   // a triangle that owns the edge
    std::size_t right;  // the other owner, or none on the boundary

    bool on_boundary() const { return right == none; }
};

inline std::vector<Edge> mesh_edges(const TriMesh& mesh) {
    std::map<std::pair<std::size_t, std::size_t>, std::size_t> index;
    std::vector<Edge> edges;
    edges.reserve(3 * mesh.triangles.size() / 2 + 16);
    for (std::size_t k = 0; k < mesh.triangles.size(); ++k) {
        const Triangle& t = mesh.triangles[k];
        for (int e = 0; e < 3; ++e) {
            const std::size_t p = std::min(t[e], t[(e + 1) % 3]);
            const std::size_t q = std::max(t[e], t[(e + 1) % 3]);
            const auto [it, inserted] = index.try_emplace({p, q}, edges.size());
            if (inserted) {
                edges.push_back({p, q, k, Edge::none});
            } else {
                edges[it->second].right = k;
            }
        }
    }
    return edges;
}

}  // namespace fem
