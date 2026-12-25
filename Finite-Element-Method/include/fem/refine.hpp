#pragma once

// Local mesh refinement by newest-vertex bisection (NVB).
//
// Every triangle (a, b, c) carries its refinement edge implicitly: it is the edge
// (b, c) opposite the first vertex a, the "newest vertex". Bisecting the triangle
// puts a node m at the midpoint of (b, c) and produces
//
//     (m, a, b)   and   (m, c, a),
//
// in which m is the newest vertex, so the refinement edges of the children are
// the two old edges (a, b) and (c, a). Both children keep the counter-clockwise
// orientation of the parent. Repeated bisection produces only finitely many
// similarity classes of triangles, so the mesh never degenerates.
//
// Conformity is kept by a closure on edges: whenever an edge of a triangle is
// marked, its refinement edge is marked too. Each triangle is then bisected once,
// twice or three times according to its marked edges, and no hanging nodes
// remain.

#include <algorithm>
#include <cstddef>
#include <map>
#include <utility>
#include <vector>

#include "fem/mesh.hpp"

namespace fem {

// Rotates the vertices of every triangle so that its longest edge becomes the
// refinement edge. For meshes from structured_mesh this is the cell diagonal,
// shared by the two triangles of a cell, which makes the initial assignment
// compatible and keeps the closure short.
inline void choose_longest_edge(TriMesh& mesh) {
    auto len2 = [&](std::size_t p, std::size_t q) {
        const double dx = mesh.nodes[p].x - mesh.nodes[q].x;
        const double dy = mesh.nodes[p].y - mesh.nodes[q].y;
        return dx * dx + dy * dy;
    };
    for (Triangle& t : mesh.triangles) {
        // Edge opposite vertex i is (t[i+1], t[i+2]).
        int best = 0;
        double best_len = -1.0;
        for (int i = 0; i < 3; ++i) {
            const double l = len2(t[(i + 1) % 3], t[(i + 2) % 3]);
            if (l > best_len + 1e-14) {
                best = i;
                best_len = l;
            }
        }
        std::rotate(t.begin(), t.begin() + best, t.end());
    }
}

// Refines every triangle whose index is flagged in marked, plus whatever the
// closure requires to keep the mesh conforming. Boundary flags are recomputed.
inline void refine_nvb(TriMesh& mesh, const std::vector<bool>& marked) {
    using Key = std::pair<std::size_t, std::size_t>;
    auto key = [](std::size_t p, std::size_t q) { return Key{std::min(p, q), std::max(p, q)}; };

    // Marked edges, mapped to the index of their midpoint once it exists.
    constexpr std::size_t no_node = Edge::none;
    std::map<Key, std::size_t> mid;
    for (std::size_t k = 0; k < mesh.triangles.size(); ++k) {
        if (marked[k]) {
            const Triangle& t = mesh.triangles[k];
            mid.try_emplace(key(t[1], t[2]), no_node);
        }
    }

    // Closure: a triangle with any marked edge must have its refinement edge marked.
    for (bool changed = true; changed;) {
        changed = false;
        for (const Triangle& t : mesh.triangles) {
            const Key ref = key(t[1], t[2]);
            if (mid.contains(ref)) {
                continue;
            }
            if (mid.contains(key(t[0], t[1])) || mid.contains(key(t[2], t[0]))) {
                mid.emplace(ref, no_node);
                changed = true;
            }
        }
    }

    auto midpoint = [&](std::size_t p, std::size_t q) {
        std::size_t& m = mid.at(key(p, q));
        if (m == no_node) {
            m = mesh.nodes.size();
            mesh.nodes.push_back({0.5 * (mesh.nodes[p].x + mesh.nodes[q].x),
                                  0.5 * (mesh.nodes[p].y + mesh.nodes[q].y)});
        }
        return m;
    };

    std::vector<Triangle> out;
    out.reserve(2 * mesh.triangles.size());
    for (const Triangle& t : mesh.triangles) {
        const auto [a, b, c] = t;
        if (!mid.contains(key(b, c))) {
            out.push_back(t);
            continue;
        }
        const std::size_t m = midpoint(b, c);
        // Child (m, a, b): its refinement edge is (a, b).
        if (mid.contains(key(a, b))) {
            const std::size_t m1 = midpoint(a, b);
            out.push_back({m1, m, a});
            out.push_back({m1, b, m});
        } else {
            out.push_back({m, a, b});
        }
        // Child (m, c, a): its refinement edge is (c, a).
        if (mid.contains(key(c, a))) {
            const std::size_t m2 = midpoint(c, a);
            out.push_back({m2, m, c});
            out.push_back({m2, a, m});
        } else {
            out.push_back({m, c, a});
        }
    }
    mesh.triangles = std::move(out);
    mark_boundary(mesh);
}

// Doerfler (bulk) marking: flags the smallest set of elements, taken in
// decreasing order of eta_T^2, whose indicators sum to at least
// theta * sum(eta_T^2).
inline std::vector<bool> doerfler_marking(const std::vector<double>& eta2, double theta) {
    std::vector<std::size_t> order(eta2.size());
    for (std::size_t i = 0; i < order.size(); ++i) {
        order[i] = i;
    }
    std::sort(order.begin(), order.end(), [&](std::size_t i, std::size_t j) { return eta2[i] > eta2[j]; });
    double total = 0.0;
    for (double e : eta2) {
        total += e;
    }
    std::vector<bool> marked(eta2.size(), false);
    double sum = 0.0;
    for (std::size_t i : order) {
        if (sum >= theta * total) {
            break;
        }
        marked[i] = true;
        sum += eta2[i];
    }
    return marked;
}

}  // namespace fem
