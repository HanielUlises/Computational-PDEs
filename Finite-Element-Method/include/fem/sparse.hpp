#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <vector>

namespace fem {

struct Triplet {
    std::size_t row;
    std::size_t col;
    double value;
};

// Compressed sparse row matrix. Built from a list of triplets in which repeated
// (row, col) pairs are summed: exactly the semantics of finite element assembly,
// where every element adds its local contribution into the global matrix.
class CsrMatrix {
public:
    CsrMatrix() = default;

    CsrMatrix(std::size_t n, std::vector<Triplet> entries) : n_(n), row_ptr_(n + 1, 0) {
        std::sort(entries.begin(), entries.end(), [](const Triplet& a, const Triplet& b) {
            return a.row != b.row ? a.row < b.row : a.col < b.col;
        });

        bool have_last = false;
        std::size_t last_row = 0;
        std::size_t last_col = 0;
        for (const Triplet& t : entries) {
            if (t.row >= n || t.col >= n) {
                throw std::out_of_range("CsrMatrix: triplet index out of range");
            }
            if (have_last && t.row == last_row && t.col == last_col) {
                val_.back() += t.value;
                continue;
            }
            col_.push_back(t.col);
            val_.push_back(t.value);
            ++row_ptr_[t.row + 1];
            have_last = true;
            last_row = t.row;
            last_col = t.col;
        }
        for (std::size_t i = 0; i < n; ++i) {
            row_ptr_[i + 1] += row_ptr_[i];
        }
    }

    std::size_t size() const { return n_; }
    std::size_t nnz() const { return val_.size(); }

    std::vector<double> multiply(const std::vector<double>& x) const {
        std::vector<double> y(n_, 0.0);
        for (std::size_t i = 0; i < n_; ++i) {
            double sum = 0.0;
            for (std::size_t k = row_ptr_[i]; k < row_ptr_[i + 1]; ++k) {
                sum += val_[k] * x[col_[k]];
            }
            y[i] = sum;
        }
        return y;
    }

    std::vector<double> diagonal() const {
        std::vector<double> d(n_, 0.0);
        for (std::size_t i = 0; i < n_; ++i) {
            for (std::size_t k = row_ptr_[i]; k < row_ptr_[i + 1]; ++k) {
                if (col_[k] == i) {
                    d[i] = val_[k];
                }
            }
        }
        return d;
    }

private:
    std::size_t n_ = 0;
    std::vector<std::size_t> row_ptr_;
    std::vector<std::size_t> col_;
    std::vector<double> val_;
};

inline double dot(const std::vector<double>& a, const std::vector<double>& b) {
    double s = 0.0;
    for (std::size_t i = 0; i < a.size(); ++i) {
        s += a[i] * b[i];
    }
    return s;
}

inline double norm2(const std::vector<double>& a) { return std::sqrt(dot(a, a)); }

struct SolveResult {
    std::size_t iterations;
    double relative_residual;
    bool converged;
};

// Jacobi-preconditioned conjugate gradient for symmetric positive definite A.
// x is used as the initial guess (resized and zero-filled if empty).
inline SolveResult solve_pcg(const CsrMatrix& A, const std::vector<double>& b, std::vector<double>& x,
                             double tol = 1e-12, std::size_t max_iter = 0) {
    const std::size_t n = A.size();
    if (max_iter == 0) {
        max_iter = 10 * n + 100;
    }
    x.resize(n, 0.0);

    const double b_norm = norm2(b);
    if (b_norm == 0.0) {
        std::fill(x.begin(), x.end(), 0.0);
        return {0, 0.0, true};
    }

    std::vector<double> inv_diag = A.diagonal();
    for (double& d : inv_diag) {
        if (d == 0.0) {
            throw std::runtime_error("solve_pcg: zero on the diagonal");
        }
        d = 1.0 / d;
    }

    std::vector<double> r = A.multiply(x);
    for (std::size_t i = 0; i < n; ++i) {
        r[i] = b[i] - r[i];
    }
    std::vector<double> z(n);
    for (std::size_t i = 0; i < n; ++i) {
        z[i] = inv_diag[i] * r[i];
    }
    std::vector<double> p = z;
    double rz = dot(r, z);

    for (std::size_t k = 0; k < max_iter; ++k) {
        const double rel = norm2(r) / b_norm;
        if (rel < tol) {
            return {k, rel, true};
        }
        const std::vector<double> Ap = A.multiply(p);
        const double alpha = rz / dot(p, Ap);
        for (std::size_t i = 0; i < n; ++i) {
            x[i] += alpha * p[i];
            r[i] -= alpha * Ap[i];
        }
        for (std::size_t i = 0; i < n; ++i) {
            z[i] = inv_diag[i] * r[i];
        }
        const double rz_new = dot(r, z);
        const double beta = rz_new / rz;
        rz = rz_new;
        for (std::size_t i = 0; i < n; ++i) {
            p[i] = z[i] + beta * p[i];
        }
    }
    return {max_iter, norm2(r) / b_norm, false};
}

// Imposes Dirichlet conditions u_i = g_i for every i with fixed[i] == true by
// symmetric elimination: fixed rows and columns become identity rows/columns and
// their known values are moved to the right-hand side. The result stays SPD, so
// it can still be solved with conjugate gradients.
//
// On return rhs has rhs_i = g_i on fixed rows and rhs_i -= sum_j A_ij g_j (j fixed)
// on free rows.
inline CsrMatrix apply_dirichlet(std::size_t n, const std::vector<Triplet>& entries,
                                 const std::vector<bool>& fixed, const std::vector<double>& g,
                                 std::vector<double>& rhs) {
    std::vector<Triplet> kept;
    kept.reserve(entries.size());
    for (const Triplet& t : entries) {
        if (fixed[t.row]) {
            continue;
        }
        if (fixed[t.col]) {
            rhs[t.row] -= t.value * g[t.col];
            continue;
        }
        kept.push_back(t);
    }
    for (std::size_t i = 0; i < n; ++i) {
        if (fixed[i]) {
            kept.push_back({i, i, 1.0});
            rhs[i] = g[i];
        }
    }
    return CsrMatrix(n, std::move(kept));
}

}  // namespace fem
