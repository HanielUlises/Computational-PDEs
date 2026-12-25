#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>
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

    // Calls visit(row, col, value) for every stored entry, row by row.
    template <class Visit>
    void for_each(Visit visit) const {
        for (std::size_t i = 0; i < n_; ++i) {
            for (std::size_t k = row_ptr_[i]; k < row_ptr_[i + 1]; ++k) {
                visit(i, col_[k], val_[k]);
            }
        }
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

inline std::vector<double> inverse_diagonal(const CsrMatrix& A, const char* who) {
    std::vector<double> inv_diag = A.diagonal();
    for (double& d : inv_diag) {
        if (d == 0.0) {
            throw std::runtime_error(std::string(who) + ": zero on the diagonal");
        }
        d = 1.0 / d;
    }
    return inv_diag;
}

// Jacobi-preconditioned conjugate gradient for symmetric positive definite A.
// x is used as the initial guess (resized and zero-filled if empty). If history
// is given, the relative residual of every iterate is appended to it.
inline SolveResult solve_pcg(const CsrMatrix& A, const std::vector<double>& b, std::vector<double>& x,
                             double tol = 1e-12, std::size_t max_iter = 0,
                             std::vector<double>* history = nullptr) {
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

    const std::vector<double> inv_diag = inverse_diagonal(A, "solve_pcg");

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
        if (history) {
            history->push_back(rel);
        }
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

// Restarted GMRES(m) with right Jacobi preconditioning, for general
// nonsymmetric A such as the convection-diffusion operator. Each cycle builds an
// Arnoldi basis of up to `restart` vectors and minimises the residual over it
// (Givens rotations on the Hessenberg matrix); the residual norm never grows.
// Same conventions as solve_pcg; iterations counts inner (Arnoldi) steps.
inline SolveResult solve_gmres(const CsrMatrix& A, const std::vector<double>& b, std::vector<double>& x,
                               double tol = 1e-12, std::size_t restart = 100, std::size_t max_iter = 0) {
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
    const std::vector<double> inv_diag = inverse_diagonal(A, "solve_gmres");
    const std::size_t m = restart;

    std::vector<std::vector<double>> V(m + 1, std::vector<double>(n));
    std::vector<std::vector<double>> H(m + 1, std::vector<double>(m, 0.0));  // H[i][j]
    std::vector<double> cs(m), sn(m), e1(m + 1);
    std::vector<double> z(n);

    std::size_t total = 0;
    double rel = 1.0;
    while (total < max_iter) {
        std::vector<double> r = A.multiply(x);
        for (std::size_t i = 0; i < n; ++i) {
            r[i] = b[i] - r[i];
        }
        const double beta = norm2(r);
        rel = beta / b_norm;
        if (rel < tol) {
            return {total, rel, true};
        }
        for (std::size_t i = 0; i < n; ++i) {
            V[0][i] = r[i] / beta;
        }
        std::fill(e1.begin(), e1.end(), 0.0);
        e1[0] = beta;

        std::size_t k = 0;
        for (; k < m && total < max_iter; ++k, ++total) {
            for (std::size_t i = 0; i < n; ++i) {
                z[i] = inv_diag[i] * V[k][i];
            }
            std::vector<double> w = A.multiply(z);
            for (std::size_t j = 0; j <= k; ++j) {  // modified Gram-Schmidt
                H[j][k] = dot(w, V[j]);
                for (std::size_t i = 0; i < n; ++i) {
                    w[i] -= H[j][k] * V[j][i];
                }
            }
            H[k + 1][k] = norm2(w);
            if (H[k + 1][k] > 0.0) {
                for (std::size_t i = 0; i < n; ++i) {
                    V[k + 1][i] = w[i] / H[k + 1][k];
                }
            }
            for (std::size_t j = 0; j < k; ++j) {  // apply the previous rotations
                const double t = cs[j] * H[j][k] + sn[j] * H[j + 1][k];
                H[j + 1][k] = -sn[j] * H[j][k] + cs[j] * H[j + 1][k];
                H[j][k] = t;
            }
            const double d = std::hypot(H[k][k], H[k + 1][k]);
            cs[k] = H[k][k] / d;
            sn[k] = H[k + 1][k] / d;
            H[k][k] = d;
            H[k + 1][k] = 0.0;
            e1[k + 1] = -sn[k] * e1[k];
            e1[k] = cs[k] * e1[k];
            rel = std::abs(e1[k + 1]) / b_norm;
            if (rel < tol) {
                ++k;
                ++total;
                break;
            }
        }
        // Solve the k x k triangular system and update x = x + M^{-1} V y.
        std::vector<double> y(k);
        for (std::size_t i = k; i-- > 0;) {
            double s = e1[i];
            for (std::size_t j = i + 1; j < k; ++j) {
                s -= H[i][j] * y[j];
            }
            y[i] = s / H[i][i];
        }
        std::fill(z.begin(), z.end(), 0.0);
        for (std::size_t j = 0; j < k; ++j) {
            for (std::size_t i = 0; i < n; ++i) {
                z[i] += y[j] * V[j][i];
            }
        }
        for (std::size_t i = 0; i < n; ++i) {
            x[i] += inv_diag[i] * z[i];
        }
        if (rel < tol) {
            std::vector<double> r_true = A.multiply(x);
            for (std::size_t i = 0; i < n; ++i) {
                r_true[i] = b[i] - r_true[i];
            }
            rel = norm2(r_true) / b_norm;
            return {total, rel, rel < 10 * tol};
        }
    }
    return {total, rel, false};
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
