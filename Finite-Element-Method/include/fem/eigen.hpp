#pragma once

// Smallest eigenpairs of the generalized problem  K x = lambda M x  with K and M
// symmetric, K positive definite and M positive semidefinite, by inverse
// subspace iteration with Rayleigh-Ritz projection:
//
//     Y   = K^{-1} M X                       (one CG solve per column)
//     K_r = Y^T K Y,   M_r = Y^T M Y         (p-by-p)
//     K_r Q = M_r Q Theta                    (dense, Cholesky + Jacobi)
//     X   = Y Q
//
// The i-th Ritz value converges like (lambda_i / lambda_{p+1})^k, so the block
// size p is taken somewhat larger than the number of wanted pairs.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <numeric>
#include <stdexcept>
#include <vector>

#include "fem/sparse.hpp"

namespace fem {

using DenseMatrix = std::vector<std::vector<double>>;  // row-major, square

// Eigen-decomposition of a symmetric matrix by cyclic Jacobi rotations.
// Returns the eigenvalues; the columns of vecs are the eigenvectors.
inline std::vector<double> jacobi_eigen(DenseMatrix a, DenseMatrix& vecs) {
    const std::size_t n = a.size();
    vecs.assign(n, std::vector<double>(n, 0.0));
    for (std::size_t i = 0; i < n; ++i) {
        vecs[i][i] = 1.0;
    }
    for (int sweep = 0; sweep < 100; ++sweep) {
        double off = 0.0;
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t j = i + 1; j < n; ++j) {
                off += a[i][j] * a[i][j];
            }
        }
        if (off < 1e-30) {
            break;
        }
        for (std::size_t p = 0; p < n; ++p) {
            for (std::size_t q = p + 1; q < n; ++q) {
                if (std::abs(a[p][q]) < 1e-300) {
                    continue;
                }
                const double theta = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
                const double t = (theta >= 0 ? 1.0 : -1.0) / (std::abs(theta) + std::sqrt(theta * theta + 1.0));
                const double c = 1.0 / std::sqrt(t * t + 1.0);
                const double s = t * c;
                for (std::size_t k = 0; k < n; ++k) {
                    const double akp = a[k][p];
                    const double akq = a[k][q];
                    a[k][p] = c * akp - s * akq;
                    a[k][q] = s * akp + c * akq;
                }
                for (std::size_t k = 0; k < n; ++k) {
                    const double apk = a[p][k];
                    const double aqk = a[q][k];
                    a[p][k] = c * apk - s * aqk;
                    a[q][k] = s * apk + c * aqk;
                }
                for (std::size_t k = 0; k < n; ++k) {
                    const double vkp = vecs[k][p];
                    const double vkq = vecs[k][q];
                    vecs[k][p] = c * vkp - s * vkq;
                    vecs[k][q] = s * vkp + c * vkq;
                }
            }
        }
    }
    std::vector<double> eig(n);
    for (std::size_t i = 0; i < n; ++i) {
        eig[i] = a[i][i];
    }
    return eig;
}

// Solves the dense symmetric-definite problem  A q = theta B q  with B positive
// definite. Returns the eigenvalues in increasing order and the B-orthonormal
// eigenvectors as the columns of q.
inline std::vector<double> generalized_eigen(const DenseMatrix& A, const DenseMatrix& B, DenseMatrix& q) {
    const std::size_t n = A.size();
    // B = L L^T
    DenseMatrix L(n, std::vector<double>(n, 0.0));
    for (std::size_t j = 0; j < n; ++j) {
        double d = B[j][j];
        for (std::size_t k = 0; k < j; ++k) {
            d -= L[j][k] * L[j][k];
        }
        if (d <= 0.0) {
            throw std::runtime_error("generalized_eigen: B is not positive definite");
        }
        L[j][j] = std::sqrt(d);
        for (std::size_t i = j + 1; i < n; ++i) {
            double s = B[i][j];
            for (std::size_t k = 0; k < j; ++k) {
                s -= L[i][k] * L[j][k];
            }
            L[i][j] = s / L[j][j];
        }
    }
    // C = L^{-1} A L^{-T}: forward substitution on the columns, then on the rows.
    auto forward = [&](std::vector<double> b) {
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t k = 0; k < i; ++k) {
                b[i] -= L[i][k] * b[k];
            }
            b[i] /= L[i][i];
        }
        return b;
    };
    DenseMatrix W(n);  // W = L^{-1} A, row i
    for (std::size_t j = 0; j < n; ++j) {
        std::vector<double> col(n);
        for (std::size_t i = 0; i < n; ++i) {
            col[i] = A[i][j];
        }
        col = forward(col);
        for (std::size_t i = 0; i < n; ++i) {
            W[i].resize(n);
            W[i][j] = col[i];
        }
    }
    DenseMatrix C(n);
    for (std::size_t i = 0; i < n; ++i) {
        C[i] = forward(W[i]);  // row i of C = W L^{-T} is L^{-1} applied to row i of W
    }
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = i + 1; j < n; ++j) {
            C[i][j] = C[j][i] = 0.5 * (C[i][j] + C[j][i]);
        }
    }
    DenseMatrix V;
    std::vector<double> eig = jacobi_eigen(C, V);

    std::vector<std::size_t> order(n);
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](std::size_t i, std::size_t j) { return eig[i] < eig[j]; });

    // q = L^{-T} V, by back substitution on every column.
    q.assign(n, std::vector<double>(n, 0.0));
    std::vector<double> sorted(n);
    for (std::size_t c = 0; c < n; ++c) {
        const std::size_t src = order[c];
        sorted[c] = eig[src];
        std::vector<double> y(n);
        for (std::size_t i = 0; i < n; ++i) {
            y[i] = V[i][src];
        }
        for (std::size_t ii = n; ii-- > 0;) {
            for (std::size_t k = ii + 1; k < n; ++k) {
                y[ii] -= L[k][ii] * y[k];
            }
            y[ii] /= L[ii][ii];
        }
        for (std::size_t i = 0; i < n; ++i) {
            q[i][c] = y[i];
        }
    }
    return sorted;
}

struct EigenResult {
    std::vector<double> values;                // increasing
    std::vector<std::vector<double>> vectors;  // M-orthonormal
    std::size_t iterations;
};

// The n_wanted smallest eigenpairs of K x = lambda M x, using a block of
// block_size vectors. Iterates until the wanted Ritz values change by less than
// tol (relative) between two sweeps.
inline EigenResult subspace_iteration(const CsrMatrix& K, const CsrMatrix& M, std::size_t n_wanted,
                                      std::size_t block_size, double tol = 1e-11, std::size_t max_iter = 500) {
    const std::size_t n = K.size();
    const std::size_t p = block_size;

    // Deterministic pseudo-random start (a linear congruential generator).
    std::vector<std::vector<double>> X(p, std::vector<double>(n));
    unsigned long long state = 12345;
    for (auto& x : X) {
        for (double& v : x) {
            state = state * 6364136223846793005ULL + 1442695040888963407ULL;
            v = static_cast<double>(state >> 11) / static_cast<double>(1ULL << 53) - 0.5;
        }
    }
    std::vector<std::vector<double>> Y(p, std::vector<double>(n, 0.0));
    std::vector<double> theta_old(p, 0.0);

    for (std::size_t it = 1; it <= max_iter; ++it) {
        for (std::size_t j = 0; j < p; ++j) {
            solve_pcg(K, M.multiply(X[j]), Y[j], 1e-13);
        }
        std::vector<std::vector<double>> KY(p), MY(p);
        for (std::size_t j = 0; j < p; ++j) {
            KY[j] = K.multiply(Y[j]);
            MY[j] = M.multiply(Y[j]);
        }
        DenseMatrix Kr(p, std::vector<double>(p)), Mr(p, std::vector<double>(p));
        for (std::size_t i = 0; i < p; ++i) {
            for (std::size_t j = i; j < p; ++j) {
                Kr[i][j] = Kr[j][i] = dot(Y[i], KY[j]);
                Mr[i][j] = Mr[j][i] = dot(Y[i], MY[j]);
            }
        }
        DenseMatrix Q;
        const std::vector<double> theta = generalized_eigen(Kr, Mr, Q);
        for (std::size_t j = 0; j < p; ++j) {
            std::fill(X[j].begin(), X[j].end(), 0.0);
            for (std::size_t i = 0; i < p; ++i) {
                const double qij = Q[i][j];
                for (std::size_t k = 0; k < n; ++k) {
                    X[j][k] += qij * Y[i][k];
                }
            }
        }
        // Y = X is a good warm start for the next solves (K^{-1} M x = x / lambda).
        for (std::size_t j = 0; j < p; ++j) {
            Y[j] = X[j];
            for (double& v : Y[j]) {
                v /= theta[j];
            }
        }

        double change = 0.0;
        for (std::size_t j = 0; j < n_wanted; ++j) {
            change = std::max(change, std::abs(theta[j] - theta_old[j]) / theta[j]);
        }
        theta_old = theta;
        if (change < tol) {
            X.resize(n_wanted);
            return {std::vector<double>(theta.begin(), theta.begin() + static_cast<long>(n_wanted)), X, it};
        }
    }
    throw std::runtime_error("subspace_iteration: no convergence");
}

}  // namespace fem
