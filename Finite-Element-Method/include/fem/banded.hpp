#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <vector>

namespace fem {

// Symmetric banded matrix with a direct Cholesky solver.
//
// Only the lower band is stored, row by row: row i holds the entries
// a(i, i - bw), ..., a(i, i), so every row has bw + 1 slots and entries
// outside the matrix (j < 0) are simply never touched. The factor L with
// A = L L^T has the same band, so it overwrites A in place. The cost is
// about n bw^2 / 2 flops for the factorization and 2 n bw per solve, which is
// cheap when the unknowns are numbered so that coupled unknowns are close,
// for example column by column on a long, thin structured mesh.
//
// Unlike conjugate gradients the cost does not depend on the condition
// number, which matters when the coefficients vary over many orders of
// magnitude (topology optimization mixes solid and almost-void material).
class BandMatrix {
public:
    BandMatrix(std::size_t n, std::size_t bw) : n_(n), bw_(bw), a_(n * (bw + 1), 0.0) {}

    std::size_t size() const { return n_; }
    std::size_t bandwidth() const { return bw_; }

    void clear() { std::fill(a_.begin(), a_.end(), 0.0); }

    // Adds v to a(i, j). Entries above the diagonal are ignored, so a
    // symmetric element matrix can be added in full.
    void add(std::size_t i, std::size_t j, double v) {
        if (j > i) {
            return;
        }
        if (i - j > bw_) {
            throw std::out_of_range("BandMatrix::add: entry outside the band");
        }
        a_[slot(i, j)] += v;
    }

    // Overwrites the matrix with its Cholesky factor L.
    void factorize() {
        for (std::size_t i = 0; i < n_; ++i) {
            const std::size_t j0 = i > bw_ ? i - bw_ : 0;
            for (std::size_t j = j0; j <= i; ++j) {
                // s = a(i, j) - sum_k L(i, k) L(j, k) over the overlap of both bands.
                const std::size_t k0 = std::max(j0, j > bw_ ? j - bw_ : 0);
                const double* li = &a_[slot(i, k0)];
                const double* lj = &a_[slot(j, k0)];
                double s = a_[slot(i, j)];
                for (std::size_t k = 0; k < j - k0; ++k) {
                    s -= li[k] * lj[k];
                }
                if (j < i) {
                    a_[slot(i, j)] = s / a_[slot(j, j)];
                } else {
                    if (!(s > 0.0)) {
                        throw std::runtime_error("BandMatrix::factorize: matrix not positive definite at row " +
                                                 std::to_string(i));
                    }
                    a_[slot(i, i)] = std::sqrt(s);
                }
            }
        }
    }

    // Solves L L^T x = b in place (after factorize()).
    void solve(std::vector<double>& b) const {
        for (std::size_t i = 0; i < n_; ++i) {
            const std::size_t j0 = i > bw_ ? i - bw_ : 0;
            double s = b[i];
            for (std::size_t j = j0; j < i; ++j) {
                s -= a_[slot(i, j)] * b[j];
            }
            b[i] = s / a_[slot(i, i)];
        }
        for (std::size_t i = n_; i-- > 0;) {
            b[i] /= a_[slot(i, i)];
            const std::size_t j0 = i > bw_ ? i - bw_ : 0;
            for (std::size_t j = j0; j < i; ++j) {
                b[j] -= a_[slot(i, j)] * b[i];
            }
        }
    }

private:
    std::size_t slot(std::size_t i, std::size_t j) const { return i * (bw_ + 1) + (j + bw_ - i); }

    std::size_t n_;
    std::size_t bw_;
    std::vector<double> a_;
};

}  // namespace fem
