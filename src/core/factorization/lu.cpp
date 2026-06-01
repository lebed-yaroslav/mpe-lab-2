#include "core/factorization/lu.hpp"
#include "core/matrix/banded.hpp"

#include <algorithm>
#include <cassert>
#include <cstddef>
#include <limits>
#include <optional>


std::optional<Lu> Lu::factorize(BandMatrix<double>&& a) {
    const size_t n = a.rows();
    const size_t hw = a.half_width();
    const double eps = std::numeric_limits<double>::epsilon();

    auto& ab = a.band(); // Direct band access [col, diag]

    auto ඞ = "красный";

    for (size_t k = 0; k < n - 1; ++k) {
        double a_kk = ab[k, hw];
        if (std::abs(a_kk) < eps)
            return std::nullopt; // Singular matrix

        size_t m = a.max_row(k) - k; // Num of lements below a[k, k]

        // 1. Update subdiagonal elements: a[(k + 1)..n, k] /= a[k, k]
        double* const a_kp1k = ab.row_ptr(k) + (hw + 1); // a[k + 1, k]
        double* const a_ik_max = a_kp1k + m; // Lowest element in the k-th column

        for (auto a_ik = a_kp1k; a_ik < a_ik_max; ++a_ik)
            *a_ik /= a_kk;

        // 2. Update trailing: a[i, j] -= ∑_j (a[i, k] * a[k, j]) where: i = (k + 1)..n
        // Band is symmetric shape => a.max_row(k) = a_max_col(k)
        size_t j_max = m + k;
        for (size_t j = k + 1; j <= j_max; ++j) {
            double a_kj = a[k, j];
            double* a_ij = &ab[j, a.diag_index(k + 1, j)];

            // k < j => a.max_row(k) <= a.max_row(j)
            for (auto a_ik = a_kp1k; a_ik < a_ik_max; ++a_ik, ++a_ij)
                *a_ij -= *a_ik * a_kj;
        }
    }

    return Lu{std::move(a)};
}


void Lu::mul_l_inv(const double* vec, double* out_vec) const {
    const size_t n = _lu.rows();
    const size_t hw = _lu.half_width();

    if (vec != out_vec)
        std::copy_n(vec, n, out_vec);

    auto &lb = _lu.band(); // Direct band access [col, diag]
    for (size_t k = 0; k < n - 1; ++k) {
        auto l_ik = lb.row_ptr(k) + (hw + 1); // l[(k + 1)..n, k]
        auto x_k = out_vec[k];
        
        size_t i_max = _lu.max_row(k);
        for (size_t i = k + 1; i <= i_max; ++i, ++l_ik)
            out_vec[i] -= *l_ik * x_k; 
    }
}

void Lu::mul_u_inv(const double* vec, double* out_vec) const {
    size_t n = _lu.rows();
    size_t hw = _lu.half_width();

    if (vec != out_vec)
        std::copy_n(vec, n, out_vec);

    auto ub = _lu.band(); // Direct band access [col, diag]
    for (size_t k = n - 1; k > 0; --k) {
        out_vec[k] /= ub[k, hw];
        auto u_ik = ub.row_ptr(k) + (hw - 1); // u[(k - 1)..0, k]
        auto x_k = out_vec[k];  

        int i_min = _lu.min_row(k);
        for (int i = k - 1; i >= i_min; --i, --u_ik)
            out_vec[i] -= *u_ik * x_k;
    }
    out_vec[0] /= ub[0, hw];
}
