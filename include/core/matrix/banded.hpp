#pragma once
#include <algorithm>
#include <cassert>
#include <concepts>
#include <csetjmp>
#include <cstddef>

#include "dense.hpp"

/**
 * @brief Compressed band matrix with symmetric band (LAPACK-style format)
 * @details Stored as [col, diag], mapped as (i, j) -> (j, hw + i - j).
 * Example of internal storage:
 * @code {.txt}
 * |a11 a12 a13 0  |    |  *   * a11 a21 a31|
 * |a21 a22 a23 a24| => |  * a12 a22 a32 a42|
 * |a31 a32 a33 a34|    |a13 a23 a33 a43   *|
 * |0   a42 a43 a44|    |a24 a34 a44   *   *|
 * @endcode
 */
template <class T>
class BandMatrix {
    size_t _half_width;
    DenseMatrix<T> _band;

    BandMatrix(size_t half_width, DenseMatrix<T>&& band) :
        _half_width{half_width},
        _band{band} {}

public:
    // Constructors:
    BandMatrix(size_t n, size_t half_width, const T& default_value = {}) :
        _half_width{half_width},
        _band{n, 2 * half_width + 1, default_value}
    {
        assert(half_width < n && "Band half-width must be less than matrix dimension");
    }

    static BandMatrix<T> with_same_profile(const BandMatrix<T>& other) {
        return {other.rows(), other.half_width(), /*default_value=*/T{}};
    }

    template <size_t Cols, size_t HalfWidth, std::convertible_to<T> ...Elements>
        requires (
            HalfWidth < Cols and
            sizeof...(Elements) == (2 * HalfWidth + 1) * Cols
        )
    static BandMatrix<T> from_band(Elements&&... elements) {
        constexpr size_t width = 2 * HalfWidth + 1; 
        return {HalfWidth, DenseMatrix<T>::template from_elements<Cols, width>(std::forward<Elements>(elements)...)};
    }

    // Indexing:
    size_t diag_index(size_t i, size_t j) const { return _half_width + i - j; }
    size_t min_col(size_t row) const { return std::max<size_t>(0, row - _half_width); }
    size_t max_col(size_t row) const { return std::min(rows() - 1, row + _half_width); }
    size_t min_row(size_t col) const { return std::max<size_t>(0, col - _half_width); }
    size_t max_row(size_t col) const { return std::min(cols() - 1, col + _half_width); }

    // Properties:
    size_t rows() const { return _band.rows(); }
    size_t cols() const { return _band.rows(); }
    size_t width() const { return _band.cols(); }
    size_t half_width() const { return _half_width; }

    // Accessors:
    const DenseMatrix<T>& band() const { return _band; }
    DenseMatrix<T>& band() { return _band; }

    template <class Self>
    decltype(auto) operator[](this Self& self, size_t i, size_t j) {
        assert(i < self.rows());
        assert(j < self.cols());
        size_t diag = self.diag_index(i, j);
        assert(0 <= diag and diag < self.width() && "Access outside band");
        return self._band[j, diag];
    }

    template <class Self>
    decltype(auto) diag(this Self&& self, size_t i) {
        assert(i < self.rows());
        return self._band[i, self._half_width];
    }

    const T* raw_data() const { return _band.raw_data(); }
    T* raw_data() { return _band.raw_data(); }

    // Operations:
    void fill(const T& value) {
        _band.fill(value);
    }
};


template <class T>
void fill_row(const BandMatrix<T>& a, size_t i, const T& value) {
    size_t j_min = a.min_col(i);
    size_t j_max = a.max_col(i);
    for (size_t j = j_min; j <= j_max; ++j)
        a[i, j] = value;
}


template <class T>
void mul(const BandMatrix<T>& a, const T* x, T* out_ax) {
    const size_t n = a.rows();
    const size_t m = a.cols();

    for (size_t j = 0; j < a.cols(); ++j) {
        size_t i_min = a.min_row(j);
        size_t i_max = a.max_row(j);
        auto* a_ij = &a[i_min, j]; 
        for (size_t i = a.min_row(j); i <= i_max; ++i, ++a_ij) {
            out_ax[i] += *a_ij * x[j];
        }
    }
}
