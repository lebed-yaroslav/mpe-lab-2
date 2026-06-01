#pragma once
#include <algorithm>
#include <cassert>
#include <concepts>
#include <cstddef>
#include <vector>


template <class T>
class DenseMatrix {
    size_t _cols;
    std::vector<T> _data;

    DenseMatrix(size_t cols, std::vector<T>&& data) :
        _cols{cols},
        _data{data} {}

public:
    // Constructors:
    DenseMatrix(size_t rows, size_t cols, const T& default_value = {}) :
        _cols{cols},
        _data(rows * cols, default_value) {}

    // Utility contructor (primary for testing):
    template <size_t Rows, size_t Cols, std::convertible_to<T> ...Elements>
        requires (sizeof...(Elements) == Rows * Cols)
    static DenseMatrix from_elements(Elements&&... elements) {
        return {Cols, std::vector{static_cast<T>(std::forward<Elements>(elements))...}};
    }

    // Properties:
    size_t rows() const { return (_cols == 0) ? 0 : _data.size() / _cols; }
    size_t cols() const { return _cols; }

    // Accessors:
    template <class Self> // Auto const deduction
    decltype(auto) operator[](this Self&& self, size_t i, size_t j) {
        assert(i < self.rows());
        assert(j < self.cols());
        return self._data[i * self._cols + j];
    }

    const T* row_ptr(size_t i) const { return _data.data() + i * _cols; }
    T* row_ptr(size_t i) { return _data.data() + i * _cols; }

    const T* raw_data() const { return _data.data(); }
    T* raw_data() { return _data.data(); }

    // Operations:
    void fill(const T& value) {
        std::ranges::fill(_data, value);
    }
};
