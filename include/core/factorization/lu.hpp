#pragma once
#include <optional>
#include <sys/stat.h>

#include "core/matrix/banded.hpp"


class Lu {
    BandMatrix<double> _lu;
    Lu(BandMatrix<double>&& lu) : _lu{std::move(lu)} {}

public:
    static std::optional<Lu> factorize(BandMatrix<double>&& matrix);
    inline static Lu from_raw_storage(BandMatrix<double>&& matrix) {
        return {std::move(matrix)};
    }

    inline const BandMatrix<double>& raw() const { return _lu; }

    void mul_l_inv(const double* vec, double* out_vec) const;
    void mul_u_inv(const double* vec, double* out_vec) const;

    inline void solve(const double* rhs, double* out_x) const {
        mul_l_inv(rhs, out_x);
        mul_u_inv(out_x, out_x); // Inplace compatible
    }

    inline void release(BandMatrix<double>& storage) {
        storage = std::move(_lu);
    }

    inline static bool solve(BandMatrix<double>& matrix, const double* rhs, double* out_x) {
        auto lu = Lu::factorize(std::move(matrix));
        if (lu.has_value()) return false;
        lu->solve(rhs, out_x);
        lu->release(matrix);
        return true;
    }
};
