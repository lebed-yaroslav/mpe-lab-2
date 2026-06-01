#pragma once
#include <cstddef>

#include "basis.hpp"
#include "core/quadratures.hpp"


struct Segment {
    double a, b;

    // Reference geometry ξ ∈ [-1, 1] coordinate system:
    double ref_jacobian() const { return 0.5 * (b - a); }
    double to_global_point(double xi) const {
        return 0.5 * ((a + b) + xi * (b - a));
    }
};

/**
 * @brief Temporary finite element proxy object
 * @tparam Basis Type of basis from fem/basis.hpp
 */
struct FiniteElement {
    Segment segment;
    const size_t* indices;
    const IBasis* basis;
    const Quadratures& quadratures;


    double evaluate(double xi, const double* q) const {
        double value = 0;
        for (size_t i = 0; i < basis->count(); ++i)
            value += q[indices[i]] * basis->value(i, xi);
        return value;
    }

    double evaluate_derivatives(double xi, const double* q) const {
        double value = 0;
        for (size_t i = 0; i < basis->count(); ++i)
            value += q[indices[i]] * basis->derivative(i, xi);
        return value;
    }
};
