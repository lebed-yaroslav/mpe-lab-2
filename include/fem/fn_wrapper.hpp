#pragma once
#include "fem/finite_element.hpp"
#include "util.hpp"


template <class Wrapper>
concept FnWrapper = requires (
    Wrapper w,
    double t,
    const FiniteElement& fe,
    const double* q
) {
    { w.wrap_for(t, fe, q) } -> Fn<double(double)>;
};


/**
* @brief Maps function f(x, t) |-> f(x(ξ))
*/
template <Fn<double(double, double)> F>
struct WrapFromGlobal {
    F f;

    auto wrap_for(
        double time,
        const FiniteElement& fe,
        const double* q
    ) const {
         return [this, &fe, time](double xi) {
            return f(fe.segment.to_global_point(xi), time);
        };
    }

    auto wrap_derivative_for(
        double time,
        const FiniteElement& fe,
        const double* q
    ) const {
        return [](double xi, size_t j) { return 0.0; };
    }
};


/**
 * @brief Maps function f(u, time) |-> ~f(u_h(q, ξ))
 */
template <Fn<double(double, double)> F>
struct WrapFromSolution {
    F f;

    auto wrap_for(
        double time,
        const FiniteElement& fe,
        const double* q
    ) const {
         return [this, &fe, q, time](double xi) {
            return f(fe.evaluate(xi, q), time);
        };
    }

    auto wrap_derivative_for(
        double time,
        const FiniteElement& fe,
        const double* q
    ) const {
        return [this, &fe, q, time](double xi, size_t j) {
            return f.derivative(fe.evaluate(xi, q), time)
                * fe.basis->value(j, xi);
        };
    }
};


/**
 * @brief Maps function f(∇u, t) |-> ~f(∇u_h(q, ξ))
 */
template <Fn<double(double, double)> F>
struct WrapFromGradient {
    F f;

    auto wrap_for(
        double time,
        const FiniteElement& fe,
        const double* q
    ) const {
        return [this, &fe, q, time](double xi) {
            double grad_u = fe.evaluate_derivatives(xi, q) / fe.segment.ref_jacobian();
            return f(grad_u, time);
        };
    }

    auto wrap_derivative_for(
        double time,
        const FiniteElement& fe,
        const double* q
    ) const {
        return [this, &fe, q, time](double xi, size_t j) {
            double grad_u = fe.evaluate_derivatives(xi, q) / fe.segment.ref_jacobian();
            return f.derivative(grad_u, time)
                * fe.basis->derivative(j, xi);
        };
    }
};
