#pragma once
#include <cassert>
#include <cstddef>

#include "core/matrix/banded.hpp"
#include "core/matrix/dense.hpp"
#include "fem/basis.hpp"
#include "fem/finite_element.hpp"
#include "util.hpp"


/**
 * @brief Calculates stiffness G[i,j] = ∫ λ(ξ) ∇φi(ξ)⋅∇φj(ξ) dΩ,
 * where ξ - coordinates of reference element space
 */
template <Fn<double(double)> F>
void calculate_local_stiffness(
    F lambda_at_xi,
    const FiniteElement& fe,
    DenseMatrix<double>& out_local_matrix
) {
    assert(out_local_matrix.rows() == fe.basis->count());
    assert(out_local_matrix.cols() == fe.basis->count());

    // Constant for segment
    const double INV_J = 1.0 / fe.segment.ref_jacobian();

    for (size_t i = 0; i < fe.basis->count(); ++i) {
        for (size_t j = 0; j < fe.basis->count(); ++j) {
            double value = 0;
            for (auto [xi, w] : fe.quadratures) {
                // ∇_x φ = (J^-1) ∇_ξ φ
                double dphi_i_dxi = fe.basis->derivative(i, xi);
                double dphi_j_dxi = fe.basis->derivative(j, xi);

                value += (lambda_at_xi(xi) * dphi_i_dxi * dphi_j_dxi) * w;
            }
            value *= INV_J; // J * (J^-1) * (J^-1)
            out_local_matrix[i, j] += value;
        }
    }
}

/**
 * @brief Calculates mass M[i,j] = ∫ γ(ξ) φi(ξ) φj(ξ) dΩ,
 * where ξ - coordinates of reference element space
 */
template <Fn<double(double)> F>
void calculate_local_mass(
    F gamma_at_xi,
    const FiniteElement& fe,
    DenseMatrix<double>& out_local_matrix
) {
    assert(out_local_matrix.rows() == fe.basis->count());
    assert(out_local_matrix.cols() == fe.basis->count());

    const double J = fe.segment.ref_jacobian();

    for (size_t i = 0; i < fe.basis->count(); ++i) {
        for (size_t j = 0; j < fe.basis->count(); ++j) {
            double value = 0;
            for (auto [xi, w] : fe.quadratures) {
                double phi_i = fe.basis->value(i, xi);
                double phi_j = fe.basis->value(j, xi);

                value += (gamma_at_xi(xi) * phi_i * phi_j) * w;
            }
            value *= J; // J is constant on element
            out_local_matrix[i, j] += value;
        }
    }
}


/**
 * @brief Calculates load bi = ∫ f(ξ) φi(ξ) dΩ,
 * where ξ - coordinates of reference element space
 */
template <Fn<double(double)> F>
void calculate_local_load(
    F source_at_xi,
    const FiniteElement& fe,
    double* out_local_load
) {
    const double J = fe.segment.ref_jacobian();

    for (size_t i = 0; i < fe.basis->count(); ++i) {
        double value = 0;
        for (auto [xi, w] : fe.quadratures) {
            double phi_i = fe.basis->value(i, xi);
            value += (source_at_xi(xi) * phi_i) * w;
        }
        value *= J; // J is constant on element
        out_local_load[i] += value;
    }
}


inline void add_local_matrix(
    BandMatrix<double>& global_matrix,
    const DenseMatrix<double>& local_matrix,
    const size_t* indices,
    double scale = 1.0
) {
    for (size_t i = 0; i < local_matrix.rows(); ++i) {
        const size_t gi = indices[i];
        for (size_t j = 0; j < local_matrix.cols(); ++j) {
            const size_t gj = indices[j];
            global_matrix[gi, gj] += scale * local_matrix[i, j];
        }
    }
}


inline void add_local_vector(
    double* global_vector,
    const double* local_vector,
    const size_t* indices,
    size_t n_local,
    double scale = 1.0
) {
    for (size_t i = 0; i < n_local; ++i) {
        const size_t gi = indices[i];
        global_vector[gi] += scale * local_vector[i];
    }
}


inline void add_local_mat_vec(
    const DenseMatrix<double>& local_matrix,
    const double* global_vector,
    const size_t* indices,
    double* out_global_vector,
    double scale = 1.0
) {
    for (size_t i = 0; i < local_matrix.rows(); ++i) {
        const size_t gi = indices[i];
        double value = 0;
        for (size_t j = 0; j < local_matrix.cols(); ++j) {
            const size_t gj = indices[j];
            value += local_matrix[i, j] * global_vector[gj];
        }
        out_global_vector[gi] += value;
    }
}
