#pragma once

#include <cstddef>
#include <utility>
#include <vector>

#include "core/factorization/lu.hpp"
#include "core/matrix/banded.hpp"
#include "core/vector/utils.hpp"
#include "fem/assembler.hpp"
#include "fem/fn_wrapper.hpp"
#include "fem/mesh.hpp"
#include "fem/problem.hpp"


struct SolverParams {
    double tolerance{1e-14};
    size_t max_iterations{1000};
    double relaxation{1.0};
};


struct SystemAssembly {
    const Mesh1D& mesh;
    BandMatrix<double> system_matrix;
    std::vector<double> rhs_vector;
    DenseMatrix<double> local_matrix;
    std::vector<double> local_vector;

    SystemAssembly(const Mesh1D& mesh) :
        mesh{mesh},
        system_matrix{mesh.total_dof_count(), mesh.element_dof_count() - 1},
        rhs_vector(mesh.total_dof_count(), 0),
        local_matrix{mesh.element_dof_count(), mesh.element_dof_count()},
        local_vector(mesh.element_dof_count(), 0) {}

    size_t n() const { return system_matrix.cols(); }
    size_t n_local() const { return local_matrix.cols(); }

    void reset() {
        system_matrix.fill(0);
        std::ranges::fill(rhs_vector, 0);
    }
};


template <Fn<double(double)> F>
void project_to_solution_space(F fn, SystemAssembly& s, double* out_solution) {
    auto fn_wrapper = WrapFromGlobal{fn};
    for (auto iter = s.mesh.iter(); iter.move_next();) {
        auto fe = iter.current();
        calculate_local_mass([](double xi) { return 1.0; }, fe, s.local_matrix);
        add_local_matrix(s.system_matrix, s.local_matrix, fe.indices);

        calculate_local_load(
            fn_wrapper.wrap_for(0.0, time, nullptr), fe, s.rhs_vector
        );
        add_local_vector(
            s.rhs_vector.data(), s.local_vector.data(), fe.indices,
            fe.basis->count()
        );
    }
    Lu::solve(s.system_matrix, s.rhs_vector.data(), out_solution);
}


template <FnWrapper Lambda, FnWrapper Sigma, FnWrapper Source>
void assemble_for_fixed_point_iter(
    SystemAssembly& s,
    double time,
    double delta_time,
    Lambda lambda_wrapper,
    Sigma sigma_wrapper,
    Source source_wrapper,
    const double* q_prev,
    const double* q0,
    SolverParams params
) {
    for (auto iter = s.mesh.iter(); iter.move_next();) {
        auto fe = iter.current();
        // 1. A += G^
        s.local_matrix.fill(0);
        calculate_local_stiffness(
            lambda_wrapper.wrap_for(time, fe, q0), fe, s.local_matrix
        );
        add_local_matrix(s.system_matrix, s.local_matrix, fe.indices);

        // 2. A += M^/dt, b += (M^/dt)q_prev
        s.local_matrix.fill(0);
        calculate_local_mass(
            sigma_wrapper.wrap_for(time, fe, q0), fe, s.local_matrix
        );
        add_local_matrix(
            s.system_matrix, s.local_matrix, fe.indices,
            /*scale=*/1.0 / delta_time
        );
        add_local_mat_vec(
            s.local_matrix, q_prev, fe.indices, s.rhs_vector.data(),
            /*scale=*/1.0 / delta_time
        );

        // 3. b += b^
        std::ranges::fill(s.local_vector, 0.0);
        calculate_local_load(
            source_wrapper.wrap_for(time, fe, q0), fe, s.local_vector.data()
        );
        add_local_vector(
            s.rhs_vector.data(), s.local_vector.data(), fe.indices,
            fe.basis->count()
        );
    }
    apply_bc(s.mesh.first_bc(), 0, time, s);
    apply_bc(s.mesh.second_bc(), s.mesh.total_dof_count() - 1, time, s);
}


template <FnWrapper Lambda, FnWrapper Sigma, FnWrapper Source>
void assemble_for_newton_method(
    SystemAssembly& s,
    double time,
    double delta_time,
    Lambda lambda_wrapper,
    Sigma sigma_wrapper,
    Source source_wrapper,
    double* q,
    double* q_prev,
    double* q0,
    SolverParams params
) {
    for (auto iter = s.mesh.iter(); iter.move_next();) {
        auto fe = iter.current();
        // 1. A += G^
        calculate_local_stiffness(
            lambda_wrapper.wrap_for(time, fe, q0), fe, s.local_matrix
        );
        add_local_matrix(s.system_matrix, s.local_matrix, fe.indices);

        // 2. A += M^/dt, b += (M^/dt)q_prev
        calculate_local_mass(
            sigma_wrapper.wrap_for(time, fe, q0), fe, s.local_matrix
        );
        add_local_matrix(s.system_matrix, s.local_matrix, fe.indices);
        add_local_mat_vec(
            s.local_matrix, q_prev, fe.indices, s.rhs_vector.data()
        );

        // 3. b += b^
        calculate_local_load(
            source_wrapper.wrap_for(time, fe, q0), fe, s.local_vector.data()
        );
        add_local_vector(
            s.rhs_vector.data(), s.local_vector.data(), fe.indices,
            fe.basis->count()
        );

        // TODO: АДСКИЙ ПИЗДЕЦ
    }
    apply_bc(s.mesh.first_bc(), 0, time, s);
    apply_bc(s.mesh.second_bc(), s.mesh.total_dof_count() - 1, time, s);
}


template <IsParabolicProblem Problem>
class ParabolicSolver {
    const Problem& _problem;
    SolverParams _params;

    SystemAssembly _s;
    std::unique_ptr<double[]> _buffer;
    double* _q;
    double* _q_prev;
    double* _q_0;
    double* _aq;
    size_t _i;

public:
    ParabolicSolver(const Problem& problem, SolverParams params) :
        _problem{problem},
        _params{params},
        _s{problem.mesh},
        _buffer{make_unique_array(4 * problem.mesh.total_dof_count(), 0.0)},
        _i{0} {
        _q = _buffer.get() + _s.n();
        _q_prev = _q + _s.n();
        _q_0 = _q_prev + _s.n();
        _aq = _q_0 + _s.n();

        project_to_solution_space(_problem.initial_solution, _s, _q_prev);
        std::copy_n(_q_prev, _s.n(), _q_0);
    }

    const double* current() const { return _q_prev; }
    double current_time() const { return _problem.time_points[_i]; }

    bool calc_next() {
        if (_i == _problem.time_points.size()) return false;
        ++_i;
        double t = _problem.time_points[_i];
        double dt = t - _problem.time_points[_i - 1];

        // Implicit solver
        for (size_t k = 0; k < _params.max_iterations; ++k) {
            auto* b = _s.rhs_vector.data();
            _s.reset();

            assemble_for_fixed_point_iter(
                _s, t, dt, _problem.lambda, _problem.sigma, _problem.source,
                _q_prev, _q_0, _params
            );
            Lu::solve(_s.system_matrix, b, _q);
            mix(_q, _q_0, _s.n(), _params.relaxation, _q);

            // Calc residual
            mul(_s.system_matrix, _q, _aq);

            std::swap(_q, _q_0);
            if (distance(_aq, b, _s.n()) < _params.tolerance * norm(b, _s.n()))
                break;
        }
        std::swap(_q, _q_0);
        std::swap(_q, _q_prev);
        return true;
    }
};
