#pragma once
#include "fem/fn_wrapper.hpp"
#include "fem/solver.hpp"


template <
    FnWrapper Lambda,
    FnWrapper Sigma,
    FnWrapper Source
>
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
        calculate_local_stiffness(lambda_wrapper.wrap_for(time, fe, q0), fe, s.local_matrix);
        add_local_matrix(s.system_matrix, s.local_matrix, fe.indices);

        // 2. A += M^/dt, b += (M^/dt)q_prev
        calculate_local_mass(sigma_wrapper.wrap_for(time,  fe, q0), fe, s.local_matrix);
        add_local_matrix(s.system_matrix, s.local_matrix, fe.indices);
        add_local_mat_vec(s.local_matrix, q_prev, fe.indices, s.rhs_vector.data());

        // 3. b += b^
        calculate_local_load(source_wrapper.wrap_for(time, fe, q0), fe, s.local_vector.data());
        add_local_vector(s.rhs_vector.data(), s.local_vector.data(), fe.indices, fe.basis->count());

        // TODO: АДСКИЙ ПИЗДЕЦ
        
    }
    apply_bc(s.mesh.first_bc(), 0, time, s);
    apply_bc(s.mesh.second_bc(), s.mesh.total_dof_count() - 1, time, s);
}