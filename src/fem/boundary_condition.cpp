#include "fem/boundary_condition.hpp"

#include "fem/solver.hpp"


void apply_bc(
    const BoundaryCondition& condition,
    size_t dof,
    double time,
    SystemAssembly& s
) {

    std::visit([=, &s]<class T>(const T& bc) {
        if constexpr (std::is_same_v<DirichletCondition, T>) {
            fill_row(s.system_matrix, dof, 0.0);
            s.system_matrix.diag(dof) = 1.0;
            s.rhs_vector[dof] = bc.value(time);
        }
        else if constexpr (std::is_same_v<NeumanCondition, T>) {
            s.rhs_vector[dof] += bc.flux(time);
        }
        else if constexpr (std::is_same_v<RobinCondition, T>) {
            double beta = bc.beta(time);
            double u_beta = bc.u_beta(time);
            s.system_matrix.diag(dof) += beta;
            s.rhs_vector[dof] += beta * u_beta;
        }
    }, condition);
}
