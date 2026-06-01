#pragma once
#include <variant>

#include "util.hpp"

/**
 * @brief u = g
 */
struct DirichletCondition {
    // Function of time
    FnPtr<double(double)> value;
};

/**
 * @brief λ(∂u/∂n) = θ
 */
struct NeumanCondition {
    FnPtr<double(double)> flux;
};

/**
 * @brief λ(∂u/∂n) + β(u - uβ) = θ
 */
struct RobinCondition {
    FnPtr<double(double)> beta;
    FnPtr<double(double)> u_beta;
};

using BoundaryCondition = std::variant<
    DirichletCondition,
    NeumanCondition,
    RobinCondition
>;


class SystemAssembly;

void apply_bc(
    const BoundaryCondition& condition,
    size_t dof,
    double time,
    SystemAssembly& s
);
