#pragma once
#include "fem/fn_wrapper.hpp"
#include "fem/mesh.hpp"
#include "util.hpp"


template <class Problem>
concept IsParabolicProblem = requires (Problem problem) {
    requires std::same_as<decltype(problem.mesh), Mesh1D>;
    requires std::same_as<decltype(problem.time_points), std::vector<double>>;
    requires Fn<decltype(problem.initial_solution), double(double)>;
    requires FnWrapper<decltype(problem.lambda)>;
    requires FnWrapper<decltype(problem.sigma)>;
    requires FnWrapper<decltype(problem.source)>;
};

template <
    Fn<double(double)> InitialSolution,
    FnWrapper Lambda,
    FnWrapper Sigma,
    FnWrapper Source
>
struct ParabolicProblem {
    Mesh1D mesh;
    std::vector<double> time_points;
    InitialSolution initial_solution;
    Lambda lambda;
    Sigma sigma;
    Source source;
};
