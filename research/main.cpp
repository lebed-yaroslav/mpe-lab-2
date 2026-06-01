#include "fem/problem.hpp"
#include "fem/solver.hpp"


int main() {
    ParabolicProblem problem {
        .mesh = {
            {0.0, 0.5, 1.0},
            &basis::P2_LAGRANGE_1D,
            DirichletCondition {.value = [](double t) { return 0.0; }},
            DirichletCondition {.value = [](double t) { return 1.0; }}
        },
        .time_points = {0.0, 1.0, 2.0},
        .initial_solution = [] (double x) { return x; },
        .lambda = WrapFromGlobal{[] (double x, double t) { return 1.0 / x; }},
        .sigma = WrapFromSolution{[] (double u, double t) { return 1.0 / u; }},
        .source = WrapFromGlobal{[] (double x, double t) { return 1.0 / x; }}
    };

    for (auto solver = ParabolicSolver { problem, SolverParams{} }; solver.calc_next();) {
        auto q = solver.current();
        auto t = solver.current_time();

    }
}
