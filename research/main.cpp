#include "core/matrix/banded.hpp"
#include "core/factorization/lu.hpp"
#include <cstddef>
#include <print>
#include <vector>

int main() {
    auto matrix = BandMatrix<double>::from_band<4, 1>(
        0, 6, 10,
        3, 11, 10,
        3, 11, 10,
        3, 11, 0
    );
    auto lu = Lu::factorize(std::move(matrix));
    std::vector<double> rhs{12, 41, 65, 74};
    std::vector<double> x(4, 0.0);

    lu->solve(rhs.data(), x.data());

    for (auto xi : x)
        std::print("{}\t", xi);

    return 0;
}
