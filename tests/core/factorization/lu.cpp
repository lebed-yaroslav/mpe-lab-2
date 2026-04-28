#include "gtest/gtest.h"
#include <gtest/gtest.h>

#include <cstddef>
#include <ostream>
#include <vector>

#include "core/factorization/lu.hpp"
#include "core/matrix/banded.hpp"

using namespace testing;

const double eps = 1e-15;


struct LuFactorizeTestCase {
    std::string name;
    BandMatrix<double> input;
    BandMatrix<double> expected_lu;
};
class LuFactorizeTest : public TestWithParam<LuFactorizeTestCase> {};

void PrintTo(const LuFactorizeTestCase& tc, std::ostream* out) {
    *out << tc.name;
}


TEST_P(LuFactorizeTest, ProducesExpectedLu) {
    const auto& [name, input, expected_lu] = GetParam();
    const size_t w = input.width();
    const size_t n = input.cols();

    auto matrix = input;

    auto lu_opt = Lu::factorize(std::move(matrix));
    ASSERT_TRUE(lu_opt.has_value());

    for (size_t j = 0; j < n; ++j) {
        for (size_t d = 0; d < w; ++d) {
            double expected = expected_lu.band()[j, d];
            double actual = lu_opt->raw().band()[j, d];
            ASSERT_NEAR(expected, actual, eps)
                 << "Mismatch at [d=" << d << ", j=" << j << "] in test case '" << name << "'";
        }
    }
}

INSTANTIATE_TEST_SUITE_P(
    LuFactorize,
    LuFactorizeTest,
    Values(
        LuFactorizeTestCase {
            .name = "Diagonal4X4_Unchanged",
            .input = BandMatrix<double>::from_band<6, 0>(
                1, 2, 3, 4, 5, 6
            ),
            .expected_lu = BandMatrix<double>::from_band<6, 0>(
                1, 2, 3, 4, 5, 6
            )
        },
        LuFactorizeTestCase {
            .name = "Tridiagonal3X3",
            .input = BandMatrix<double>::from_band<3, 1>(
                0, 5, 10,
                3, 11, 10,
                3, 11, 0
            ),
            .expected_lu = BandMatrix<double>::from_band<3, 1>(
                0, 5, 2,
                3, 5, 2,
                3, 5, 0
            )
        },
        LuFactorizeTestCase {
            .name = "WideBand6X6",
            .input = BandMatrix<double>::from_band<6, 2>(
                0, 0, 7, 7, 42,
                0, -1, 6, 8, 35,
                1, -1, 9, 11, 28,
                1, -1, 3, 16, 21,
                1, -1, -5, 23, 0,
                1, -1, -15, 0, 0
            ),
            .expected_lu = BandMatrix<double>::from_band<6, 2>(
                0, 0, 7, 1, 6,
                0, -1, 7, 2, 5,
                1, -2, 7, 3, 4,
                1, -3, 7, 4, 3,
                1, -4, 7, 5, 0,
                1, -5, 7, 0, 0
            )
        }
    )
);


struct LuSolveTestCase {
    std::string name;
    BandMatrix<double> matrix;
    std::vector<double> rhs;
    std::vector<double> expected_x;
};
class LuSolveTest : public TestWithParam<LuSolveTestCase> {};

void PrintTo(const LuSolveTestCase& tc, std::ostream* out) {
    *out << tc.name;
}

TEST_P(LuSolveTest, ProducesExpectedResult) {
    const auto& [name, matrix, rhs, expected_x] = GetParam();
    const size_t n = expected_x.size();
    std::vector x(n, 0.0);
    auto a = matrix; 

    auto lu_opt = Lu::factorize(std::move(a));
    ASSERT_TRUE(lu_opt.has_value());

    lu_opt->solve(rhs.data(), x.data());
    for (size_t i = 0; i < n; ++i)
        ASSERT_NEAR(expected_x[i], x[i], eps)
            << "Mismatch at [i=" << i << "] in test case '" << name << "'";
}

INSTANTIATE_TEST_SUITE_P(
    LuSolve,
    LuSolveTest,
    Values(
        LuSolveTestCase {
            .name = "Diagonal3X3",
            .matrix = BandMatrix<double>::from_band<3, 0>(
                3, 2, 1
            ),
            .rhs = {3, 4, 3},
            .expected_x = {1, 2, 3}
        },
        LuSolveTestCase {
            .name = "Tridiagonal3X3",
            .matrix = BandMatrix<double>::from_band<3, 1>(
                0, 5, 10,
                3, 11, 10,
                3, 11, 0
            ),
            .rhs = {11, 41, 53},
            .expected_x = {1, 2, 3}
        },
        LuSolveTestCase {
            .name = "Tridiagonal4X4",
            .matrix = BandMatrix<double>::from_band<4, 1>(
                0, 6, 10,
                3, 11, 10,
                3, 11, 10,
                3, 11, 0
            ),
            .rhs = {12, 41, 65, 74},
            .expected_x = {1, 2, 3, 4}
        },
         LuSolveTestCase {
            .name = "WideBand6X6",
            .matrix = BandMatrix<double>::from_band<6, 2>(
                0, 0, 5, -1, -3,
                0, 2, 5, -1, -3,
                4, 2, 5, -1, -3,
                4, 2, 5, -1, 3,
                4, 2, 5, 1, 0,
                -4, -2, -5, 0, 0
            ),
            .rhs = {21, 31, 38, -3, 0, -13},
            .expected_x = {1, 2, 3, 4, 5, 6}
        }
    )
);
