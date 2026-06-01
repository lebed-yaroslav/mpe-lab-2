#pragma once
#include <cmath>
#include <vector>

namespace quadrature {
struct Node {
  double point;
  double weight;
};

// [-1, 1]
const std::vector<Node> P5_GAUSS_LEGENDRE{
    Node{-std::sqrt(3.0 / 5.0), 5.0 / 9.0}, Node{0, 8.0 / 9.0},
    Node{std::sqrt(3.0 / 5.0), 5.0 / 9.0}};
} // namespace quadrature

using Quadratures = std::vector<quadrature::Node>;
