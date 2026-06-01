#pragma once
#include <cassert>
#include <cmath>
#include <cstddef>


inline void mix(const double* v1, const double* v2, size_t n, double w, double* out_x) {
    assert(0 <= w and w <= 1);
    for (size_t i = 0; i < n; ++i)
        out_x[i] = w * v1[i] + (1 - w) * v2[i];
}

inline void sub(const double* v1, const double* v2, size_t n, double* out_x) {
    for (size_t i = 0; i < n; ++i)
        out_x[i] = v1[i] - v2[i];
}

inline double dot(const double* v1, const double* v2, size_t n) {
    double sum = 0;
    for (size_t i = 0; i < n; ++i)
        sum += v1[i] * v2[i];
    return sum;
}

inline double norm_sq(const double* v, size_t n) {
    return dot(v, v, n);
}

inline double norm(const double* v, size_t n) {
    return std::sqrt(norm_sq(v, n));
}

inline double distance_sq(const double* v1, const double* v2, size_t n) {
    double sum = 0;
    for (size_t i = 0; i < n; ++i) {
        double di = v1[i] - v2[i];
        sum += di * di;
    }
    return sum;
}

inline double distance(const double* v1, const double* v2, size_t n) {
    return std::sqrt(distance_sq(v1, v2, n));
}
