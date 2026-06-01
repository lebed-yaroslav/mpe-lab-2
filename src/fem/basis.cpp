#include "fem/basis.hpp"

#include <cassert>
#include <cstddef>


namespace basis {
    double P2Lagrange1D::node(size_t i) const {
        assert(i < count());
        switch (i) {
            case 0: return -1.0;
            case 1: return 0.0;
            case 2: return 1.0;
        }
        return 0;
    }

    double P2Lagrange1D::value(size_t i, double xi) const {
        assert(i < count());
        switch (i) {
            case 0: return 0.5 * xi * (xi - 1);
            case 1: return 1.0 - xi * xi;
            case 2: return 0.5 * xi * (xi + 1);
        }
        return 0;
    }

    double P2Lagrange1D::derivative(size_t i, double xi) const {
        assert(i < count());
        switch (i) {
            case 0: return xi - 0.5;
            case 1: return -2.0 * xi;
            case 2: return xi + 0.5;
        }
        return 0;
    }
}
