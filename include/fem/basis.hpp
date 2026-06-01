#pragma once
#include <cstddef>


class IBasis {
public:
    virtual size_t count() const = 0;
    virtual double node(size_t i) const = 0;
    virtual double value(size_t i, double xi) const = 0;
    virtual double derivative(size_t i, double xi) const = 0;
};

namespace basis {
    /**
     * @brief Quadratic basis for reference segment ξ ∈ [-1, 1]
     */
    struct P2Lagrange1D : public IBasis {
        inline size_t count() const override { return 3; }

        double node(size_t i) const override;
        double value(size_t i, double xi) const override;
        double derivative(size_t i, double xi) const override;
    };

    const P2Lagrange1D P2_LAGRANGE_1D{};
}
