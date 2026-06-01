#pragma once
#include <array>
#include <cassert>
#include <cstddef>
#include <vector>

#include "core/quadratures.hpp"
#include "fem/basis.hpp"
#include "fem/boundary_condition.hpp"
#include "fem/finite_element.hpp"


// Hacky iterator 
class FiniteElementIterator {
    const std::vector<double>& _vertices;
    std::array<size_t, 3> _dof_indices{};
    FiniteElement _current;
    size_t _dof_offset;
    size_t _element_index{0};

public:
    FiniteElementIterator(
        const std::vector<double>& vertices,
        const IBasis* basis
    ) :
        _vertices{vertices},
        _dof_indices{0, 1, 2},
        _current{FiniteElement{
            .segment = {vertices[0], vertices[1]},
            .indices = _dof_indices.data(),
            .basis = basis,
            .quadratures = quadrature::P5_GAUSS_LEGENDRE // FIXME: Should be configurable
        }},
        _dof_offset{basis->count() - 1} {}

    inline const FiniteElement& current() { return _current; }

    inline bool move_next() {
        if (_element_index >= _vertices.size() - 2)
            return false;

        ++_element_index;
        for (auto& idx : _dof_indices) idx += _dof_offset;
        _current.segment.a = _current.segment.b;
        _current.segment.b = _vertices[_element_index + 1];
        return true;
    }
};


class Mesh1D {
    std::vector<double> _vertices;
    const IBasis* _fe_basis;
    BoundaryCondition _bc_1;
    BoundaryCondition _bc_2;

  public:
    Mesh1D(
        std::vector<double>&& vertices,
        const IBasis* fe_basis,
        BoundaryCondition bc_1,
        BoundaryCondition bc_2
    ) :
        _vertices{vertices},
        _fe_basis{fe_basis},
        _bc_1{bc_1},
        _bc_2{bc_2}
    {
        assert(vertices.size() >= 2);
    }

    size_t element_count() const { return _vertices.size() - 1; }
    size_t element_dof_count() const { return _fe_basis->count(); }

    size_t total_dof_count() const {
        return (_fe_basis->count() - 1) * element_count() + 1;
    }

    BoundaryCondition first_bc() const { return _bc_1; }
    BoundaryCondition second_bc() const { return _bc_2; }

    inline FiniteElementIterator iter() const {
        return {_vertices, _fe_basis};
    }
};
