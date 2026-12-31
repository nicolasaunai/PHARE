#ifndef PHARE_CORE_NUMERICS_OHM_NORM_OF_B_HPP
#define PHARE_CORE_NUMERICS_OHM_NORM_OF_B_HPP


#include "core/data/grid/gridlayoutdefs.hpp"
#include "core/data/vecfield/vecfield_component.hpp"
#include "core/utilities/fixed_fma.hpp"
#include "core/utilities/index/index.hpp"

#include <cmath>


namespace PHARE::core
{
//! |B| on a node of the quantity qty, the same bits on every patch that holds the node
template<typename GridLayout, auto qty>
double normOfBOn(auto const& B, MeshIndex<GridLayout::dimension> const node)
{
    using Scalar = GridLayout::Scalar;

    auto const Bx = GridLayout::template project<Scalar::Bx, qty>(B(Component::X), node);
    auto const By = GridLayout::template project<Scalar::By, qty>(B(Component::Y), node);
    auto const Bz = GridLayout::template project<Scalar::Bz, qty>(B(Component::Z), node);
    return std::sqrt(addProduct(addProduct(Bx * Bx, By, By), Bz, Bz));
}

} // namespace PHARE::core


#endif // PHARE_CORE_NUMERICS_OHM_NORM_OF_B_HPP
