#ifndef PHARE_CORE_NUMERICS_PRESSURE_TERM_HPP
#define PHARE_CORE_NUMERICS_PRESSURE_TERM_HPP

#include "core/data/field/field.hpp"
#include "core/data/electrons/density_floor.hpp"
#include "core/utilities/scratch.hpp"
#include "core/data/vecfield/vecfield_component.hpp"
#include "core/numerics/differential_operators.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>


namespace PHARE::core
{
// The electron pressure term of Ohm's law, -grad(Pe)/n, on the E edges.
//
// The electron pressure closure computes it, not Ohm, because the discrete property it must keep
// depends on the pressure law. When Pe is a function of n only, -grad(Pe)/n is the gradient of a
// node quantity (the enthalpy). Written as a discrete gradient, its discrete curl vanishes exactly;
// any other form lets density noise create magnetic field (#1527). Ohm only adds the result to E,
// so it is computed on the box Ohm evaluates E on: the domain box of each E component.


// Isothermal closure, Pe = Te n with a uniform Te: the pressure term is -Te grad(ln n), the
// discrete gradient of the node quantity Te ln(n).
// n is primal, so grad(ln n) lands on the E edges.
//
// Below the density floor n_f, ln(n) is replaced by its tangent at n_f: the term is then
// -grad(Pe)/n_f, continuous at n_f and finite where n = 0. It is still the gradient of a node
// quantity, so it creates no magnetic field at the edge of an empty region either.
template<typename GridLayout>
class IsothermalPressureTerm
{
public:
    explicit IsothermalPressureTerm(double const Te, ElectronDensityFloor const& densityFloor
                                                     = ElectronDensityFloor{})
        : Te_{Te}
        , densityFloor_{densityFloor}
    {
    }

    // ln(n) for n >= n_f, ln(n_f) + n/n_f - 1 below
    double flooredLog(double const n) const
    {
        return std::log(densityFloor_.floored(n)) + std::min(n / densityFloor_.value() - 1., 0.);
    }

    template<typename Density, typename VecField>
    void operator()(GridLayout const& layout, Density const& n, VecField& pressureTerm) const
    {
        using NodeField = Field<GridLayout::dimension, typename Density::physical_quantity_type>;

        // The floored ln(n) lives in a scratch buffer, held until the term is written. The gradient
        // on E's domain box reads n on domain nodes only, so ln(n) is computed there only: its
        // ghost nodes keep whatever the buffer held before, and are never read.
        Scratch<typename NodeField::value_type> scratch{n.size()};
        auto flooredLnN = NodeField{"flooredLnN", n.physicalQuantity(), scratch.data(), n.shape()};
        layout.evalOnBox(n,
                         [&](auto const&... ijk) { flooredLnN(ijk...) = flooredLog(n(ijk...)); });

        auto const gradFlooredLnN = grad(layout, flooredLnN);
        auto const fill    = [&](auto& component, auto const& partial) {
            if (layout.centering(component) != partial.centering())
                throw std::runtime_error(
                    "isothermal pressure term: grad(ln n) is not centred like the pressure "
                       "term (n must be primal, the term E-centred)");
            layout.evalOnBox(component, [&](auto const&... ijk) {
                component(ijk...) = -Te_ * partial({ijk...});
            });
        };
        fill(pressureTerm(Component::X), gradFlooredLnN.x);
        fill(pressureTerm(Component::Y), gradFlooredLnN.y);
        fill(pressureTerm(Component::Z), gradFlooredLnN.z);
    }

private:
    double Te_;
    ElectronDensityFloor densityFloor_;
};

} // namespace PHARE::core

#endif
