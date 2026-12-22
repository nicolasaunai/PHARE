#ifndef PHARE_CORE_DATA_ELECTRONS_HALL_LIMITER_HPP
#define PHARE_CORE_DATA_ELECTRONS_HALL_LIMITER_HPP

#include "core/def.hpp"
#include "core/data/electrons/density_floor.hpp"
#include "core/data/vecfield/vecfield_component.hpp"
#include "core/models/quantities/hybrid_quantities.hpp"
#include "core/utilities/logic.hpp"

#include "initializer/data_provider.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>


namespace PHARE::core
{
/* The Hall term of Ohm's law with a limited density, for a time step that the whistler waves of a
 * strong field or of a tenuous plasma would make unstable:
 *
 *     E_Hall = J x B / nHall        nHall = max(n, n_f, C |B|)       B the total magnetic field
 *
 * In a uniform plasma the fastest whistler of a mesh has the frequency w = 4 |B| / (n dx^2), in 1D,
 * 2D and 3D, dx the smallest side of a cell. The time scheme is stable for w dt <= 2. With
 * C = 4 dt / dx^2 (hybrid_time_step.py), nHall gives w dt <= 1 on all the refinement levels (dt
 * follows dx^2).
 *
 * J x B is made on the nodes, with the B that is in nHall, then averaged to the edges of E. Hence,
 * whatever the shapes of n and B, w dt <= 2 and the sum of J.E over the mesh is 0: the term gives
 * no energy to the field. The product on the edges, -Ve x B with J in Ve, has neither property: Ve
 * is large at the node where B reverses, and multiplies the B next to it.
 *
 * The price: where C |B| > n, the force J x B on the ions is reduced by n / nHall.
 * Without the limiter (C = 0) this object has no field and does nothing.
 */
template<typename VecField, typename GridLayout>
class LimitedHallTerm
{
    using Field  = VecField::field_type;
    using Scalar = GridLayout::Scalar;

public:
    LimitedHallTerm(double const C, ElectronDensityFloor const& densityFloor)
        : C_{C}
        , densityFloor_{densityFloor}
    {
        if (not(C >= 0. and std::isfinite(C)))
            throw std::runtime_error("Hall limiter coefficient must be finite and >= 0, got "
                                     + std::to_string(C));
        if (C > 0.)
            hallEOnNodes_.emplace_back("LimitedHallTerm_onNodes", HybridQuantity::Vector::V);
    }

    static LimitedHallTerm FROM(initializer::PHAREDict const& dict,
                                ElectronDensityFloor const& densityFloor)
    {
        return {cppdict::get_value(dict, "hall_limiter_coefficient", 0.), densityFloor};
    }

    NO_DISCARD bool isOn() const { return !hallEOnNodes_.empty(); }

    // n: the electron density, B: the total magnetic field
    void compute(GridLayout const& layout, Field const& n, VecField const& J, VecField const& B)
    {
        if (!isOn())
            return;

        auto const& [Jx, Jy, Jz]             = J();
        auto const& [Bx, By, Bz]             = B();
        auto const& [hallEx, hallEy, hallEz] = nodalHallE_()();

        layout.evalOnBox(n, [&](auto const&... ijk) {
            MeshIndex<GridLayout::dimension> const node{ijk...};

            auto const jx = GridLayout::template project<Scalar::Jx, Scalar::Vx>(Jx, node);
            auto const jy = GridLayout::template project<Scalar::Jy, Scalar::Vy>(Jy, node);
            auto const jz = GridLayout::template project<Scalar::Jz, Scalar::Vz>(Jz, node);
            auto const bx = GridLayout::template project<Scalar::Bx, Scalar::Vx>(Bx, node);
            auto const by = GridLayout::template project<Scalar::By, Scalar::Vy>(By, node);
            auto const bz = GridLayout::template project<Scalar::Bz, Scalar::Vz>(Bz, node);

            auto const nHall = hallDensity_(n(ijk...), std::hypot(bx, by, bz));

            hallEx(ijk...) = (jy * bz - jz * by) / nHall;
            hallEy(ijk...) = (jz * bx - jx * bz) / nHall;
            hallEz(ijk...) = (jx * by - jy * bx) / nHall;
        });
    }

    // no Hall term on the moment nodes where isRemoved(node indexes...). Done on the nodes, the sum
    // of J.E stays 0
    void removeWhere(GridLayout const& layout, auto const& isRemoved)
    {
        if (!isOn())
            return;

        auto const& [hallEx, hallEy, hallEz] = nodalHallE_()();
        layout.evalOnBox(hallEx, [&](auto const&... node) {
            if (isRemoved(node...))
                hallEx(node...) = hallEy(node...) = hallEz(node...) = 0.;
        });
    }

    // the limited Hall term as computed last on this patch
    void addTo(VecField& E, GridLayout const& layout) const
    {
        if (!isOn())
            return;

        addTo_<Scalar::Vx, Scalar::Ex>(E(Component::X), nodalHallE_()(Component::X), layout);
        addTo_<Scalar::Vy, Scalar::Ey>(E(Component::Y), nodalHallE_()(Component::Y), layout);
        addTo_<Scalar::Vz, Scalar::Ez>(E(Component::Z), nodalHallE_()(Component::Z), layout);
    }

    //-------------------------------------------------------------------------
    //                  start the ResourcesUser interface
    //-------------------------------------------------------------------------

    NO_DISCARD bool isUsable() const
    {
        return core::all(hallEOnNodes_, [](auto const& field) { return field.isUsable(); });
    }

    NO_DISCARD bool isSettable() const
    {
        return core::all(hallEOnNodes_, [](auto const& field) { return field.isSettable(); });
    }

    NO_DISCARD std::vector<VecField>& getRunTimeResourcesViewList() { return hallEOnNodes_; }
    NO_DISCARD std::vector<VecField> const& getRunTimeResourcesViewList() const
    {
        return hallEOnNodes_;
    }

    //-------------------------------------------------------------------------
    //                  ends the ResourcesUser interface
    //-------------------------------------------------------------------------

private:
    double hallDensity_(double const n, double const normOfB) const
    {
        return std::max(densityFloor_.floored(n), C_ * normOfB);
    }

    // the only element of the vector, when the limiter is on
    VecField& nodalHallE_() { return hallEOnNodes_[0]; }
    VecField const& nodalHallE_() const { return hallEOnNodes_[0]; }

    template<auto fromNode, auto toEdge>
    static void addTo_(Field& edgeE, Field const& nodalE, GridLayout const& layout)
    {
        layout.evalOnBox(edgeE, [&](auto const&... ijk) {
            edgeE(ijk...) += GridLayout::template project<fromNode, toEdge>(nodalE, {ijk...});
        });
    }

    double C_;
    ElectronDensityFloor densityFloor_;
    std::vector<VecField> hallEOnNodes_; // empty without the limiter
};

} // namespace PHARE::core

#endif
