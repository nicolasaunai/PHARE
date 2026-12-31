#ifndef PHARE_CORE_NUMERICS_OHM_IDEAL_TERM_HPP
#define PHARE_CORE_NUMERICS_OHM_IDEAL_TERM_HPP


#include "core/data/electrons/hall_density.hpp"
#include "core/data/field/field.hpp"
#include "core/data/grid/gridlayoutdefs.hpp"
#include "core/data/vecfield/vecfield_component.hpp"
#include "core/numerics/ohm/planet_ohm.hpp"
#include "core/utilities/fixed_fma.hpp"
#include "core/utilities/index/index.hpp"
#include "core/utilities/point/point.hpp"
#include "core/utilities/scratch.hpp"

#include <cmath>
#include <cstddef>
#include <type_traits>
#include <vector>


namespace PHARE::core
{
/* The ideal term -Ve x B of Ohm's law, on one patch. Each product is made on the node of a B
 * component, between two averages P (2-point along each direction where the centerings differ, else
 * a copy):
 *
 *     E_x = -P_{Bz->Ex}(Bz Ve_y) + P_{By->Ex}(By Ve_z)
 *     Ve  = P_{E->B}(Ji) / n - P_{E->B}(J) / nHall        n, nHall on the node of B too
 *
 * P_{a->b} and P_{b->a} are transposes of each other, so (#1577, hybrid_ohm.rst):
 * - where nHall = n, no work on the electrons: sum_i (Ji - J)_i E_i = 0 on a periodic grid.
 *   Ve and B averaged to the E node before the product would heat the plasma from noise.
 *   Where nHall > n that sum is not 0: the energy of an added inertia (HallDensity).
 * - the Hall part does no work on the field, whatever nHall: sum_i J_i E_i = 0.
 * Ji must be the moment-node flux averaged to the E nodes: particles gather E with the
 * transpose of that average (Interpolator), so the work of E on the ions is sum Ji.E.
 * Reads Ji, J and n one node beyond the box E is computed on.
 *
 * Several E points average the same product. The constructor makes those of the patch once, in a
 * scratch buffer: made again at each E point, the whole of Ohm's law takes 5 to 7 times longer.
 */
template<typename GridLayout>
class IdealTerm
{
    constexpr static auto dimension = GridLayout::dimension;
    using Quantity  = std::remove_cvref_t<decltype(GridLayout::options)>::FieldOptions::Quantity;
    using Scalar    = GridLayout::Scalar;
    using Index     = MeshIndex<dimension>;
    using NodeField = Field<dimension, Scalar>;

public:
    //! E: read for the position of its points only. planet: it stops the electrons around it
    template<typename VecField>
    IdealTerm(GridLayout const& layout, HallDensity const& hallDensity,
              PlanetOhm<GridLayout> const& planet, auto const& n, VecField const& Ji,
              VecField const& B, VecField const& J, VecField const& E)
        : scratch_{2 * (B[0].size() + B[1].size() + B[2].size())}
    {
        pointProductsAtScratch_(B);
        computeProducts_<Component::X>(layout, hallDensity, planet, n, Ji, B, J, E);
        computeProducts_<Component::Y>(layout, hallDensity, planet, n, Ji, B, J, E);
        computeProducts_<Component::Z>(layout, hallDensity, planet, n, Ji, B, J, E);
    }


    //! on a node of an E component
    template<auto component>
    double on(Index const& eNode) const
    {
        using enum Component;
        if constexpr (component == X)
            return -throughB_<Z, Y, X>(eNode) + throughB_<Y, Z, X>(eNode);
        if constexpr (component == Y)
            return throughB_<Z, X, Y>(eNode) - throughB_<X, Z, Y>(eNode);
        if constexpr (component == Z)
            return -throughB_<Y, X, Z>(eNode) + throughB_<X, Y, Z>(eNode);
    }


private:
    // P_{B->E}(B Ve): the product of the B component along bAxis and of the electron velocity along
    // velocityAxis, averaged to the node of the E component along eAxis
    template<auto bAxis, auto velocityAxis, auto eAxis>
    double throughB_(Index const& eNode) const
    {
        return GridLayout::template project<bQuantity_<bAxis>(), eQuantity_<eAxis>()>(
            product_<bAxis, velocityAxis>(), eNode);
    }


    // B Ve on the nodes of the B component along bAxis, for the two other components of Ve
    // (hallDensity is a copy so that the loop, which writes doubles, is vectorized)
    template<auto bAxis>
    void computeProducts_(GridLayout const& layout, HallDensity const hallDensity,
                          PlanetOhm<GridLayout> const& planet, auto const& n, auto const& Ji,
                          auto const& B, auto const& J, auto const& E)
    {
        constexpr auto bQty              = bQuantity_<bAxis>();
        constexpr auto velocityAxis      = nextAxis_(bAxis);
        constexpr auto otherVelocityAxis = nextAxis_(velocityAxis);

        auto const& Bcomp        = B(bAxis);
        auto const& product      = product_<bAxis, velocityAxis>();
        auto const& otherProduct = product_<bAxis, otherVelocityAxis>();

        layout.evalOnBiggerBox(Bcomp, nodesBeyondE_<bQty>(), [&](auto const&... ijk) {
            Index const bNode{ijk...};
            auto const nOnB  = GridLayout::template project<Scalar::rho, bQty>(n, bNode);
            auto const nHall = hallDensity(nOnB, [&] { return normOfBOn_<bQty>(B, bNode); });

            // n Ve = Ji - (n / nHall) J, over the common n: Ji - J to the last bit where nHall = n.
            // Without ions Ji = 0 too (the flux of the same moment nodes): nHall Ve = -J, over
            // nHall
            auto const commonDensity = nOnB == 0. ? nHall : nOnB;
            auto const hallFraction  = commonDensity / nHall;
            auto const BoverN        = Bcomp(bNode) / commonDensity;

            product(bNode)
                = BoverN * electronFluxOn_<bQty, velocityAxis>(Ji, J, hallFraction, bNode);
            otherProduct(bNode)
                = BoverN * electronFluxOn_<bQty, otherVelocityAxis>(Ji, J, hallFraction, bNode);
        });

        planet.template forEachNodeWhereElectronsStop<bAxis>(E, Bcomp, [&](auto const& bNode) {
            product(bNode)      = 0.;
            otherProduct(bNode) = 0.;
        });
    }


    // P_{E->B}(Ji - hallFraction J).
    // fixed_fma (#1611) for this product only: the others that feed a sum are scaled by an average
    // weight (1/2, 1/4, 1/8), exact as a power of two, so however the compiler fuses them into FMAs
    // the result is the same
    template<auto bQty, auto velocityAxis>
    static double electronFluxOn_(auto const& Ji, auto const& J, double const hallFraction,
                                  Index const& bNode)
    {
        auto const& ionCurrentComp   = Ji(velocityAxis);
        auto const& totalCurrentComp = J(velocityAxis);
        auto const electronFlux      = [&](auto const& eNode) {
            return fixed_fma(1.) * fixed_fma(ionCurrentComp(eNode))
                   + fixed_fma(-hallFraction) * fixed_fma(totalCurrentComp(eNode));
        };
        return GridLayout::template project<eQuantity_<velocityAxis>(), bQty>(electronFlux, bNode);
    }


    //! |B| on a node of the B component bQty
    template<auto bQty>
    static double normOfBOn_(auto const& B, Index const& bNode)
    {
        auto const Bx = GridLayout::template project<Scalar::Bx, bQty>(B(Component::X), bNode);
        auto const By = GridLayout::template project<Scalar::By, bQty>(B(Component::Y), bNode);
        auto const Bz = GridLayout::template project<Scalar::Bz, bQty>(B(Component::Z), bNode);
        // the same bits on every patch that holds the node (fixed_fma.hpp)
        double const Bxy2 = fixed_fma(Bx) * fixed_fma(Bx) + fixed_fma(By) * fixed_fma(By);
        double const B2   = fixed_fma(1.) * fixed_fma(Bxy2) + fixed_fma(Bz) * fixed_fma(Bz);
        return std::sqrt(B2);
    }


    // the nodes of a B component that the domain nodes of E average: one beyond the domain where
    // the component is dual, for E is then primal
    template<auto bQty>
    static auto nodesBeyondE_()
    {
        Point<std::uint32_t, dimension> nbrNodes;
        for (std::size_t iDir = 0; iDir < dimension; ++iDir)
            nbrNodes[iDir] = GridLayout::centering(bQty)[iDir] == QtyCentering::dual ? 1 : 0;
        return nbrNodes;
    }


    void pointProductsAtScratch_(auto const& B)
    {
        auto* values = scratch_.data();
        for (auto const& Bcomp : B)
            for (auto const* name : {"BtimesVe", "BtimesOtherVe"})
            {
                products_.emplace_back(name, Bcomp.physicalQuantity(), values, Bcomp.shape());
                values += Bcomp.size();
            }
    }

    template<auto bAxis, auto velocityAxis>
    NodeField const& product_() const
    {
        static_assert(bAxis != velocityAxis);
        constexpr std::size_t iOfPair = velocityAxis == nextAxis_(bAxis) ? 0 : 1;
        return products_[2 * static_cast<std::size_t>(bAxis) + iOfPair];
    }

    static constexpr Component nextAxis_(Component const axis)
    {
        return static_cast<Component>((static_cast<std::size_t>(axis) + 1) % 3);
    }

    template<auto axis>
    static constexpr auto bQuantity_()
    {
        return Quantity::B()[static_cast<std::size_t>(axis)];
    }

    template<auto axis>
    static constexpr auto eQuantity_()
    {
        return Quantity::E()[static_cast<std::size_t>(axis)];
    }

    Scratch<double> scratch_;
    std::vector<NodeField> products_; // two for each component of B, views on scratch_
};


} // namespace PHARE::core


#endif // PHARE_CORE_NUMERICS_OHM_IDEAL_TERM_HPP
