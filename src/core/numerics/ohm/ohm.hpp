#ifndef PHARE_OHM_HPP
#define PHARE_OHM_HPP


#include "core/utilities/fixed_fma.hpp"
#include "core/utilities/index/index.hpp"
#include "core/utilities/meta/enum_meta.hpp"
#include "core/data/grid/gridlayoutdefs.hpp"
#include "core/data/electrons/hall_density.hpp"
#include "core/data/vecfield/vecfield_component.hpp"
#include "core/numerics/differential_operators.hpp"
#include "core/numerics/ohm/planet_ohm.hpp"

#include "initializer/data_provider.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>


namespace PHARE::core
{

// `count` closes the value range, so Constexprifier can fan out every case (see CountedEnum)
enum class HyperMode { constant, spatial, count };

/**
 * @brief A damping layer next to a physical face: the resistivity and the hyper-resistivity
 * grow from 0 at the inner edge of the layer to their maximum at the face.
 *
 *     extra(x) = max * (1 - d/L)^2     d = distance from x to the face, L = thickness, d < L
 *
 *        η, ν │                ╱ max
 *             │             ╱
 *             │  ______╱
 *             └──────────┼────┼──► x
 *                  inner edge  face
 *
 * Lengths are physical (the same layer on every level), measured from the AMR index 0 of the
 * domain like GridLayout::fieldNodeCoordinates. The ramp starts flat, so the inner edge of the
 * layer reflects little. A point at or beyond the face gets the maximum.
 *
 * Which faces: pyphare accepts a layer on hybrid "open" faces only (and later "daughton-open").
 * It acts in the hybrid Ohm's law only: MHD levels of a mixed run ignore it.
 */
struct DampingLayer
{
    std::size_t direction; //!< 0, 1, 2 for x, y, z
    bool lower;            //!< the lower face of the direction, else the upper one
    double face;           //!< position of the face along the direction
    double thickness;      //!< L, > 0
    double eta_max;        //!< resistivity added at the face
    double nu_max;         //!< hyper-resistivity added at the face

    //! (1 - d/L)^2 in the layer, 0 beyond its inner edge, 1 at and beyond the face
    double ramp(double const x) const
    {
        double const d = lower ? x - face : face - x;
        if (d >= thickness)
            return 0.;
        double const r = d <= 0. ? 1. : 1. - d / thickness;
        return r * r;
    }

    //! true if [lower, upper] along the layer's direction overlaps the layer: [face, face + L)
    //! for a lower face, (face - L, face] for an upper one
    bool reaches(double const lower, double const upper) const
    {
        return this->lower ? lower < face + thickness and upper >= face
                           : upper > face - thickness and lower <= face;
    }

    DampingLayer static FROM(initializer::PHAREDict const& dict)
    {
        auto const direction = dict["direction"].template to<int>();
        auto const thickness = dict["thickness"].template to<double>();
        if (direction < 0 or direction > 2)
            throw std::runtime_error("DampingLayer: direction must be 0, 1 or 2, got "
                                     + std::to_string(direction));
        if (!(thickness > 0.))
            throw std::runtime_error("DampingLayer: thickness must be > 0, got "
                                     + std::to_string(thickness));
        return {static_cast<std::size_t>(direction),   dict["lower"].template to<bool>(),
                dict["face"].template to<double>(),    thickness,
                dict["eta_max"].template to<double>(), dict["nu_max"].template to<double>()};
    }
};


struct OhmInfo
{
    double const eta;
    double const nu;
    HyperMode const hyper_mode;
    //! layers of the faces that ask for one (empty: η and ν are the same everywhere)
    std::vector<DampingLayer> const layers;
    bool const isResistive;      // set from eta and the layers by the constructor
    bool const isHyperResistive; // set from nu and the layers, likewise

    OhmInfo(double const resistivity, double const hyperResistivity, HyperMode const hyperMode,
            std::vector<DampingLayer> dampingLayers = {})
        : eta{resistivity}
        , nu{hyperResistivity}
        , hyper_mode{hyperMode}
        , layers{std::move(dampingLayers)}
        , isResistive{resistivity > 0.0
                      or std::ranges::any_of(layers, [](auto const& l) { return l.eta_max > 0.0; })}
        , isHyperResistive{hyperResistivity > 0.0 or std::ranges::any_of(layers, [](auto const& l) {
                               return l.nu_max > 0.0;
                           })}
    {
    }

    bool hasLayers() const { return !layers.empty(); }

    //! η and ν at a point (its coordinates), layers included
    template<typename Point_t>
    std::pair<double, double> etaNuAt(Point_t const& x) const
    {
        double etaX = eta, nuX = nu;
        for (auto const& layer : layers)
        {
            auto const r = layer.ramp(x[layer.direction]);
            etaX += layer.eta_max * r;
            nuX += layer.nu_max * r;
        }
        return {etaX, nuX};
    }

    OhmInfo static FROM(initializer::PHAREDict const& dict)
    {
        std::vector<DampingLayer> layers;
        if (dict.contains("damping_layers"))
        {
            auto const& all = dict["damping_layers"];
            auto const nbr  = all["count"].template to<std::size_t>();
            for (std::size_t i = 0; i < nbr; ++i)
                layers.push_back(DampingLayer::FROM(all[std::to_string(i)]));
        }
        return {dict["resistivity"].template to<double>(),
                dict["hyper_resistivity"].template to<double>(),
                cppdict::get_value(dict, "hyper_mode", HyperMode::constant), std::move(layers)};
    }
};


// the MHD non-ideal terms: the resistive ones of OhmInfo, plus Hall, which hybrid always has
struct NonIdealInfo : public OhmInfo
{
    bool const isHall;
    bool const isNonIdeal; // at least one term is on, so the non-ideal field must be computed

    NonIdealInfo(OhmInfo const& resistiveTerms, bool const hall)
        : OhmInfo{resistiveTerms}
        , isHall{hall}
        , isNonIdeal{hall or isResistive or isHyperResistive}
    {
        // hyper-resistivity is only meaningful alongside the Hall term
        if (isHyperResistive and not isHall)
            throw std::runtime_error(
                "Error - hyper-resistivity (nu > 0) requires the Hall term to be enabled");
    }

    NonIdealInfo static FROM(initializer::PHAREDict const& dict)
    {
        return {OhmInfo::FROM(dict), cppdict::get_value(dict, "hall", false)};
    }
};


template<typename GridLayout>
class Ohm : OhmInfo // private: Ohm uses its settings, it is not one
{
    constexpr static auto dimension = GridLayout::dimension;
    using Scalar                    = GridLayout::Scalar;
    // the layout's quantities (HybridQuantity: only the hybrid model runs Ohm; MHD includes this
    // header for OhmInfo and NonIdealInfo only)
    using Quantity = std::remove_cvref_t<decltype(GridLayout::options)>::FieldOptions::Quantity;

    //! margin around the patch, in cells, when choosing the layers that reach it (E is computed
    //! on the domain nodes, the face node included: 2 cells is enough)
    static constexpr int layerMargin = 2;

    /** @brief @p info with only the layers that reach the patch of @p layout. A patch far from
     *  every layer takes the constant-η, constant-ν path (no position computed at each E point).
     *  Throws if a layer's direction is not one of the simulation's. */
    static OhmInfo forPatch_(OhmInfo const& info, GridLayout const& layout)
    {
        std::vector<DampingLayer> layers;
        auto const box = layout.AMRBox();
        auto const dl  = layout.meshSize();
        for (auto const& layer : info.layers)
        {
            if (layer.direction >= dimension)
                throw std::runtime_error("Ohm: a damping layer along direction "
                                         + std::to_string(layer.direction) + " in a "
                                         + std::to_string(dimension) + "D simulation");
            auto const d     = layer.direction;
            auto const lower = (box.lower[d] - layerMargin) * dl[d];
            auto const upper = (box.upper[d] + 1 + layerMargin) * dl[d];
            if (layer.reaches(lower, upper))
                layers.push_back(layer);
        }
        return {info.eta, info.nu, info.hyper_mode, std::move(layers)};
    }

public:
    // what this patch keeps of the settings (forPatch_), read by the tests
    using OhmInfo::hasLayers;
    using OhmInfo::isResistive;

    explicit Ohm(OhmInfo const& info, GridLayout const& layout)
        : Ohm{info, layout, HallDensity{}, PlanetOhm<GridLayout>{std::nullopt, layout}}
    {
    }

    // hallDensity: the density of the Hall term. planet: it stops the electrons around it (its own
    // E is not made here, PlanetOhm sets it after)
    Ohm(OhmInfo const& info, GridLayout const& layout, HallDensity const& hallDensity,
        PlanetOhm<GridLayout> const& planet)
        : OhmInfo{forPatch_(info, layout)}
        , layout_{layout}
        , hallDensity_{hallDensity}
        , planet_{planet}
    {
    }

    // The electron momentum equation without electron inertia, solved for E:
    // E = -Ve x B + pressureTerm + resistive terms, Ve = Ji / n - J / nHall.
    // n: ion charge density. Ji: ion current on the E nodes, the moment-node flux averaged there
    // (Ions::computeChargeFluxOnENodes). J: total current, on the E nodes too.
    // pressureTerm: -grad(Pe)/n on the E edges, from the electron pressure closure
    // (see pressure_term.hpp).
    template<typename VecField, typename Field>
    void operator()(Field const& n, VecField const& Ji, VecField const& pressureTerm,
                    VecField const& B, VecField const& J, VecField& Enew)
    {
        run_(n, Ji, pressureTerm, B, J, static_cast<VecField const*>(nullptr), Enew);
    }

    // same, with the differential drift term D = eta G of the ion populations (IonDrift in
    // ion_friction.hpp): G on the moment nodes, nullptr when the charges are all equal (D = 0)
    template<typename VecField, typename Field>
    void operator()(Field const& n, VecField const& Ji, VecField const& pressureTerm,
                    VecField const& B, VecField const& J, VecField const* G, VecField& Enew)
    {
        run_(n, Ji, pressureTerm, B, J, G, Enew);
    }

private:
    GridLayout layout_;
    HallDensity hallDensity_;
    PlanetOhm<GridLayout> planet_;

    template<typename VecField, typename Field>
    void run_(Field const& n, VecField const& Ji, VecField const& pressureTerm, VecField const& B,
              VecField const& J, VecField const* G, VecField& Enew)
    {
        for (auto const c : {Component::X, Component::Y, Component::Z})
        {
            if (layout_.centering(pressureTerm(c)) != layout_.centering(Enew(c)))
                throw std::runtime_error("Error - Ohm - the pressure term must be E-centred");
            if (layout_.centering(Ji(c)) != layout_.centering(Enew(c)))
                throw std::runtime_error("Error - Ohm - the ion current must be E-centred");
        }

        // lift the resistive / hyper-resistive runtime flags into compile-time tags: the per-cell
        // E_Eq_ branches only via if constexpr, skipping the projection / laplacian when eta or
        // nu is zero without ever testing the flags inside the evalOnBox loop.
        // withLayers: η and ν depend on the position, read at each E point. Without a layer the
        // loop never looks at the position.
        // D = eta G is a friction: there is none without resistivity
        Constexprifier{isResistive, isHyperResistive, hasLayers(), isResistive and G != nullptr}(
            [&]<bool withResistivity, bool withHyperResistivity, bool withLayers,
                bool withDrift>() {
                solve_<withResistivity, withHyperResistivity, withLayers, withDrift>(
                    n, Ji, pressureTerm, B, J, G, Enew);
            });
    }

    template<bool withResistivity, bool withHyperResistivity, bool withLayers, bool withDrift,
             typename VecField, typename Field>
    void solve_(Field const& n, VecField const& Ji, VecField const& pressureTerm, VecField const& B,
                VecField const& J, VecField const* G, VecField& Enew) const
    {
        using Pack = OhmPack<VecField, Field>;

        auto const& [Exnew, Eynew, Eznew] = Enew();

        layout_.evalOnBox(Exnew, [&](auto&... args) {
            this->template E_Eq_<Component::X, withResistivity, withHyperResistivity, withLayers,
                                 withDrift>(Pack{Enew, n, Ji, B, J, G}, pressureTerm(Component::X),
                                            args...);
        });
        layout_.evalOnBox(Eynew, [&](auto&... args) {
            this->template E_Eq_<Component::Y, withResistivity, withHyperResistivity, withLayers,
                                 withDrift>(Pack{Enew, n, Ji, B, J, G}, pressureTerm(Component::Y),
                                            args...);
        });
        layout_.evalOnBox(Eznew, [&](auto&... args) {
            this->template E_Eq_<Component::Z, withResistivity, withHyperResistivity, withLayers,
                                 withDrift>(Pack{Enew, n, Ji, B, J, G}, pressureTerm(Component::Z),
                                            args...);
        });
    }

    template<typename VecField, typename Field>
    struct OhmPack
    {
        VecField& Exyz;
        Field const& n;
        VecField const &Ji, &B, &J;
        VecField const* G; // differential drift, read only when withDrift
    };


    template<auto Tag, bool withResistivity, bool withHyperResistivity, bool withLayers,
             bool withDrift, typename OhmPack, typename PressureTerm, typename... IDXs>
    void E_Eq_(OhmPack&& pack, PressureTerm const& pressureTerm, IDXs const&... ijk) const
    {
        auto const& [E, n, Ji, B, J, G] = pack;
        auto& Exyz                      = E(Tag);

        static_assert(Components::check<Tag>());

        auto E_ = ideal_<Tag>(pack, {ijk...}) + pressureTerm(ijk...);

        auto const [etaHere, nuHere] = [&]() -> std::pair<double, double> {
            if constexpr (withLayers)
                return etaNuAt(layout_.fieldNodeCoordinates(
                    Exyz, layout_.localToAMR(Point{ijk...}.as_signed())));
            else
                return {eta, nu};
        }();

        if constexpr (withResistivity)
            E_ += resistive_<Tag>(J, etaHere, {ijk...});
        if constexpr (withDrift)
            E_ += drift_<Tag>(*G, etaHere, {ijk...});
        if constexpr (withHyperResistivity)
            E_ += hyperresistive_<Tag>(J, B, n, nuHere, {ijk...});

        Exyz(ijk...) = E_;
    }



    // The ideal term -Ve x B, with n Ve = Ji - J the electron flux. Each product is made on the
    // node of a B component, between two averages P (2-point along each direction where the
    // centerings differ, a copy along the others):
    //
    //     E_x = -P_{Bz->Ex}(Bz Ve_y) + P_{By->Ex}(By Ve_z)
    //     Ve  = P_{E->B}(Ji) / n - P_{E->B}(J) / nHall        n, nHall on the node of B too
    //
    // P_{a->b} and P_{b->a} are transposes of each other, so the operator (flux -> E) is
    // antisymmetric whatever n, nHall and B are. Two consequences (#1577):
    // - where nHall = n, the term does no work on the electrons: sum_i (Ji - J)_i E_i = 0 over the
    //   periodic grid. The former form, Ve and B averaged to the E node and multiplied there, does
    //   some, and heats the plasma from particle noise.
    // - the Hall part does no work on the field, sum_i J_i E_i = 0, whatever nHall is. As
    //   |B| / nHall is bounded on every node (HallDensity), so is the frequency of the whistlers.
    // Ji is the moment-node flux averaged to the E nodes, and the particles gather E with the
    // transpose of that average (Interpolator): the work of E on the ions is then exactly
    // sum Ji.E, and Ji has the shape of the n that divides it. With E gathered from the E nodes
    // directly, Ji would have to be deposited with those narrower weights, and the density behind a
    // strong shock empties. In a cold plasma without resistivity the ions + B energy is then
    // conserved up to time integration error; the pressure and resistive terms still do their own,
    // physical, work on the electrons.
    // Reads Ji, J and n one node beyond the box E is computed on.
    template<auto component>
    auto ideal_(auto const& pack, MeshIndex<dimension> index) const
    {
        using enum Component;
        if constexpr (component == X)
            return -throughB_<Z, Y, X>(pack, index) + throughB_<Y, Z, X>(pack, index);
        if constexpr (component == Y)
            return throughB_<Z, X, Y>(pack, index) - throughB_<X, Z, Y>(pack, index);
        if constexpr (component == Z)
            return -throughB_<Y, X, Z>(pack, index) + throughB_<X, Y, Z>(pack, index);
    }


    // P_{B->E}(B Ve): the product of the B component along bAxis and of the electron velocity along
    // velocityAxis, made on the nodes of that B component, averaged to the node of the E component
    // along eAxis
    template<auto bAxis, auto velocityAxis, auto eAxis>
    auto throughB_(auto const& pack, MeshIndex<dimension> index) const
    {
        auto const BtimesVe = [&](auto const& bNode) {
            return BtimesElectronVelocity_<bAxis, velocityAxis>(pack, bNode);
        };
        return GridLayout::template project<bQuantity_<bAxis>(), eQuantity_<eAxis>()>(BtimesVe,
                                                                                      index);
    }


    // on a node of the B component along bAxis
    template<auto bAxis, auto velocityAxis>
    double BtimesElectronVelocity_(auto const& pack, MeshIndex<dimension> const& bNode) const
    {
        auto const& [E, n, Ji, B, J, G] = pack;
        constexpr auto bQty             = bQuantity_<bAxis>();
        constexpr auto currentQty       = eQuantity_<velocityAxis>(); // Ji and J are on the E nodes

        if (planet_.template stopsElectronsAt<bAxis>(E, bNode))
            return 0.;

        auto const& Bcomp            = B(bAxis);
        auto const& ionCurrentComp   = Ji(velocityAxis);
        auto const& totalCurrentComp = J(velocityAxis);

        auto const nOnB  = GridLayout::template project<Scalar::rho, bQty>(n, bNode);
        auto const nHall = hallDensityAt_<bQty>(nOnB, B, bNode);

        // no ion around this node: no ion current either (Ji is made of the flux of the same
        // moment nodes), only the electrons that carry J
        if (nOnB == 0.)
            return -Bcomp(bNode) / nHall
                   * GridLayout::template project<currentQty, bQty>(totalCurrentComp, bNode);

        // n Ve = Ji - (n / nHall) J, over the common n: Ji - J to the last bit where nHall = n.
        // fixed_fma (#1611) for this product only: the others that feed a sum are scaled by an
        // average weight (1/2, 1/4, 1/8), exact as a power of two, so however the compiler fuses
        // them into FMAs the result is the same
        auto const hallFraction = nOnB / nHall;
        auto const electronFlux = [&](auto const& eNode) {
            return fixed_fma(1.) * fixed_fma(ionCurrentComp(eNode))
                   + fixed_fma(-hallFraction) * fixed_fma(totalCurrentComp(eNode));
        };
        return Bcomp(bNode) / nOnB
               * GridLayout::template project<currentQty, bQty>(electronFlux, bNode);
    }


    template<auto bQty, typename VecField>
    double hallDensityAt_(double const nOnB, VecField const& B,
                          MeshIndex<dimension> const& bNode) const
    {
        if (not hallDensity_.dependsOnB())
            return hallDensity_(nOnB);

        auto const Bx = GridLayout::template project<Scalar::Bx, bQty>(B(Component::X), bNode);
        auto const By = GridLayout::template project<Scalar::By, bQty>(B(Component::Y), bNode);
        auto const Bz = GridLayout::template project<Scalar::Bz, bQty>(B(Component::Z), bNode);
        // the same bits on every patch that holds the node (fixed_fma.hpp)
        double const Bxy2 = fixed_fma(Bx) * fixed_fma(Bx) + fixed_fma(By) * fixed_fma(By);
        double const B2   = fixed_fma(1.) * fixed_fma(Bxy2) + fixed_fma(Bz) * fixed_fma(Bz);
        return hallDensity_(nOnB, std::sqrt(B2));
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


    template<auto component, typename VecField>
    auto resistive_(VecField const& J, double const etaX,
                    MeshIndex<VecField::dimension> index) const
    {
        auto const& Jxyx = J(component);

        if constexpr (component == Component::X)
        {
            auto const jxOnEx = GridLayout::template project<Scalar::Jx, Scalar::Ex>(Jxyx, index);
            return etaX * jxOnEx;
        }

        if constexpr (component == Component::Y)
        {
            auto const jyOnEy = GridLayout::template project<Scalar::Jy, Scalar::Ey>(Jxyx, index);
            return etaX * jyOnEy;
        }

        if constexpr (component == Component::Z)
        {
            auto const jzOnEz = GridLayout::template project<Scalar::Jz, Scalar::Ez>(Jxyx, index);
            return etaX * jzOnEz;
        }
    }

    // D = eta G, G (moment nodes) projected on the E point
    template<auto component, typename VecField>
    auto drift_(VecField const& G, double const etaX, MeshIndex<VecField::dimension> index) const
    {
        auto const& Gc = G(component);

        if constexpr (component == Component::X)
            return etaX * GridLayout::template project<Scalar::Vx, Scalar::Ex>(Gc, index);
        if constexpr (component == Component::Y)
            return etaX * GridLayout::template project<Scalar::Vy, Scalar::Ey>(Gc, index);
        if constexpr (component == Component::Z)
            return etaX * GridLayout::template project<Scalar::Vz, Scalar::Ez>(Gc, index);
    }

    template<auto component, typename VecField, typename Field>
    auto hyperresistive_(VecField const& J, VecField const& B, Field const& n, double const nuX,
                         MeshIndex<VecField::dimension> index) const
    {
        if (hyper_mode == HyperMode::constant)
            return constant_hyperresistive_<component>(J, nuX, index);
        else if (hyper_mode == HyperMode::spatial)
            return spatial_hyperresistive_<component>(J, B, n, nuX, index);
        else // should not happen but otherwise -Wreturn-type fails with Werror
            throw std::runtime_error("Error - Ohm - unknown hyper_mode");
    }


    template<auto component, typename VecField>
    auto constant_hyperresistive_(VecField const& J, double const nuX,
                                  MeshIndex<VecField::dimension> index) const
    { // TODO : https://github.com/PHAREHUB/PHARE/issues/3
        return -nuX * laplacian(layout_, J(component), index);
    }


    template<auto component, typename VecField, typename Field>
    auto spatial_hyperresistive_(VecField const& J, VecField const& B, Field const& n,
                                 double const nuX, MeshIndex<VecField::dimension> index) const
    {
        auto const lvlCoeff        = 1. / std::pow(4, layout_.levelNumber());
        auto constexpr min_density = 0.1;
        auto computeHR             = [&]<auto dst>() {
            auto const BxOnE
                = GridLayout::template project<Scalar::Bx, dst>(B(Component::X), index);
            auto const ByOnE
                = GridLayout::template project<Scalar::By, dst>(B(Component::Y), index);
            auto const BzOnE
                = GridLayout::template project<Scalar::Bz, dst>(B(Component::Z), index);
            auto const nOnE = GridLayout::template project<Scalar::rho, dst>(n, index);
            auto b          = std::sqrt(BxOnE * BxOnE + ByOnE * ByOnE + BzOnE * BzOnE);
            return -nuX * (b / (nOnE + min_density) + 1) * lvlCoeff
                   * laplacian(layout_, J(component), index);
        };
        if constexpr (component == Component::X)
        {
            return computeHR.template operator()<Scalar::Ex>();
        }
        if constexpr (component == Component::Y)
        {
            return computeHR.template operator()<Scalar::Ey>();
        }
        if constexpr (component == Component::Z)
        {
            return computeHR.template operator()<Scalar::Ez>();
        }
    }
};


} // namespace PHARE::core
#endif
