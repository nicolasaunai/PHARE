#ifndef PHARE_OHM_HPP
#define PHARE_OHM_HPP


#include "core/utilities/box/box.hpp"
#include "core/utilities/index/index.hpp"
#include "core/utilities/meta/enum_meta.hpp"
#include "core/data/grid/gridlayoutdefs.hpp"
#include "core/data/electrons/hall_density.hpp"
#include "core/data/vecfield/vecfield_component.hpp"
#include "core/numerics/differential_operators.hpp"
#include "core/numerics/ohm/ideal_term.hpp"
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

    //! true if [from, to] along the layer's direction overlaps the layer: [face, face + L)
    //! for a lower face, (face - L, face] for an upper one
    bool reaches(double const from, double const to) const
    {
        return lower ? from < face + thickness and to >= face
                     : to > face - thickness and from <= face;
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
        double etaHere = eta, nuHere = nu;
        for (auto const& layer : layers)
        {
            auto const r = layer.ramp(x[layer.direction]);
            etaHere += layer.eta_max * r;
            nuHere += layer.nu_max * r;
        }
        return {etaHere, nuHere};
    }

    //! the same with only the layers that reach the patch, grown by a margin. A patch far from
    //! every layer has a uniform η and ν: no position to compute at each E point. Throws if a
    //! layer's direction is not one of the simulation's.
    template<typename GridLayout>
    OhmInfo onPatch(GridLayout const& layout, int const marginInCells) const
    {
        auto const cells = grow(layout.AMRBox(), marginInCells);
        std::vector<DampingLayer> layersOnPatch;
        for (auto const& layer : layers)
        {
            auto const iDir = layer.direction;
            if (iDir >= GridLayout::dimension)
                throw std::runtime_error("Ohm: a damping layer along direction "
                                         + std::to_string(iDir) + " in a "
                                         + std::to_string(GridLayout::dimension) + "D simulation");
            auto const dx = layout.meshSize()[iDir];
            if (layer.reaches(cells.lower[iDir] * dx, (cells.upper[iDir] + 1) * dx))
                layersOnPatch.push_back(layer);
        }
        return {eta, nu, hyper_mode, std::move(layersOnPatch)};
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

    //! E is computed on the domain nodes, the face node included: 2 cells is enough
    static constexpr int layerMargin = 2;

public:
    // what this patch keeps of the settings (onPatch), read by the tests
    using OhmInfo::hasLayers;
    using OhmInfo::isResistive;

    // hallDensity: the density of the Hall term. planet: it stops the electrons around it (its own
    // E is not made here, PlanetOhm sets it after)
    Ohm(OhmInfo const& info, GridLayout const& layout, HallDensity const& hallDensity,
        PlanetOhm<GridLayout> const& planet)
        : OhmInfo{info.onPatch(layout, layerMargin)}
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
    // G: differential drift of the ion populations (IonDrift in ion_friction.hpp), on the moment
    // nodes. eta G adds to the resistive terms. nullptr when the charges are all equal (G = 0).
    template<typename VecField, typename Field>
    void operator()(Field const& n, VecField const& Ji, VecField const& pressureTerm,
                    VecField const& B, VecField const& J, std::type_identity_t<VecField> const* G,
                    VecField& Enew) const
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
        // eta G is a friction as eta J is: there is none without resistivity
        Constexprifier{isResistive, isHyperResistive, hasLayers(), isResistive and G != nullptr}(
            [&]<bool withResistivity, bool withHyperResistivity, bool withLayers,
                bool withDrift>() {
                solve_<withResistivity, withHyperResistivity, withLayers, withDrift>(
                    n, Ji, pressureTerm, B, J, G, Enew);
            });
    }

private:
    GridLayout layout_;
    HallDensity hallDensity_;
    PlanetOhm<GridLayout> planet_;

    template<bool withResistivity, bool withHyperResistivity, bool withLayers, bool withDrift,
             typename VecField, typename Field>
    void solve_(Field const& n, VecField const& Ji, VecField const& pressureTerm, VecField const& B,
                VecField const& J, VecField const* G, VecField& Enew) const
    {
        using Pack = OhmPack<VecField, Field>;

        IdealTerm<GridLayout> const idealTerm{layout_, hallDensity_, planet_, n, Ji, B, J, Enew};

        auto const& [Exnew, Eynew, Eznew] = Enew();

        layout_.evalOnBox(Exnew, [&](auto&... args) {
            this->template E_Eq_<Component::X, withResistivity, withHyperResistivity, withLayers,
                                 withDrift>(Pack{Enew, n, idealTerm, B, J, G},
                                            pressureTerm(Component::X), args...);
        });
        layout_.evalOnBox(Eynew, [&](auto&... args) {
            this->template E_Eq_<Component::Y, withResistivity, withHyperResistivity, withLayers,
                                 withDrift>(Pack{Enew, n, idealTerm, B, J, G},
                                            pressureTerm(Component::Y), args...);
        });
        layout_.evalOnBox(Eznew, [&](auto&... args) {
            this->template E_Eq_<Component::Z, withResistivity, withHyperResistivity, withLayers,
                                 withDrift>(Pack{Enew, n, idealTerm, B, J, G},
                                            pressureTerm(Component::Z), args...);
        });
    }

    template<typename VecField, typename Field>
    struct OhmPack
    {
        VecField& Exyz;
        Field const& n;
        IdealTerm<GridLayout> const& idealTerm;
        VecField const &B, &J;
        VecField const* G; // differential drift, read only when withDrift
    };


    template<auto component, bool withResistivity, bool withHyperResistivity, bool withLayers,
             bool withDrift, typename OhmPack, typename PressureTerm, typename... IDXs>
    void E_Eq_(OhmPack&& pack, PressureTerm const& pressureTerm, IDXs const&... ijk) const
    {
        auto const& [E, n, idealTerm, B, J, G] = pack;
        auto& Ecomp                            = E(component);

        static_assert(Components::check<component>());

        auto electricField = idealTerm.template on<component>({ijk...}) + pressureTerm(ijk...);

        auto const [etaHere, nuHere] = [&]() -> std::pair<double, double> {
            if constexpr (withLayers)
                return etaNuAt(layout_.fieldNodeCoordinates(
                    Ecomp, layout_.localToAMR(Point{ijk...}.as_signed())));
            else
                return {eta, nu};
        }();

        if constexpr (withResistivity)
            electricField += etaHere * J(component)(ijk...); // J is on the E nodes
        if constexpr (withDrift)
            electricField += etaHere * driftOnE_<component>(*G, {ijk...});
        if constexpr (withHyperResistivity)
            electricField += hyperresistive_<component>(J, B, n, nuHere, {ijk...});

        Ecomp(ijk...) = electricField;
    }



    template<auto component, typename VecField>
    static auto driftOnE_(VecField const& G, MeshIndex<dimension> const& index)
    {
        constexpr auto iComponent = static_cast<std::size_t>(component);
        return GridLayout::template project<Quantity::V()[iComponent], Quantity::E()[iComponent]>(
            G(component), index);
    }

    template<auto component, typename VecField, typename Field>
    auto hyperresistive_(VecField const& J, VecField const& B, Field const& n, double const nuHere,
                         MeshIndex<VecField::dimension> index) const
    {
        if (hyper_mode == HyperMode::constant)
            return constant_hyperresistive_<component>(J, nuHere, index);
        else if (hyper_mode == HyperMode::spatial)
            return spatial_hyperresistive_<component>(J, B, n, nuHere, index);
        else // should not happen but otherwise -Wreturn-type fails with Werror
            throw std::runtime_error("Error - Ohm - unknown hyper_mode");
    }


    template<auto component, typename VecField>
    auto constant_hyperresistive_(VecField const& J, double const nuHere,
                                  MeshIndex<VecField::dimension> index) const
    { // TODO : https://github.com/PHAREHUB/PHARE/issues/3
        return -nuHere * laplacian(layout_, J(component), index);
    }


    template<auto component, typename VecField, typename Field>
    auto spatial_hyperresistive_(VecField const& J, VecField const& B, Field const& n,
                                 double const nuHere, MeshIndex<VecField::dimension> index) const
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
            return -nuHere * (b / (nOnE + min_density) + 1) * lvlCoeff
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
