#ifndef PHARE_OHM_HPP
#define PHARE_OHM_HPP


#include "core/utilities/index/index.hpp"
#include "core/utilities/meta/enum_meta.hpp"
#include "core/data/grid/gridlayoutdefs.hpp"
#include "core/data/vecfield/vecfield_component.hpp"
#include "core/numerics/differential_operators.hpp"

#include "initializer/data_provider.hpp"

#include <algorithm>
#include <cstddef>
#include <stdexcept>
#include <type_traits>
#include <string>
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
        : OhmInfo{forPatch_(info, layout)}
        , layout_{layout}
    {
    }

    // The electron momentum equation without electron inertia, solved for E:
    // E = -(n Ve) x B / n + pressureTerm + resistive terms.
    // n: ion charge density. Ge: electron flux n Ve = Ji - J on the E nodes (Electrons::flux),
    // with Ji the moment-node flux averaged to the E nodes (Ions::computeChargeFluxOnENodes).
    // pressureTerm: -grad(Pe)/n on the E edges, from the electron pressure closure
    // (see pressure_term.hpp). J: total current, for the resistive terms.
    template<typename VecField, typename Field>
    void operator()(Field const& n, VecField const& Ge, VecField const& pressureTerm,
                    VecField const& B, VecField const& J, VecField& Enew)
    {
        run_(n, Ge, pressureTerm, B, J, static_cast<VecField const*>(nullptr), Enew);
    }

    // same, with the differential drift term D = eta G of the ion populations (IonDrift in
    // ion_friction.hpp): G on the moment nodes, nullptr when the charges are all equal (D = 0)
    template<typename VecField, typename Field>
    void operator()(Field const& n, VecField const& Ge, VecField const& pressureTerm,
                    VecField const& B, VecField const& J, VecField const* G, VecField& Enew)
    {
        run_(n, Ge, pressureTerm, B, J, G, Enew);
    }

private:
    GridLayout layout_;

    template<typename VecField, typename Field>
    void run_(Field const& n, VecField const& Ge, VecField const& pressureTerm, VecField const& B,
              VecField const& J, VecField const* G, VecField& Enew)
    {
        for (auto const c : {Component::X, Component::Y, Component::Z})
        {
            if (layout_.centering(pressureTerm(c)) != layout_.centering(Enew(c)))
                throw std::runtime_error("Error - Ohm - the pressure term must be E-centred");
            if (layout_.centering(Ge(c)) != layout_.centering(Enew(c)))
                throw std::runtime_error("Error - Ohm - the electron flux must be E-centred");
        }

        // lift the resistive / hyper-resistive runtime flags into compile-time tags: the per-cell
        // E_Eq_ branches only via if constexpr, skipping the projection / laplacian when eta or
        // nu is zero without ever testing the flags inside the evalOnBox loop.
        // withLayers: η and ν depend on the position, read at each E point. Without a layer the
        // loop never looks at the position.
        // D = eta G is a friction: there is none without resistivity
        Constexprifier{isResistive, isHyperResistive, hasLayers(), isResistive and G != nullptr}(
            [&]<bool withResistivity, bool withHyperResistivity, bool withLayers, bool withDrift>() {
                solve_<withResistivity, withHyperResistivity, withLayers, withDrift>(
                    n, Ge, pressureTerm, B, J, G, Enew);
            });
    }

    template<bool withResistivity, bool withHyperResistivity, bool withLayers, bool withDrift,
             typename VecField,
             typename Field>
    void solve_(Field const& n, VecField const& Ge, VecField const& pressureTerm, VecField const& B,
                VecField const& J, VecField const* G, VecField& Enew) const
    {
        using Pack = OhmPack<VecField, Field>;

        auto const& [Exnew, Eynew, Eznew] = Enew();

        layout_.evalOnBox(Exnew, [&](auto&... args) {
            this->template E_Eq_<Component::X, withResistivity, withHyperResistivity, withLayers,
                                 withDrift>(Pack{Enew, n, Ge, B, J, G}, pressureTerm(Component::X),
                                            args...);
        });
        layout_.evalOnBox(Eynew, [&](auto&... args) {
            this->template E_Eq_<Component::Y, withResistivity, withHyperResistivity, withLayers,
                                 withDrift>(Pack{Enew, n, Ge, B, J, G}, pressureTerm(Component::Y),
                                            args...);
        });
        layout_.evalOnBox(Eznew, [&](auto&... args) {
            this->template E_Eq_<Component::Z, withResistivity, withHyperResistivity, withLayers,
                                 withDrift>(Pack{Enew, n, Ge, B, J, G}, pressureTerm(Component::Z),
                                            args...);
        });
    }

    template<typename VecField, typename Field>
    struct OhmPack
    {
        VecField& Exyz;
        Field const& n;
        VecField const &Ge, &B, &J;
        VecField const* G; // differential drift, read only when withDrift
    };


    template<auto Tag, bool withResistivity, bool withHyperResistivity, bool withLayers,
             bool withDrift,
             typename OhmPack,
             typename PressureTerm, typename... IDXs>
    void E_Eq_(OhmPack&& pack, PressureTerm const& pressureTerm, IDXs const&... ijk) const
    {
        auto const& [E, n, Ge, B, J, G] = pack;
        auto& Exyz                      = E(Tag);

        static_assert(Components::check<Tag>());

        auto E_ = ideal_<Tag>(n, Ge, B, {ijk...}) + pressureTerm(ijk...);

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



    // The ideal term -Ve x B = -G x B / n, with G = n Ve = Ji - J the electron flux, written so
    // that it does no work on the electrons: sum_i G_i E_i = 0 over the periodic grid (#1577).
    // G lives on the E nodes, B/n on the B nodes, and each product is averaged to the B node and
    // back: E_x = -P_{Bz->Ex}(wz P_{Ey->Bz} Gy) + P_{By->Ex}(wy P_{Ez->By} Gz), w = B/n.
    // The averages P_{a->b} and P_{b->a} (2-point along each direction where a and b differ in
    // centering, a copy along the others) are transposes of each other, so the operator
    // G -> E is antisymmetric. Averaging Ve and B separately to the E node and multiplying there
    // (the former form) is not, and heats the plasma from particle noise. Ji is the moment-node
    // flux averaged to the E nodes, and the particles gather E with the transpose of that average
    // (Interpolator): the work of E on the ions is then exactly sum Ji.E, and Ji has the shape of
    // the n that w divides by. With E gathered from the E nodes directly, Ji would have to be
    // deposited with those narrower weights, and the density behind a strong shock empties. In a
    // cold plasma without resistivity the ions + B energy is then conserved up to time
    // integration error; the pressure and resistive terms still do their own, physical, work on
    // the electrons.
    // Reads G and n one node beyond the box E is computed on.
    template<auto component, typename VecField, typename Field>
    auto ideal_(Field const& n, VecField const& G, VecField const& B,
                MeshIndex<dimension> index) const
    {
        using enum Component;
        if constexpr (component == X)
            return -throughB_<Z, Y, X>(n, G, B, index) + throughB_<Y, Z, X>(n, G, B, index);
        if constexpr (component == Y)
            return throughB_<Z, X, Y>(n, G, B, index) - throughB_<X, Z, Y>(n, G, B, index);
        if constexpr (component == Z)
            return -throughB_<Y, X, Z>(n, G, B, index) + throughB_<X, Y, Z>(n, G, B, index);
    }


    // P_{B->E}(B / n P_{E->B} G): the electron flux component along fluxAxis averaged from its
    // E node to the node of the B component along bAxis, times B / n there, averaged back to the
    // node of the E component along eAxis
    template<auto bAxis, auto fluxAxis, auto eAxis, typename VecField, typename Field>
    auto throughB_(Field const& n, VecField const& G, VecField const& B,
                   MeshIndex<dimension> index) const
    {
        constexpr auto bQty    = Quantity::B()[static_cast<std::size_t>(bAxis)];
        constexpr auto fluxQty = Quantity::E()[static_cast<std::size_t>(fluxAxis)]; // E nodes
        constexpr auto eQty    = Quantity::E()[static_cast<std::size_t>(eAxis)];

        // no fixed_fma here (#1611): every product that feeds a sum is scaled by an average
        // weight (1/2, 1/4, 1/8), exact as a power of two, so however the compiler fuses
        // products into FMAs the result is the same
        auto const& Bcomp          = B(bAxis);
        auto const& fluxComp       = G(fluxAxis);
        auto const fluxTimesBOverN = [&](auto const& bNode) {
            return Bcomp(bNode) / GridLayout::template project<Scalar::rho, bQty>(n, bNode)
                   * GridLayout::template project<fluxQty, bQty>(fluxComp, bNode);
        };
        return GridLayout::template project<bQty, eQty>(fluxTimesBOverN, index);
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
    auto drift_(VecField const& G, double const etaX,
                MeshIndex<VecField::dimension> index) const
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
