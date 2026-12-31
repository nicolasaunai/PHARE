#ifndef PHARE_AMR_SOLVERS_ION_PUSH_FIELD_HPP
#define PHARE_AMR_SOLVERS_ION_PUSH_FIELD_HPP

#include "core/def.hpp"
#include "core/models/quantities/hybrid_quantities.hpp"
#include "core/numerics/ampere/ampere.hpp"
#include "core/numerics/ion_friction/ion_friction.hpp"
#include "core/numerics/ohm/ohm.hpp"
#include "core/numerics/ohm/planet_ohm.hpp"

#include <cstddef>
#include <iterator>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace PHARE::solver
{
/**
 * @brief The electric field that pushes the ions when something is resistive: the one of Ohm's law
 * without its resistive parts, which are no force on the ions.
 *
 * - eta J is the friction of the ions on the electrons. Each population is pushed with E plus the
 *   reaction of that friction on it (core::IonFriction): E - eta J for a single population. J is
 *   curl of B average, as the eta J held by E average, and of the evolved field alone.
 * - The eta_m J of the mantle of a planet (core::PlanetOhm) is no friction of the ions: every
 *   population is pushed with E - eta_m J there.
 *
 * With two populations or more the reaction also depends on the moments. The trial push reads the
 * time-n moments and keeps its terms; the real push restarts from the time-n particles, so it uses
 * the average of these and of the terms of the predicted moments, centered as E average is
 * (core::FrictionPush).
 */
template<typename HybridModel>
class IonPushField
{
    using GridLayout  = HybridModel::gridlayout_type;
    using Ions        = HybridModel::ions_type;
    using Population  = Ions::value_type;
    using Electromag  = HybridModel::electromag_type;
    using VecFieldT   = HybridModel::vecfield_type;
    using FieldT      = HybridModel::field_type;
    using PlanetOhm_t = core::PlanetOhm<GridLayout>;

    // the terms W and P of core::IonFriction, on the moment nodes, kept from the trial push to the
    // real one
    struct FrictionTerms
    {
        FieldT W;
        std::vector<VecFieldT> P; // one per population, in their order

        NO_DISCARD auto getCompileTimeResourcesViewList() { return std::forward_as_tuple(W); }
        NO_DISCARD auto getCompileTimeResourcesViewList() const { return std::forward_as_tuple(W); }
        NO_DISCARD auto& getRunTimeResourcesViewList() { return P; }
        NO_DISCARD auto const& getRunTimeResourcesViewList() const { return P; }
    };

public:
    IonPushField(std::string const& owner, core::OhmInfo const& ohmInfo)
        : ohmInfo_{ohmInfo}
        , name_{owner + "_ionPush"}
        , E_{name_ + "_E", core::HybridQuantity::Vector::E}
        , J_{name_ + "_J", core::HybridQuantity::Vector::J}
    {
    }

    //! false: the ions are pushed with the E of Ohm's law, this has no resource to register
    NO_DISCARD bool isNeeded(HybridModel const& model) const
    {
        return ohmInfo_.isResistive or (model.planet and model.planet->isResistive());
    }

    //! to be called before the resources are registered. The mantle of a planet takes no part in
    //! the friction between populations
    void makeFrictionTerms(Ions const& ions)
    {
        bool const populationsShareTheFriction = ohmInfo_.isResistive and ions.size() > 1;
        if (not populationsShareTheFriction or not frictionTerms_.empty())
            return;

        std::vector<VecFieldT> P;
        for (auto const& pop : ions)
            P.emplace_back(name_ + "_P_" + pop.name(), core::HybridQuantity::Vector::V);
        frictionTerms_.push_back(
            {FieldT{name_ + "_W", core::HybridQuantity::Scalar::rho}, std::move(P)});
    }

    /**
     * @brief The field of each population on the current patch, to be asked right before its push:
     * all are made in the same buffer.
     *
     * Reads B average, without the external field, and the moments, before the push resets them.
     */
    NO_DISCARD auto fieldOfEachPopulation(GridLayout const& layout, HybridModel const& model,
                                          Electromag const& average, core::FrictionPush const push)
    {
        auto const& ions = model.state.ions;
        PlanetOhm_t const planetOhm{model.planet, layout};
        auto const ohmInfo = ohmInfo_.onPatch(layout, GridLayout::options.field_ghost_width);
        // false on most patches when only a planet or damping layers are resistive
        bool const hasResistiveParts = ohmInfo.isResistive or planetOhm.actsOnPatch();

        if (hasResistiveParts)
        {
            // on the ghost box shrunk by one: the ghosts of B average are filled
            core::Ampere<GridLayout, core::AmpereBox{core::AmpereMode::ShrinkedGhost, 1}>{layout}(
                average.B, J_);
            updateFrictionTerms_(ions, ohmFriction_(layout, ohmInfo, planetOhm), push);
        }

        return [=, this, &ions, &E = average.E](Population const& pop) -> VecFieldT const& {
            if (not hasResistiveParts)
                return E;
            if (frictionTerms_.empty())
                removeResistiveParts_(layout, ohmInfo, planetOhm, E);
            else
                removeFriction_(pop, ions, layout, ohmInfo, planetOhm, E);
            return E_;
        };
    }


    NO_DISCARD auto getCompileTimeResourcesViewList() { return std::forward_as_tuple(E_, J_); }
    NO_DISCARD auto getCompileTimeResourcesViewList() const
    {
        return std::forward_as_tuple(E_, J_);
    }
    NO_DISCARD auto& getRunTimeResourcesViewList() { return frictionTerms_; }
    NO_DISCARD auto const& getRunTimeResourcesViewList() const { return frictionTerms_; }

private:
    // the populations are held in a vector
    static std::size_t indexOf_(Population const& pop, Ions const& ions)
    {
        return static_cast<std::size_t>(&pop - &*std::begin(ions));
    }

    // nothing with a single population
    void updateFrictionTerms_(Ions const& ions, auto const& friction, core::FrictionPush const push)
    {
        for (auto& [W, P] : frictionTerms_)
        {
            friction.weight(ions, W, push);
            for (auto const& pop : ions)
                friction.populationTerm(pop, ions, P[indexOf_(pop, ions)], push);
        }
    }

    // a single population: no moment is read
    void removeResistiveParts_(GridLayout const& layout, core::OhmInfo const& ohmInfo,
                               PlanetOhm_t const& planetOhm, VecFieldT const& E)
    {
        auto const etaAt = [&](auto const& Ecomponent, auto const&... ijk) {
            return planetOhm.isInPlanet(Ecomponent, ijk...)
                       ? planetOhm.resistivityAt(Ecomponent, ijk...)
                       : ohmEtaAt_(layout, ohmInfo, Ecomponent, ijk...);
        };
        core::IonFriction{layout, etaAt}.minusEtaJ(J_, E, E_);
    }

    void removeFriction_(Population const& pop, Ions const& ions, GridLayout const& layout,
                         core::OhmInfo const& ohmInfo, PlanetOhm_t const& planetOhm,
                         VecFieldT const& E)
    {
        auto const& [W, P] = frictionTerms_.front();
        ohmFriction_(layout, ohmInfo, planetOhm)
            .field(pop.charge(), W, P[indexOf_(pop, ions)], J_, E, E_);

        if (not planetOhm.actsOnPatch())
            return;

        auto const mantleEtaAt = [&](auto const& Ecomponent, auto const&... ijk) {
            return planetOhm.isInPlanet(Ecomponent, ijk...)
                       ? planetOhm.resistivityAt(Ecomponent, ijk...)
                       : 0.;
        };
        core::IonFriction{layout, mantleEtaAt}.minusEtaJ(J_, E_, E_);
    }

    // not in the planet, where Ohm's law is not used
    static auto ohmFriction_(GridLayout const& layout, core::OhmInfo const& ohmInfo,
                             PlanetOhm_t const& planetOhm)
    {
        auto const etaAt = [=](auto const& Ecomponent, auto const&... ijk) {
            return planetOhm.isInPlanet(Ecomponent, ijk...)
                       ? 0.
                       : ohmEtaAt_(layout, ohmInfo, Ecomponent, ijk...);
        };
        return core::IonFriction{layout, etaAt};
    }

    // as Ohm's law reads it, with the damping layers: else the ions in a layer would feel
    // (eta(x) - eta) J
    static double ohmEtaAt_(GridLayout const& layout, core::OhmInfo const& ohmInfo,
                            auto const& Ecomponent, auto const&... ijk)
    {
        if (not ohmInfo.hasLayers())
            return ohmInfo.eta;

        auto const amrIndex = layout.localToAMR(core::Point{ijk...}.as_signed());
        return ohmInfo.etaNuAt(layout.fieldNodeCoordinates(Ecomponent, amrIndex)).first;
    }


    core::OhmInfo ohmInfo_;
    std::string name_;

    VecFieldT E_;
    VecFieldT J_;
    std::vector<FrictionTerms> frictionTerms_; // one with two populations or more, else none
};

} // namespace PHARE::solver

#endif
