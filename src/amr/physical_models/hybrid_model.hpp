#ifndef PHARE_HYBRID_MODEL_HPP
#define PHARE_HYBRID_MODEL_HPP


#include "amr/data/particles/particle_boundary_patch_strategy.hpp"
#include "amr/messengers/hybrid_messenger_info.hpp"
#include "amr/physical_models/external_field_manager.hpp"
#include "amr/physical_models/ion_tally_restart.hpp"
#include "amr/physical_models/physical_model.hpp"
#include "amr/resources_manager/level_ghost_ownerships.hpp"
#include "amr/resources_manager/resources_manager.hpp"
#include "amr/physical_models/hybrid_lazy_moments.hpp"

#include "core/boundary/boundary_manager.hpp"
#include "core/data/ions/particle_initializers/particle_initializer_factory.hpp"
#include "core/def.hpp"
#include "core/logger.hpp"
#include "core/models/hybrid_state.hpp"
#include "core/models/planet.hpp"

#include "initializer/data_provider.hpp"

#include <array>
#include <memory>
#include <optional>
#include <string>

namespace PHARE::solver
{
/**
 * @brief The HybridModel class is a concrete implementation of a IPhysicalModel. The class
 * holds a HybridState and a ResourcesManager.
 */
template<typename GridLayoutT, typename Electromag, typename Ions, typename Electrons,
         typename AMR_Types, typename Grid_t>
class HybridModel : public IPhysicalModel<AMR_Types>
{
public:
    static constexpr auto dimension    = GridLayoutT::dimension;
    static constexpr auto interp_order = GridLayoutT::options.interp_order;

    using Interface              = IPhysicalModel<AMR_Types>;
    using amr_types              = AMR_Types;
    using electrons_t            = Electrons;
    using patch_t                = AMR_Types::patch_t;
    using level_t                = AMR_Types::level_t;
    using physical_quantity_type = core::HybridQuantity;
    using gridlayout_type        = GridLayoutT;
    using electromag_type        = Electromag;
    using vecfield_type          = Electromag::vecfield_type;
    using field_type             = vecfield_type::field_type;
    using grid_type              = Grid_t;
    using ions_type              = Ions;
    using particle_array_type    = Ions::particle_array_type;
    using resources_manager_type = amr::ResourcesManager<gridlayout_type, grid_type>;
    using boundary_manager_type
        = core::BoundaryManager<gridlayout_type, field_type, particle_array_type>;
    using ParticleInitializerFactory
        = core::ParticleInitializerFactory<particle_array_type, gridlayout_type>;
    using external_field_manager_type = ExternalFieldManager<vecfield_type, gridlayout_type>;

    static constexpr std::string_view model_type_name = "HybridModel";
    static inline std::string const model_name{model_type_name};


    core::HybridState<Electromag, Ions, Electrons> state;
    external_field_manager_type externalFieldManager;
    std::optional<core::Planet<dimension>> const planet;
    std::shared_ptr<resources_manager_type> resourcesManager;
    std::shared_ptr<boundary_manager_type> boundaryManager;

    //! shared with the messenger that has this model as its coarse one
    std::shared_ptr<amr::LevelGhostOwnerships<GridLayoutT>> levelGhostOwnerships
        = std::make_shared<amr::LevelGhostOwnerships<GridLayoutT>>();

    // the ion moments of the outputs: the momentum tensors, which only they need, and the densities
    // and fluxes of redrawn ions
    amr::HybridLazyMoments<resources_manager_type, Ions, GridLayoutT> lazyMoments{
        levelGhostOwnerships};


    void initialize(level_t& level) override;


    /**
     * @brief allocate uses the ResourcesManager to allocate HybridState physical quantities on
     * the given Patch at the given allocateTime
     */
    virtual void allocate(patch_t& patch, double const allocateTime) override
    {
        resourcesManager->allocate(state, patch, allocateTime);
        resourcesManager->allocate(externalFieldManager.state(), patch, allocateTime);
    }


    std::vector<std::pair<std::string, int>> restartPatchData() const override
    {
        return resourcesManager->restart_patch_data(externalFieldManager.state());
    }




    /**
     * @brief fillMessengerInfo describes which variables of the model are to be initialized or
     * filled at ghost nodes.
     */
    void fillMessengerInfo(std::unique_ptr<amr::IMessengerInfo> const& info) const override;


    NO_DISCARD auto setOnPatch(patch_t& patch)
    {
        return resourcesManager->setOnPatch(patch, *this);
    }


    HybridModel(PHARE::initializer::PHAREDict const& dict,
                std::shared_ptr<resources_manager_type> const& _resourcesManager)
        : IPhysicalModel<AMR_Types>{model_name}
        , state{dict}
        , externalFieldManager{model_name, dict}
        , planet{core::Planet<dimension>::FROM(dict)}
        , resourcesManager{_resourcesManager}
    {
        if (externalFieldManager.isTimeDependent())
            throw std::runtime_error("HybridModel: the external field must be static, the solver "
                                     "has no dB0/dt term.");
        if (planet)
            absorbedIonsRestart_ = std::make_unique<IonTallyRestart<Ions>>(
                state.ions, [](auto& pop) -> auto& { return pop.absorbed(); },
                "PHARE_absorbed_ions");
        if (state.ions.hasSource())
            createdIonsRestart_ = std::make_unique<IonTallyRestart<Ions>>(
                state.ions, [](auto& pop) -> auto& { return pop.created(); }, "PHARE_created_ions");

        // Boundary conditions are registered for B and E, for the ion charge density and charge
        // flux that Ohm's law needs one node beyond the domain, and one particle condition per ion
        // population.
        std::vector<core::HybridQuantity::Scalar> const scalarQuantities = {
            core::HybridQuantity::Scalar::rho,
        };
        std::vector<core::HybridQuantity::Vector> const vectorQuantities = {
            core::HybridQuantity::Vector::B,
            core::HybridQuantity::Vector::E,
            core::HybridQuantity::Vector::V,
        };

        if (dict.contains("grid"))
            core::validatePhysicalBoundariesDeclared<dimension>(dict["grid"]);
        auto const has_bcs = dict.contains("grid") && dict["grid"].contains("domain_boundaries");
        boundaryManager    = std::make_shared<boundary_manager_type>(
            has_bcs ? dict["grid"]["domain_boundaries"] : PHARE::initializer::PHAREDict{},
            scalarQuantities, vectorQuantities,
            typename boundary_manager_type::Options{
                .populations = boundaryPopulations_(state.ions),
            });
    }

    void initializeExternalField(level_t& level, double time) override
    {
        externalFieldManager.initialize(*resourcesManager, level, time);
    }

    void updateExternalField(level_t& level, double time) override
    {
        externalFieldManager.update(*resourcesManager, level, time);
    }

    /**
     * @brief Applies the conditions of the physical faces that act at this moment of the step on
     * the particles, or the density and flux, of each population.
     */
    void applyParticleBoundaryConditions(level_t& level, core::ParticleBoundaryStage const stage,
                                         double const time)
    {
        PHARE_LOG_SCOPE(1, "HybridModel::applyParticleBoundaryConditions");

        for (auto const& pop : state.ions)
        {
            auto faces = particleFacesOf_(pop);
            for (auto const& patch : level)
                faces.apply(*patch, stage, time, levelGhostOwnerships->of(*patch));
        }
    }

    /**
     * @brief Empties the planet of the ions the level was just given: loaded, split from the
     * coarser level, redrawn from the finer one or taken from the level it replaces. They are not
     * counted as absorbed.
     */
    void removeIonsInsidePlanet(level_t& level)
    {
        removeInsidePlanet_(level, [](auto& pop) { return std::array{&pop.domainParticles()}; });
        removeLevelGhostIonsInsidePlanet(level);
    }

    //! same, for the level ghost ions only
    void removeLevelGhostIonsInsidePlanet(level_t& level)
    {
        removeInsidePlanet_(level, [](auto& pop) {
            return std::array{&pop.levelGhostParticles(), &pop.levelGhostParticlesOld(),
                              &pop.levelGhostParticlesNew()};
        });
    }

    virtual ~HybridModel() override {}

    //-------------------------------------------------------------------------
    //                  start the ResourcesUser interface
    //-------------------------------------------------------------------------

    NO_DISCARD bool isUsable() const { return core::isUsable(state, externalFieldManager.state()); }
    NO_DISCARD bool isSettable() const
    {
        return core::isSettable(state, externalFieldManager.state());
    }

    NO_DISCARD auto getCompileTimeResourcesViewList() const
    {
        return std::forward_as_tuple(state, externalFieldManager.state());
    }

    NO_DISCARD auto getCompileTimeResourcesViewList()
    {
        return std::forward_as_tuple(state, externalFieldManager.state());
    }

    //-------------------------------------------------------------------------
    //                  ends the ResourcesUser interface
    //-------------------------------------------------------------------------

    std::unordered_map<std::string, std::shared_ptr<core::NdArrayVector<dimension, int>>> tags;

private:
    //! the particle boundary conditions of a population, with the patch data they act on
    auto particleFacesOf_(auto const& pop) const
    {
        auto const [particlesId, densityId, fluxId] = resourcesManager->getIDsList(
            pop.name(), pop.particleDensity().name(), pop.flux().name());
        return amr::ParticleBoundaryPatchStrategy<GridLayoutT, Grid_t, boundary_manager_type>{
            *boundaryManager, pop.name(), particlesId, densityId, fluxId};
    }

    std::unique_ptr<IonTallyRestart<Ions>> absorbedIonsRestart_; // with a planet only
    std::unique_ptr<IonTallyRestart<Ions>> createdIonsRestart_;  // with an ion source only

    void removeInsidePlanet_(level_t& level, auto const& particleArraysOf)
    {
        if (!planet)
            return;

        for (auto& patch : resourcesManager->enumerate(level, state.ions))
        {
            core::PlanetCells const insidePlanet{planet,
                                                 amr::layoutFromPatch<gridlayout_type>(*patch)};
            if (insidePlanet.empty())
                continue;
            for (auto& pop : state.ions)
                for (auto* particles : particleArraysOf(pop))
                    particles->erase_if(insidePlanet);
        }
    }

    /** @brief Name, particles per cell, seed and charge of each population, read from its
     *  particle initializer as ParticleInitializerFactory does, for the boundary conditions. */
    static std::vector<core::ParticleBoundaryInfo> boundaryPopulations_(Ions const& ions)
    {
        std::vector<core::ParticleBoundaryInfo> populations;
        populations.reserve(ions.size());
        for (auto const& pop : ions)
        {
            auto const& info = pop.particleInitializerInfo();

            std::optional<std::size_t> seed;
            if (info.contains("init") and info["init"].contains("seed"))
                seed = info["init"]["seed"].template to<std::optional<std::size_t>>();

            // 0 if missing: only an inflow face needs it, and it refuses 0
            std::uint32_t ppc = 0;
            if (info.contains("nbr_part_per_cell"))
                ppc = static_cast<std::uint32_t>(info["nbr_part_per_cell"].template to<int>());

            populations.push_back({.name                = pop.name(),
                                   .nbrParticlesPerCell = ppc,
                                   .seed                = seed,
                                   .charge              = pop.charge()});
        }
        return populations;
    }
};




//-------------------------------------------------------------------------
//                             definitions
//-------------------------------------------------------------------------


template<typename GridLayoutT, typename Electromag, typename Ions, typename Electrons,
         typename AMR_Types, typename Grid_t>
void HybridModel<GridLayoutT, Electromag, Ions, Electrons, AMR_Types, Grid_t>::initialize(
    level_t& level)
{
    auto& rm = *(this->resourcesManager);
    for (auto& patch : rm.enumerate(level, *this))
    {
        // first initialize the ions
        auto layout = amr::layoutFromPatch<gridlayout_type>(*patch);
        auto& ions  = state.ions;

        for (auto& pop : ions)
        {
            auto const& info         = pop.particleInitializerInfo();
            auto particleInitializer = ParticleInitializerFactory::create(info, pop.name());
            particleInitializer->loadParticles(pop.domainParticles(), layout);
        }

        state.electromag.initialize(layout);
    }
}



template<typename GridLayoutT, typename Electromag, typename Ions, typename Electrons,
         typename AMR_Types, typename Grid_t>
void HybridModel<GridLayoutT, Electromag, Ions, Electrons, AMR_Types, Grid_t>::fillMessengerInfo(
    std::unique_ptr<amr::IMessengerInfo> const& info) const
{
    auto& hybridInfo = dynamic_cast<amr::HybridMessengerInfo&>(*info);

    // only the charge density and the charge flux are communicated: Ohm reads the density and
    // the charge flux averaged to the E nodes, an average made after each communication
    // (fillIonMomentGhosts, postSynchronize). The mass density and the bulk velocity are
    // diagnostics only
    hybridInfo.modelMagnetic      = state.electromag.B.name();
    hybridInfo.modelElectric      = state.electromag.E.name();
    hybridInfo.modelIonDensity    = state.ions.chargeDensityName();
    hybridInfo.modelIonChargeFlux = state.ions.chargeFlux().name();

    hybridInfo.initElectric.emplace_back(state.electromag.E.name());
    hybridInfo.initMagnetic.emplace_back(state.electromag.B.name());

    hybridInfo.ghostElectric.push_back(hybridInfo.modelElectric);
    hybridInfo.ghostMagnetic.push_back(hybridInfo.modelMagnetic);

    auto transform_ = [](auto& ions, auto& inserter) {
        std::transform(std::begin(ions), std::end(ions), std::back_inserter(inserter),
                       [](auto const& pop) { return pop.name(); });
    };
    transform_(state.ions, hybridInfo.interiorParticles);
    transform_(state.ions, hybridInfo.levelGhostParticlesOld);
    transform_(state.ions, hybridInfo.levelGhostParticlesNew);
    transform_(state.ions, hybridInfo.patchGhostParticles); // Might add more particle types in the
                                                            // future, for reflective BC for example

    for (auto const& pop : state.ions)
    {
        hybridInfo.ghostFlux.emplace_back(pop.flux().name());
        hybridInfo.sumBorderFields.emplace_back(pop.particleDensity().name());
    }

    hybridInfo.rebalancedMomentFields
        = {state.ions.chargeDensityName(), state.ions.massDensityName()};
    hybridInfo.rebalancedMomentVecFields
        = {state.ions.chargeFlux().name(), state.ions.velocity().name()};
    for (auto const& pop : state.ions)
    {
        hybridInfo.rebalancedMomentFields.emplace_back(pop.particleDensity().name());
        hybridInfo.rebalancedMomentFields.emplace_back(pop.chargeDensity().name());
        hybridInfo.rebalancedMomentVecFields.emplace_back(pop.flux().name());
    }
}




template<typename Model>
auto constexpr is_hybrid_model(Model* m) -> decltype(m->model_type_name, bool())
{
    return Model::model_type_name == "HybridModel";
}

template<typename... Args>
auto constexpr is_hybrid_model(Args...)
{
    return false;
}

template<typename Model>
auto constexpr is_hybrid_model_v = is_hybrid_model(static_cast<Model*>(nullptr));



} // namespace PHARE::solver

#endif
