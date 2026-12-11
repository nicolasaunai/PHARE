#ifndef PHARE_HYBRID_HYBRID_MESSENGER_STRATEGY_HPP
#define PHARE_HYBRID_HYBRID_MESSENGER_STRATEGY_HPP

#include "core/def.hpp" // IWYU pragma: keep
#include "core/logger.hpp"
#include "phare_mpi.hpp" // IWYU pragma: keep
#include "core/data/ndarray/ndarray_vector.hpp"
#include "core/models/quantities/hybrid_quantities.hpp"
#include "core/numerics/interpolator/interpolator.hpp"
#include "core/numerics/moments/moments.hpp"
#include "core/numerics/boundary_condition/daughton_face_sums.hpp"
#include "core/numerics/boundary_condition/open_face_domain.hpp"
#include "core/numerics/boundary_condition/open_face_fit.hpp"
#include "core/numerics/boundary_condition/open_face_state.hpp"
#include "mpi/mpi_utils.hpp"

#include "refiner_pool.hpp"
#include "synchronizer_pool.hpp"

#include "amr/data/field/coarsening/moments_coarsener.hpp"
#include "amr/types/amr_types.hpp"
#include "amr/messengers/messenger_info.hpp"
#include "amr/resources_manager/amr_utils.hpp"
#include "amr/messengers/hybrid_messenger_info.hpp"
#include "amr/messengers/hybrid_messenger_strategy.hpp"
#include "amr/data/field/refine/magnetic_refine_patch_strategy.hpp"
#include "amr/data/field/coarsening/electric_field_coarsener.hpp"
#include "amr/data/field/field_variable_fill_pattern.hpp"
#include "amr/data/field/refine/field_refine_operator.hpp"
#include "amr/data/field/refine/composite_field_refiner.hpp"
#include "amr/data/field/refine/magnetic_composite_refiner.hpp"
#include "amr/messengers/refinement_config.hpp"
#include "amr/data/field/coarsening/field_coarsen_operator.hpp"
#include "amr/data/field/coarsening/default_field_coarsener.hpp"
#include "amr/data/particles/particles_variable_fill_pattern.hpp"
#include "amr/data/field/time_interpolate/field_linear_time_interpolate.hpp"
#include "amr/data/particles/particle_boundary_patch_strategy.hpp"
#include "amr/utilities/boundary/physical_boundary_boxes.hpp"
#include "amr/utilities/box/amr_box.hpp"

#include <SAMRAI/hier/BlockId.h>
#include <SAMRAI/hier/IntVector.h>
#include <SAMRAI/hier/Patch.h>
#include <SAMRAI/xfer/RefineSchedule.h>
#include <SAMRAI/xfer/RefineAlgorithm.h>
#include <SAMRAI/hier/CoarseFineBoundary.h>
#include <SAMRAI/xfer/BoxGeometryVariableFillPattern.h>

#include <cstddef>
#include <iterator>
#include <map>
#include <memory>
#include <ranges>
#include <span>
#include <stdexcept>
#include <algorithm>
#include <array>
#include <string>
#include <vector>
#include <utility>
#include <iomanip>
#include <iostream>




namespace PHARE
{
namespace amr
{
    /** \brief An HybridMessenger is the specialization of a HybridMessengerStrategy for hybrid
     * to hybrid data communications.
     */
    template<typename HybridModel, typename RefinementParams>
    class HybridHybridMessengerStrategy : public HybridMessengerStrategy<HybridModel>
    {
        using amr_types     = HybridModel::amr_types;
        using level_t       = amr_types::level_t;
        using patch_t       = amr_types::patch_t;
        using hierarchy_t   = amr_types::hierarchy_t;
        using level_ptr     = amr_types::level_ptr;
        using hierarchy_ptr = amr_types::hierarchy_ptr;

        using GridT             = HybridModel::grid_type;
        using IonsT             = HybridModel::ions_type;
        using ElectromagT       = HybridModel::electromag_type;
        using VecFieldT         = HybridModel::vecfield_type;
        using TensorFieldT      = IonsT::tensorfield_type;
        using GridLayoutT       = HybridModel::gridlayout_type;
        using FieldT            = VecFieldT::field_type;
        using VectorFieldDataT  = TensorFieldData<1, GridLayoutT, GridT, core::HybridQuantity>;
        using ResourcesManagerT = HybridModel::resources_manager_type;
        using BoundaryManagerT  = HybridModel::boundary_manager_type;
        using IPhysicalModel    = HybridModel::Interface;

        static constexpr std::size_t dimension   = GridLayoutT::dimension;
        static constexpr std::size_t interpOrder = GridLayoutT::options.interp_order;

        using InteriorParticleRefineOp = RefinementParams::InteriorParticleRefineOp;
        using CoarseToFineRefineOpOld  = RefinementParams::CoarseToFineRefineOpOld;
        using CoarseToFineRefineOpNew  = RefinementParams::CoarseToFineRefineOpNew;

        using FieldTimeInterp = FieldLinearTimeInterpolate<GridLayoutT, GridT>;

        using VecFieldTimeInterp
            = VecFieldLinearTimeInterpolate<GridLayoutT, GridT, core::HybridQuantity>;

        template<typename Policy>
        using FieldCoarsenOp = FieldCoarsenOperator<GridLayoutT, GridT, Policy>;

        template<typename Policy>
        using VecFieldCoarsenOp
            = VecFieldCoarsenOperator<GridLayoutT, GridT, Policy, core::HybridQuantity>;

        using DefaultFieldCoarsenOp    = FieldCoarsenOp<DefaultFieldCoarsener<dimension>>;
        using DefaultVecFieldCoarsenOp = VecFieldCoarsenOp<DefaultFieldCoarsener<dimension>>;
        using MomentsFieldCoarsenOp    = FieldCoarsenOp<MomentsCoarsener<dimension>>;
        using MomentsVecFieldCoarsenOp = VecFieldCoarsenOp<MomentsCoarsener<dimension>>;
        using ElectricFieldCoarsenOp   = VecFieldCoarsenOp<ElectricFieldCoarsener<dimension>>;

    public:
        static inline std::string const stratName    = "HybridModel-HybridModel";
        static constexpr std::size_t rootLevelNumber = 0;


        HybridHybridMessengerStrategy(std::shared_ptr<ResourcesManagerT> const& manager,
                                      std::shared_ptr<BoundaryManagerT> const& boundaryManager,
                                      int const firstLevel,
                                      RefinementConfig const& refinementConfig = {})

            : HybridMessengerStrategy<HybridModel>{stratName}
            , resourcesManager_{manager}
            , boundaryManager_{boundaryManager}
            , firstLevel_{firstLevel}
        {
            makeRefineOperators_(refinementConfig);

            resourcesManager_->registerResources(Bold_);
            resourcesManager_->registerResources(Eold_);
            resourcesManager_->registerResources(sumVec_);
            resourcesManager_->registerResources(sumField_);
            resourcesManager_->registerResources(sumTensor_);
        }

        virtual ~HybridHybridMessengerStrategy() = default;



        /* ------------------------------------------------------------------------
                        methods used for the IMessenger interface
           ------------------------------------------------------------------------ */


        /**
         * @brief allocate the messenger strategy internal variables to the model
         * resourceManager
         */
        void allocate(patch_t& patch, double const allocateTime) const override
        {
            resourcesManager_->allocate(Bold_, patch, allocateTime);
            resourcesManager_->allocate(Eold_, patch, allocateTime);
            resourcesManager_->allocate(sumVec_, patch, allocateTime);
            resourcesManager_->allocate(sumField_, patch, allocateTime);
            resourcesManager_->allocate(sumTensor_, patch, allocateTime);
            for (auto const& field : daughtonSums_)
                resourcesManager_->allocate(*field, patch, allocateTime);
        }



        /**
         * @brief setup creates all SAMRAI algorithms to communicate data involved in a
         * messenger between the coarse and fine levels.
         *
         * This method creates the SAMRAI algorithms for communications associated between pairs
         * of variables. The function does not create the SAMRAI schedules since they depend on
         * the levels
         */
        void registerQuantities([[maybe_unused]] std::unique_ptr<IMessengerInfo> fromCoarserInfo,
                                std::unique_ptr<IMessengerInfo> fromFinerInfo) override
        {
            std::unique_ptr<HybridMessengerInfo> hybridInfo{
                dynamic_cast<HybridMessengerInfo*>(fromFinerInfo.release())};

            auto&& [b_id] = resourcesManager_->getIDsList(hybridInfo->modelMagnetic);

            magneticRefinePatchStrategy_.registerIDs(b_id);

            // we do not overwrite interior on patch ghost filling. In theory this doesn't matter
            // much since the only interior values are the outermost layer of faces of the domain,
            // and should be near equal from one patch to the other.
            BalgoPatchGhost.registerRefine(b_id, b_id, b_id, nullptr,
                                           nonOverwriteInteriorTFfillPattern);


            // for regrid, we need to overwrite the interior or else only the new ghosts would be
            // filled. We also need to use the regrid operator, which checks for nans before filling
            // the new values, as we do not want to overwrite the copy that was already done for the
            // faces that were already there before regrid.
            BregridAlgo.registerRefine(b_id, b_id, b_id, BRefineOp_,
                                       overwriteInteriorTFfillPattern);

            auto&& [e_id] = resourcesManager_->getIDsList(hybridInfo->modelElectric);


            EalgoPatchGhost.registerRefine(e_id, e_id, e_id, EfieldRefineOp_,
                                           nonOverwriteInteriorTFfillPattern);

            auto&& [e_reflux_id]  = resourcesManager_->getIDsList(hybridInfo->refluxElectric);
            auto&& [e_fluxsum_id] = resourcesManager_->getIDsList(hybridInfo->fluxSumElectric);


            RefluxAlgo.registerCoarsen(e_reflux_id, e_fluxsum_id, electricFieldCoarseningOp_);

            // we then need to refill the ghosts so that they agree with the newly refluxed cells

            PatchGhostRefluxedAlgo.registerRefine(e_reflux_id, e_reflux_id, e_reflux_id,
                                                  EfieldRefineOp_,
                                                  nonOverwriteInteriorTFfillPattern);

            registerGhostComms_(hybridInfo);
            registerInitComms(hybridInfo);
            registerSyncComms(hybridInfo);
        }



        void registerLevel(hierarchy_ptr const& hierarchy, int const levelNumber) override
        {
            // the level is new: drop the schedules of the level it replaces, rebuild same-level
            sameLevelBuiltOn_.erase(levelNumber);
            interLevelBuiltOn_.erase(levelNumber);
            removeInterLevelSchedules_(levelNumber);
            buildSameLevelSchedules_(hierarchy, levelNumber);
            sameLevelBuiltOn_[levelNumber] = levelsOf_(hierarchy, levelNumber, levelNumber);

            // inter-level schedules read the coarser levels, which may still be replaced before
            // the hierarchy settles (e.g. a level-0 rebalance), so onHierarchyChanged builds them
        }



        // Rebuilds the schedules of levelNumber that were built from a level since replaced.
        // Building a schedule is MPI-collective: all ranks take the same branches, because
        // SAMRAI replaces a level on all ranks at once.
        void onHierarchyChanged(hierarchy_ptr const& hierarchy, int const levelNumber) override
        {
            if (!builtOnCurrentLevels_(sameLevelBuiltOn_, hierarchy, levelNumber, levelNumber))
            {
                buildSameLevelSchedules_(hierarchy, levelNumber);
                sameLevelBuiltOn_[levelNumber] = levelsOf_(hierarchy, levelNumber, levelNumber);
            }

            if (levelNumber != rootLevelNumber
                and !builtOnCurrentLevels_(interLevelBuiltOn_, hierarchy, rootLevelNumber,
                                           levelNumber))
            {
                interLevelBuiltOn_.erase(levelNumber);
                removeInterLevelSchedules_(levelNumber);
                buildInterLevelSchedules_(hierarchy, levelNumber);
                interLevelBuiltOn_[levelNumber]
                    = levelsOf_(hierarchy, rootLevelNumber, levelNumber);
            }
        }



        void removeLevel(int const levelNumber) override
        {
            sameLevelBuiltOn_.erase(levelNumber);
            interLevelBuiltOn_.erase(levelNumber);
            removeInterLevelSchedules_(levelNumber);
            removeSameLevelSchedules_(levelNumber);
        }



        /**
         * @brief regrid performs the regriding communications for Hybrid to Hybrid messengers
         , all quantities that are in initialization refiners need to be regridded
         */
        void regrid(hierarchy_ptr const& hierarchy, int const levelNumber,
                    level_ptr const& oldLevel, IPhysicalModel& model,
                    double const initDataTime) override
        {
            auto& hybridModel = dynamic_cast<HybridModel&>(model);
            auto level        = hierarchy->getPatchLevel(levelNumber);

            bool const isRegriddingL0 = levelNumber == 0 and oldLevel;

            magneticRegriding_(hierarchy, level, oldLevel, hybridModel, initDataTime);
            electricInitRefiners_.regrid(hierarchy, levelNumber, oldLevel, initDataTime);
            domainParticlesRefiners_.regrid(hierarchy, levelNumber, oldLevel, initDataTime);

            // a level 0 rebalance moves the moments too (ghost nodes included): the level has
            // no new cell, and its totals are the ones synchronized from level 1, which a
            // deposit of its particles would lose (see HybridLevelInitializer)
            if (isRegriddingL0)
                momentRebalanceRefiners_.regrid(hierarchy, levelNumber, oldLevel, initDataTime);


            // we now call only levelGhostParticlesOld.fill() and not .regrid()
            // regrid() would refine from next coarser in regions of level not overlaping
            // oldLevel, but copy from domain particles of oldLevel where there is an
            // overlap while we do not a priori see why this could be wrong,but this led to
            // occasional failures of the SAMRAI MPI module. See
            // https://github.com/PHAREHUB/PHARE/issues/604 calling .fill() ensures that
            // levelGhostParticlesOld particles are filled exclusively from spliting next
            // coarser domain ones like when a new finest level is created.


            if (levelNumber != rootLevelNumber)
            {
                lvlGhostPartOldRefiners_.fillTransient(hierarchy, level, initDataTime);
                copyLevelGhostOldToPushable_(*level, model);
            }

            // the new root patches start without a stock (regrid only copies the domain
            // particles), so draw it again
            if (isRegriddingL0)
            {
                applyParticleBoundaryConditions(hybridModel.state.ions, *level, initDataTime,
                                                /*dt=*/0., core::ParticleBoundaryStage::Init);
                initOpenFaceStates_(hybridModel, *level, initDataTime);
            }

            // levelGhostNew will be refined in next firstStep

            // after filling the new level with the regrid schedule, some
            // nodes may not have been copied correctly, due to a bug in SAMRAI
            // it seems these nodes are only on ghost box border if that border
            // overlaps an old level patch border. See https://github.com/LLNL/SAMRAI/pull/293
        }

        std::string fineModelName() const override { return HybridModel::model_name; }

        std::string coarseModelName() const override { return HybridModel::model_name; }


        std::unique_ptr<IMessengerInfo> emptyInfoFromCoarser() override
        {
            return std::make_unique<HybridMessengerInfo>();
        }

        std::unique_ptr<IMessengerInfo> emptyInfoFromFiner() override
        {
            return std::make_unique<HybridMessengerInfo>();
        }

        /**
         * @brief initLevel is used to initialize hybrid data on the level levelNumer at
         * time initDataTime from hybrid coarser data.
         */
        void initLevel(hierarchy_ptr const& hierarchy, IPhysicalModel& model, level_t& level,
                       double const initDataTime) override
        {
            auto levelNumber = level.getLevelNumber();

            auto const levelPtr = hierarchy->getPatchLevel(levelNumber);

            // init-only schedules are used once, so they are built at fill time, not stored
            BalgoInit
                .createSchedule(levelPtr, nullptr, levelNumber - 1, hierarchy,
                                &magneticRefinePatchStrategy_)
                ->fillData(initDataTime);
            electricInitRefiners_.fillTransient(hierarchy, levelPtr, initDataTime);

            // no need to call these :
            // magGhostsRefiners_.fill(levelNumber, initDataTime);
            // elecGhostsRefiners_.fill(levelNumber, initDataTime);
            // because the SAMRAI schedules in the 'init' communicators
            // already fill the patch ghost box from the neighbor interior box.
            // so ghost nodes are already filled .

            PHARE_LOG_START(3, "hybhybmessengerStrat::initLevel : interior part fill schedule");
            domainParticlesRefiners_.fillTransient(hierarchy, levelPtr, initDataTime);
            PHARE_LOG_STOP(3, "hybhybmessengerStrat::initLevel : interior part fill schedule");

            lvlGhostPartOldRefiners_.fillTransient(hierarchy, levelPtr, initDataTime);


            // levelGhostParticles will be pushed during the advance phase
            // they need to be identical to levelGhostParticlesOld before advance
            copyLevelGhostOldToPushable_(level, model);
        }



        /* ------------------------------------------------------------------------
                     methods used for the HybridMessenger interface
           ------------------------------------------------------------------------ */


        void fillMagneticGhosts(VecFieldT& B, level_t const& level, double const fillTime) override
        {
            PHARE_LOG_SCOPE(3, "HybridHybridMessengerStrategy::fillMagneticGhosts");

            setNaNsOnVecfieldGhosts(B, level);
            magGhostsRefiners_.fill(B, level.getLevelNumber(), fillTime);
        }

        void fillElectricGhosts(VecFieldT& E, level_t const& level, double const fillTime) override
        {
            PHARE_LOG_SCOPE(3, "HybridHybridMessengerStrategy::fillElectricGhosts");

            setNaNsOnVecfieldGhosts(E, level);
            elecGhostsRefiners_.fill(E, level.getLevelNumber(), fillTime);
        }




        /**
         * @brief fillIonGhostParticles will fill the interior ghost particle array from
         * neighbor patches of the same level. Before doing that, it empties the array for
         * all populations
         */
        void fillIonGhostParticles(IonsT& ions, level_t& level, double const fillTime) override
        {
            PHARE_LOG_SCOPE(1, "HybridHybridMessengerStrategy::fillIonGhostParticles");

            domainGhostPartRefiners_.fill(level.getLevelNumber(), fillTime);

            for (auto patch : resourcesManager_->enumerate(level, ions))
                for (auto& pop : ions)
                    pop.patchGhostParticles().clear();
        }



        /**
         * @brief Apply the particle boundary conditions that act at this moment of the step, for
         * every population, on every patch of @p level.
         *
         * On every level, except for the conditions that keep their stock in levelGhostParticles
         * (usesLevelGhostStock: inflow, Daughton, open without a ghost state): on a refined level
         * that array holds the particles that come from the coarser level, so these act on the
         * root level only (the patch strategy skips them elsewhere).
         */
        void applyParticleBoundaryConditions(IonsT& ions, level_t& level, double const time,
                                             double const dt,
                                             core::ParticleBoundaryStage const stage) override
        {
            PHARE_LOG_SCOPE(1, "HybridHybridMessengerStrategy::applyParticleBoundaryConditions");

            assert(partBoundaryStrats_.size() == ions.size());
            bool const isRootLevel = level.getLevelNumber() == rootLevelNumber;
            for (auto& patch : level)
            {
                // on the root level every ghost cell along a face has a same-level neighbour or
                // is a physical corner: no neighbour list needed
                auto const* sameLevelNeighbours
                    = isRootLevel ? nullptr
                                  : &sameLevelNeighbourBoxes_.at(level.getLevelNumber())
                                         .at(patch->getGlobalId());
                for (std::size_t i = 0; i < ions.size(); ++i)
                {
                    // the strategies were made in the order of the populations
                    assert(partBoundaryStrats_[i]->populationName() == ions[i].name());
                    partBoundaryStrats_[i]->apply(*patch, stage, time, dt, sameLevelNeighbours);
                }
            }

            // the 10 sums of the Daughton fit were deposited at these stages, on the root level
            // (patch strategy): complete the nodes the patches share, ghost nodes included (D8)
            bool const depositsMomentsSums = stage == core::ParticleBoundaryStage::Init
                                             or stage == core::ParticleBoundaryStage::Moments;
            if (isRootLevel and depositsMomentsSums and anyFitFromMomentsSums_())
                borderSumFaceSums_(level, time);
        }



        /**
         * @brief Fit the face table of every open face, for the coarse step of duration @p dt
         * that starts at @p time (IMPL_SPEC_AMR_v1 1.2): on level 0 only, the same table on
         * every rank; the finer levels read it during their sub-steps. Nothing on a finer level.
         *
         * Each rank deposits the sums of the band next to the open faces from its level-0 domain
         * particles, border-sums them, records the face nodes of its own patches (the
         * populations' sums at nodes 1 and 2 inside the face, B next to it, P_e at node 1), and
         * every rank gathers every rank's records; each face's state rebuilds its table from them
         * (smoothing along the face, time filter over @p dt, ghost state).
         *
         * MPI collective: every rank calls it at the same moments.
         */
        void updateOpenFaceStates(IonsT& ions, VecFieldT& B, FieldT& electronPressure,
                                  level_t& level, double const time, double const dt) override
        {
            PHARE_LOG_SCOPE(1, "HybridHybridMessengerStrategy::updateOpenFaceStates");
            fitOpenFaceTables_(ions, B, electronPressure, ElectronPressure::computed, level, time,
                               dt);
        }



        // the border sums add, in place, the deposits of the patches sharing a node, in the same
        // order on all of them (see field_border_sum.hpp)
        void fillFluxBorders(IonsT& ions, level_t& level, double const fillTime) override
        {
            assert(popFluxBorderSumRefiners_.size() == ions.size());
            for (auto& refiner : popFluxBorderSumRefiners_)
                refiner.fill(level.getLevelNumber(), fillTime);
        }

        void fillDensityBorders(IonsT& ions, level_t& level, double const fillTime) override
        {
            // one particle density per population, the charge density is computed from it
            assert(popDensityBorderSumRefiners_.size() == ions.size());
            for (auto& refiner : popDensityBorderSumRefiners_)
                refiner.fill(level.getLevelNumber(), fillTime);
        }


        /**
         * @brief fillIonPopMomentGhosts works on moment ghost nodes
         *
         * level border nodes receive the deposition
         * of level ghost [old,new] particles for all populations, linear time interpolation
         * is used to get the contribution of old/new particles.
         * Each patch deposits the level ghost particles it owns only, so this is called before
         * the border sums, which add these deposits to the other patches and complete the
         * border nodes.
         */
        void fillIonPopMomentGhosts(IonsT& ions, level_t& level,
                                    double const afterPushTime) override
        {
            PHARE_LOG_SCOPE(1, "HybridHybridMessengerStrategy::fillIonPopMomentGhosts");

            auto alpha = timeInterpCoef_(afterPushTime, level.getLevelNumber());
            if (level.getLevelNumber() > 0 and (alpha < 0 or alpha > 1))
            {
                std::cout << std::setprecision(12) << alpha << "\n";
                throw std::runtime_error("ion moment ghost time interp coef invalid : alpha: "
                                         + std::to_string(alpha) + " beforePushTime "
                                         + std::to_string(afterPushTime) + " on level "
                                         + std::to_string(level.getLevelNumber()));
            }
            for (auto const& patch : level)
            {
                auto dataOnPatch = resourcesManager_->setOnPatch(*patch, ions);
                auto layout      = layoutFromPatch<GridLayoutT>(*patch);

                for (auto& pop : ions)
                {
                    auto& particleDensity = pop.particleDensity();
                    auto& flux            = pop.flux();

                    if (level.getLevelNumber() > 0) // no levelGhost on root level
                    {
                        // levelGhostParticlesOld and New, those this patch owns, with (1-alpha)
                        // and alpha coefs, respectively
                        auto const& ownership = levelGhostOwnership_.at(level.getLevelNumber())
                                                    .at(patch->getGlobalId());
                        core::depositOwned(interpolate_, pop.levelGhostParticlesOld(),
                                           particleDensity, flux, layout, ownership, 1. - alpha);
                        core::depositOwned(interpolate_, pop.levelGhostParticlesNew(),
                                           particleDensity, flux, layout, ownership, alpha);
                    }
                }
            }
        }


        // at level initialization, each patch deposits the levelGhostParticlesOld it owns, from
        // the ownership built with the level's schedules
        void depositLevelGhostParticlesOld(IonsT& ions, level_t& level) override
        {
            auto const& ownership = levelGhostOwnership_.at(level.getLevelNumber());
            for (auto& patch : resourcesManager_->enumerate(level, ions))
            {
                auto const layout = layoutFromPatch<GridLayoutT>(*patch);
                core::depositParticles(ions, layout, interpolate_,
                                       core::LevelGhostDeposit{ownership.at(patch->getGlobalId())});
            }
        }


        /**
         * @brief firstStep : in the HybridHybridMessengerStrategy, the firstStep method is
         * used to get level border ghost particles from the next coarser level. These
         * particles are defined in the future at the time the method is called because the
         * coarser level is ahead in time. These particles are communicated only at first
         * step of a substepping cycle. They will be used with the levelGhostParticlesOld
         * particles to get the moments on level border nodes. The method is does nothing if
         * the level is the root level because the root level cannot get levelGhost from
         * next coarser (it has none).
         */
        void firstStep(IPhysicalModel& /*model*/, level_t& level, double const currentTime,
                       double const prevCoarserTime, double const newCoarserTime) override
        {
            PHARE_LOG_SCOPE(3, "HybridHybridMessengerStrategy::firstStep");

            auto levelNumber = level.getLevelNumber();
            if (newCoarserTime < prevCoarserTime)
                throw std::runtime_error(
                    "Error : prevCoarserTime (" + std::to_string(prevCoarserTime)
                    + ") should be < newCoarserTime (" + std::to_string(prevCoarserTime) + ")");

            // root level has no levelghost particles
            if (levelNumber != 0)
            {
                PHARE_LOG_START(3, "HybridHybridMessengerStrategy::firstStep.fill");
                lvlGhostPartNewRefiners_.fill(levelNumber, currentTime);
                PHARE_LOG_STOP(3, "HybridHybridMessengerStrategy::firstStep.fill");

                // during firstStep() coarser level and current level are at the same time
                // so 'time' is also the beforePushCoarseTime_
                beforePushCoarseTime_[levelNumber] = prevCoarserTime;
                afterPushCoarseTime_[levelNumber]  = newCoarserTime;
            }
        }


        /**
         * @brief lastStep is used to perform operations at the last step of a substepping
         * cycle. It is called after the level is advanced. Here for hybrid-hybrid messages,
         * the method moves levelGhostParticlesNew particles into levelGhostParticlesOld
         * ones. Then levelGhostParticlesNew are emptied since it will be filled again at
         * firstStep of the next substepping cycle. the new CoarseToFineOld content is then
         * copied to levelGhostParticles so that they can be pushed during the next subcycle
         */
        void lastStep(IPhysicalModel& model, level_t& level) override
        {
            if (level.getLevelNumber() == 0)
                return;

            PHARE_LOG_SCOPE(3, "HybridHybridMessengerStrategy::lastStep");

            auto& hybridModel = static_cast<HybridModel&>(model);
            for (auto& patch : level)
            {
                auto& ions       = hybridModel.state.ions;
                auto dataOnPatch = resourcesManager_->setOnPatch(*patch, ions);
                for (auto& pop : ions)
                {
                    auto& levelGhostParticlesOld = pop.levelGhostParticlesOld();
                    auto& levelGhostParticlesNew = pop.levelGhostParticlesNew();
                    auto& levelGhostParticles    = pop.levelGhostParticles();

                    std::swap(levelGhostParticlesNew, levelGhostParticlesOld);
                    levelGhostParticlesNew.clear();
                    levelGhostParticles = levelGhostParticlesOld;
                }
            }
        }




        /**
         * @brief prepareStep is the concrete implementation of the
         * HybridMessengerStrategy::prepareStep method For hybrid-Hybrid communications.
         * This method copies the electromagnetic field defined at t=n. Since prepareStep()
         * is called just before advancing the level, this operation actually saves the t=n
         * versions of B and E into the messenger. When the time comes that the next finer
         * level needs to time interpolate these quantities at its ghost nodes, this level
         * will be able to interpolate at required time because the t=n fields of previous
         * next coarser step will be in the messenger.
         */
        void prepareStep(IPhysicalModel& model, level_t& level, double currentTime) override
        {
            PHARE_LOG_SCOPE(3, "HybridHybridMessengerStrategy::prepareStep");

            auto& hybridModel = static_cast<HybridModel&>(model);
            for (auto& patch : level)
            {
                auto dataOnPatch = resourcesManager_->setOnPatch(
                    *patch, hybridModel.state.electromag, hybridModel.state.J,
                    hybridModel.state.ions, Bold_, Eold_);

                resourcesManager_->setTime(Bold_, *patch, currentTime);
                resourcesManager_->setTime(Eold_, *patch, currentTime);

                Bold_.copyData(hybridModel.state.electromag.B);
                Eold_.copyData(hybridModel.state.electromag.E);
            }
        }




        void fillRootGhosts(IPhysicalModel& model, level_t& level,
                            double const initDataTime) override
        {
            auto levelNumber = level.getLevelNumber();
            assert(levelNumber == 0);

            auto& hybridModel = static_cast<HybridModel&>(model);

            // TODO : still useful?
            elecGhostsRefiners_.fill(hybridModel.state.electromag.E, levelNumber, initDataTime);

            // Ampere and Ohm at initialization and the first particle push read the B ghosts.
            // Unfilled, they hold the initial condition at their own coordinate, which across a
            // periodic boundary is not the value of the domain node they stand for.
            auto& B = hybridModel.state.electromag.B;
            fillMagneticGhosts(B, level, initDataTime);

            // A face on a periodic boundary is initialised twice, at x=0 and at x=L: make every
            // patch holding it agree once, before anything reads B. This must follow the ghost
            // fill: the max runs over whole ghost overlaps, so ghosts still holding initializer
            // values would leak into the interior.
            magMaxRootRefiners_.fill(B, levelNumber, initDataTime);

            // first draw of the stock beyond the inflow faces
            applyParticleBoundaryConditions(hybridModel.state.ions, level, initDataTime,
                                            /*dt=*/0., core::ParticleBoundaryStage::Init);

            // the open faces' table, from the particles just loaded: the Moments deposit of the
            // level creation reads it
            initOpenFaceStates_(hybridModel, level, initDataTime);

            // J ghosts need no filling here: J is computed locally by Ampere on
            // physical+1, exactly the layer the Ohm laplacian reads.
            //
            // do we need moment ghosts filled here?
            // a priori no because those are at this time only needed for coarsening, which
            // will not happen before the first advance
        }



        void synchronize(level_t& level) override
        {
            PHARE_LOG_SCOPE(3, "HybridHybridMessengerStrategy::synchronize");

            auto levelNumber = level.getLevelNumber();
            PHARE_LOG_LINE_STR("synchronizing level " + std::to_string(levelNumber));

            // call coarsning schedules...
            electroSynchronizers_.sync(levelNumber);
            chargeDensitySynchronizers_.sync(levelNumber);
            ionChargeFluxSynchronizers_.sync(levelNumber);
        }

        // this function coarsens the fluxSum onto the corresponding coarser fluxes (E in hybrid),
        // and fills the patch ghosts, making it ready for the faraday in the solver.reflux()
        void reflux(int const coarserLevelNumber, int const fineLevelNumber,
                    double const syncTime) override
        {
            refluxSchedules.at(fineLevelNumber)->coarsenData();
            patchGhostRefluxedSchedules.at(coarserLevelNumber)->fillData(syncTime);
        }

        // after coarsening, domain nodes have been updated and therefore patch ghost nodes
        // will probably stop having the exact same value as their overlapped neighbor
        // note that NONE of the refiners used here overwrite interior nodes
        // because the point is to re-sync patch ghost nodes with overlaped domain nodes
        void postSynchronize(IPhysicalModel& model, level_t& level, double const time) override
        {
            auto levelNumber  = level.getLevelNumber();
            auto& hybridModel = static_cast<HybridModel&>(model);

            PHARE_LOG_LINE_STR("postSynchronize level " + std::to_string(levelNumber));

            // this electric schedule should probably only be a patch ghost one
            // since levelghost nodes are not affected by the coarsening
            elecGhostsRefiners_.fill(hybridModel.state.electromag.E, levelNumber, time);

            chargeDensityPatchGhostsRefiners_.fill(levelNumber, time);
        }

    private:
        void buildSameLevelSchedules_(hierarchy_ptr const& hierarchy, int const levelNumber)
        {
            auto const level = hierarchy->getPatchLevel(levelNumber);

            if (levelNumber != rootLevelNumber)
            {
                auto& ownership = levelGhostOwnership_[levelNumber];
                ownership.clear();
                auto const neighbors
                    = makeLevelGhostNeighbors<GridLayoutT>(*hierarchy, levelNumber);
                for (auto const& patch : *level)
                    ownership.emplace(patch->getGlobalId(),
                                      makeLevelGhostOwnershipFor<GridLayoutT>(*patch, neighbors));

                auto& neighbourBoxes = sameLevelNeighbourBoxes_[levelNumber];
                neighbourBoxes.clear();
                for (auto const& patch : *level)
                    neighbourBoxes.emplace(
                        patch->getGlobalId(),
                        sameLevelNeighbourBoxes<GridLayoutT::dimension>(*patch, neighbors));
                PHARE_DEBUG_DO(checkLevelGhostOwnership<GridLayoutT>(
                                   *hierarchy, *level, [&](auto const& patch) -> auto const& {
                                       return ownership.at(patch.getGlobalId());
                                   });)
            }

            magPatchGhostsRefineSchedules[levelNumber]
                = BalgoPatchGhost.createSchedule(level, &magneticRefinePatchStrategy_);

            elecPatchGhostsRefineSchedules[levelNumber] = EalgoPatchGhost.createSchedule(level);

            // technically not needed for finest as refluxing is not done onto it.
            patchGhostRefluxedSchedules[levelNumber] = PatchGhostRefluxedAlgo.createSchedule(level);

            // on the root level there is no coarser source, so these are same-level schedules
            if (levelNumber == rootLevelNumber)
            {
                elecGhostsRefiners_.registerLevel(hierarchy, level);
                magGhostsRefiners_.registerLevel(hierarchy, level);
                magMaxRootRefiners_.registerLevel(hierarchy, level);
            }
            domainGhostPartRefiners_.registerLevel(hierarchy, level);

            chargeDensityPatchGhostsRefiners_.registerLevel(hierarchy, level);

            for (auto& refiner : popFluxBorderSumRefiners_)
                refiner.registerLevel(hierarchy, level);

            for (auto& refiner : popDensityBorderSumRefiners_)
                refiner.registerLevel(hierarchy, level);

            for (auto& refiner : daughtonSumRefiners_)
                refiner.registerLevel(hierarchy, level);
        }



        void buildInterLevelSchedules_(hierarchy_ptr const& hierarchy, int const levelNumber)
        {
            auto const level = hierarchy->getPatchLevel(levelNumber);

            elecGhostsRefiners_.registerLevel(hierarchy, level);
            magGhostsRefiners_.registerLevel(hierarchy, level);

            // refluxing
            auto const& coarseLevel      = hierarchy->getPatchLevel(levelNumber - 1);
            refluxSchedules[levelNumber] = RefluxAlgo.createSchedule(coarseLevel, level);

            lvlGhostPartNewRefiners_.registerLevel(hierarchy, level);

            // and these for coarsening
            electroSynchronizers_.registerLevel(hierarchy, level);
            chargeDensitySynchronizers_.registerLevel(hierarchy, level);
            ionChargeFluxSynchronizers_.registerLevel(hierarchy, level);
        }



        // the levels lo..hi of the hierarchy, recorded against the schedules built from them
        static auto levelsOf_(hierarchy_ptr const& hierarchy, int const lo, int const hi)
        {
            std::vector<std::weak_ptr<level_t>> levels;
            for (auto ilvl = lo; ilvl <= hi; ++ilvl)
                levels.emplace_back(hierarchy->getPatchLevel(ilvl));
            return levels;
        }

        // whether the schedules of level hi were built against the current levels lo..hi
        static bool builtOnCurrentLevels_(auto const& builtOn, hierarchy_ptr const& hierarchy,
                                          int const lo, int const hi)
        {
            auto const it = builtOn.find(hi);
            if (it == builtOn.end())
                return false;
            for (auto ilvl = lo; ilvl <= hi; ++ilvl)
                if (it->second[ilvl - lo].lock() != hierarchy->getPatchLevel(ilvl))
                    return false;
            return true;
        }

        void removeInterLevelSchedules_(int const levelNumber)
        {
            elecGhostsRefiners_.removeLevel(levelNumber);
            magGhostsRefiners_.removeLevel(levelNumber);
            lvlGhostPartNewRefiners_.removeLevel(levelNumber);
            electroSynchronizers_.removeLevel(levelNumber);
            chargeDensitySynchronizers_.removeLevel(levelNumber);
            ionChargeFluxSynchronizers_.removeLevel(levelNumber);
            refluxSchedules.erase(levelNumber);
        }

        // what buildSameLevelSchedules_ made for a level other than the root
        void removeSameLevelSchedules_(int const levelNumber)
        {
            levelGhostOwnership_.erase(levelNumber);
            sameLevelNeighbourBoxes_.erase(levelNumber);
            magPatchGhostsRefineSchedules.erase(levelNumber);
            elecPatchGhostsRefineSchedules.erase(levelNumber);
            patchGhostRefluxedSchedules.erase(levelNumber);
            domainGhostPartRefiners_.removeLevel(levelNumber);
            chargeDensityPatchGhostsRefiners_.removeLevel(levelNumber);
            for (auto& refiner : popFluxBorderSumRefiners_)
                refiner.removeLevel(levelNumber);
            for (auto& refiner : popDensityBorderSumRefiners_)
                refiner.removeLevel(levelNumber);
        }

        // Select the field-refinement operators once at construction. The composite runtime
        // kernels are built from the configured order; B uses the stage-1 magnetic kernel (fills
        // every fine face; the magnetic patch strategy runs the stage-2 divB touch-up afterward).
        // Particle refine operators (interior / level-ghost) are NOT touched.
        void makeRefineOperators_(RefinementConfig const& config)
        {
            auto fieldKernel = [&] {
                return std::make_shared<KernelFieldRefineOperator<GridLayoutT, GridT>>(
                    makeRefineKernel<GridLayoutT, GridT>(config.order));
            };
            auto vecKernel = [&] {
                return std::make_shared<KernelVecFieldRefineOperator<VectorFieldDataT>>(
                    makeRefineKernel<GridLayoutT, GridT>(config.order));
            };
            auto magKernel = [&] {
                return std::make_shared<KernelVecFieldRefineOperator<VectorFieldDataT>>(
                    makeMagneticRefineKernel<GridLayoutT, GridT>(config.order));
            };

            fieldRefineOp_  = fieldKernel();
            BInitRefineOp_  = magKernel();
            BRefineOp_      = magKernel();
            EfieldRefineOp_ = vecKernel();
        }

        void registerGhostComms_(std::unique_ptr<HybridMessengerInfo> const& info)
        {
            // *********************************************************************
            // all of the ghost refiners take the nonOverwriteInteriorTFfillPattern as
            // domain nodes are already computed
            // *********************************************************************


            // model-E and Eavg C-F ghosts are time interpolated between the coarse E
            // snapshots Eold_ (t=n) and model E (t=n+1). Eavg is filled at the half-time
            // abscissa by the solver; model-E at newTime. Each one keeps its own patch strategy,
            // so that the physical-boundary ghosts are filled by its boundary condition.
            registerGhostRefinePatchStrategies_(elecPatchStrats_, info->ghostElectric);
            for (std::size_t i = 0; i < info->ghostElectric.size(); ++i)
            {
                elecGhostsRefiners_.addTimeRefiner(
                    info->ghostElectric[i], info->modelElectric, Eold_.name(), EfieldRefineOp_,
                    vecFieldTimeOp_, info->ghostElectric[i], nonOverwriteInteriorTFfillPattern,
                    elecPatchStrats_[i]);
            }


            // the strategy is per quantity, not per refiner: each one registers the id of its
            // quantity, so that the physical-boundary ghosts are filled by its boundary condition
            registerGhostRefinePatchStrategies_(magPatchStrats_, info->ghostMagnetic);

            // B (and Bpred) C-F ghosts are time interpolated between Bold_ (t=n) and model
            // B (t=n+1). Per-refiner magnetic patch strategy is carried through so the
            // divB touch-up still runs after spatial refine.
            for (std::size_t i = 0; i < info->ghostMagnetic.size(); ++i)
            {
                magGhostsRefiners_.addTimeRefiner(
                    info->ghostMagnetic[i], info->modelMagnetic, Bold_.name(), BRefineOp_,
                    vecFieldTimeOp_, info->ghostMagnetic[i], nonOverwriteInteriorTFfillPattern,
                    magPatchStrats_[i]);
            }

            magMaxRootRefiners_.addStaticRefiner(
                info->modelMagnetic, info->modelMagnetic, nullptr, info->modelMagnetic,
                std::make_shared<
                    TensorFieldGhostInterpOverlapFillPattern<GridLayoutT, /*rank_=*/1>>());


            // J has no refiner: it is never communicated, each level computes it
            // locally via Ampere on physical+1 from the time-refined B ghosts.

            // same level schedule: patch ghost nodes are copied from neighbor patches at the
            // same time, no time interpolation
            chargeDensityPatchGhostsRefiners_.addStaticRefiner(
                info->modelIonDensity, fieldRefineOp_, info->modelIonDensity,
                nonOverwriteInteriorFieldFillPattern);

            registerParticleBoundaryStrategies_(info);
        }




        /**
         * @brief Register a list of refine patch strategy pointers corresponding to a list of
         * keys.
         *
         * @tparam RefinePatchStrategyT type inheriting from SAMRAI's `RefinePatchStrategy`
         * @param patchStrategies the list of refine patch strategy pointers.
         * @param keys the list of keys.
         */
        template<typename RefinePatchStrategyT>
        void registerGhostRefinePatchStrategies_(
            std::vector<std::shared_ptr<RefinePatchStrategyT>>& patchStrategies,
            std::vector<std::string> const& keys)
        {
            patchStrategies.clear(); // registerQuantities must be idempotent
            patchStrategies.reserve(keys.size());
            for (auto const& key : keys)
            {
                auto&& [id]     = resourcesManager_->getIDsList(key);
                auto patchStrat = std::make_shared<RefinePatchStrategyT>(*boundaryManager_);
                patchStrat->registerIDs(id);
                patchStrategies.push_back(patchStrat);
            }
        }




        //! does P_e hold the current state? Not at level creation: the first Ohm comes after
        //! the moments, whose deposit needs the open faces' state
        enum class ElectronPressure { computed, notComputedYet };

        //! at level creation and after a level-0 regrid: a first fit (dt = 0, no time filter),
        //! with a = 0 since P_e is not computed yet. The first step fits again, with P_e
        void initOpenFaceStates_(HybridModel& model, level_t& level, double const time)
        {
            constexpr double firstFit = 0.; // dt <= 0: no time filter
            auto& state               = model.state;
            fitOpenFaceTables_(state.ions, state.electromag.B, state.electrons.pressure(),
                               ElectronPressure::notComputedYet, level, time, firstFit);
        }

        void fitOpenFaceTables_(IonsT& ions, VecFieldT& B, FieldT& electronPressure,
                                ElectronPressure const pressure, level_t& level, double const time,
                                double const dt)
        {
            // one fit per coarse step, on level 0; every rank takes the same branch (the
            // boundaries are built from the same input on every rank)
            bool const isRootLevel = level.getLevelNumber() == rootLevelNumber;
            if (!isRootLevel or !hasOpenFace_())
                return;
            throwIfPopulationOrderDiffers_(ions);

            depositFaceBands_(level);
            borderSumFaceSums_(level, time);
            auto const localRecords
                = localFaceNodeRecords_(ions, B, electronPressure, pressure, level);
            auto const masses = populationMasses_(ions);
            for (auto const location : openFaceLocations_())
                openFaceStateAt_(location)->rebuild(
                    gatheredRecords_(localRecords[indexOf_(location)], ions.size()), masses,
                    faceExtent_(level, location), dt);
        }

        //! the sums the fit reads, from the domain particles in the band of every open face, on
        //! every level-0 patch: the patches the band reaches deposit, all zero their fields
        void depositFaceBands_(level_t& level) const
        {
            auto const bands = core::faceSumBandsOf(domainCells_(level), openFaceLocations_());
            for (auto& patch : level)
                for (auto const& strategy : partBoundaryStrats_)
                    strategy->depositDomainSums(*patch, bands);
        }

        //! complete the sum fields' nodes that patches share, ghost nodes included (D8)
        void borderSumFaceSums_(level_t& level, double const time)
        {
            for (auto& refiner : daughtonSumRefiners_)
                refiner.fill(level.getLevelNumber(), time);
        }

        //! true if a population fits a Daughton face from the sums of the Init / Moments stages
        bool anyFitFromMomentsSums_() const
        {
            return std::ranges::any_of(partBoundaryStrats_, [](auto const& strategy) {
                return strategy->fitsFromMomentsSums();
            });
        }

        //! position of the face at @p location in a list of one entry per face of the domain
        static std::size_t indexOf_(core::BoundaryLocation const location)
        {
            return static_cast<std::size_t>(location);
        }

        //! per face (indexOf_), the records of the face nodes of this rank's level-0 patches
        std::vector<std::vector<core::FaceNodeRecord<dimension>>>
        localFaceNodeRecords_(IonsT const& ions, VecFieldT& B, FieldT& electronPressure,
                              ElectronPressure const pressure, level_t& level) const
        {
            std::vector<std::vector<core::FaceNodeRecord<dimension>>> records(2 * dimension);
            FieldT const* const Pe
                = pressure == ElectronPressure::computed ? &electronPressure : nullptr;
            for (auto& patch : level)
            {
                auto dataOnPatch       = resourcesManager_->setOnPatch(*patch, B, electronPressure);
                auto const layout      = layoutFromPatch<GridLayoutT>(*patch);
                auto const populations = populationSumFields_(ions, *patch);
                forEachOpenFace_(
                    *patch, [&](core::BoundaryLocation const location, auto const& face) {
                        auto patchRecords = core::faceNodeRecords(face, populations, B, Pe, layout);
                        std::ranges::move(patchRecords,
                                          std::back_inserter(records[indexOf_(location)]));
                    });
            }
            return records;
        }

        /**
         * @brief Every rank's records of one face, on every rank, in rank order. MPI collective:
         * every rank calls it for every open face, in the same order (openFaceLocations_), also a
         * rank with no patch on that face.
         */
        std::vector<core::FaceNodeRecord<dimension>>
        gatheredRecords_(std::vector<core::FaceNodeRecord<dimension>> const& local,
                         std::size_t const nbrPopulations) const
        {
            std::vector<core::FaceNodeRecord<dimension>> all;
            for (auto const& fromRank : mpi::collectVector(core::packed(local)))
            {
                auto records = core::unpackedFaceNodeRecords<dimension>(
                    std::span<double const>{fromRank}, nbrPopulations);
                std::ranges::move(records, std::back_inserter(all));
            }
            return all;
        }

        //! the cells of the level-0 domain
        core::Box<int, dimension> domainCells_(level_t const& level) const
        {
            auto const& domain = level.getPhysicalDomain(SAMRAI::hier::BlockId::zero());
            return phare_box_from<dimension>(domain.getBoundingBox());
        }

        //! the level-0 face nodes of the face at @p location, and the periodic directions
        core::FaceExtent<dimension> faceExtent_(level_t const& level,
                                                core::BoundaryLocation const location) const
        {
            // 0 along the directions that are not periodic
            auto const period
                = level.getGridGeometry()->getPeriodicShift(level.getRatioToLevelZero());
            std::array<bool, dimension> periodic;
            for (std::size_t direction = 0; direction < dimension; ++direction)
                periodic[direction] = period[static_cast<unsigned int>(direction)] != 0;
            return core::faceExtentOf(domainCells_(level), location, periodic);
        }

        //! the populations' masses, in the ions' order
        std::vector<double> populationMasses_(IonsT const& ions) const
        {
            std::vector<double> masses;
            masses.reserve(ions.size());
            for (std::size_t i = 0; i < ions.size(); ++i)
                masses.push_back(ions[i].mass());
            return masses;
        }

        //! the sum fields and the mass of each population on @p patch, in the ions' order (the
        //! strategies were made in that order: throwIfPopulationOrderDiffers_)
        std::vector<core::PopulationSumFields<FieldT>>
        populationSumFields_(IonsT const& ions, patch_t const& patch) const
        {
            std::vector<core::PopulationSumFields<FieldT>> populations;
            populations.reserve(ions.size());
            for (std::size_t i = 0; i < ions.size(); ++i)
                populations.push_back({partBoundaryStrats_[i]->sumFields(patch), ions[i].mass()});
            return populations;
        }

        /**
         * @brief The table of a face stores the populations in the ions' order, and the
         * particle boundary strategies (their sum fields, their conditions) were made in the
         * order of the model's messenger info: refuse to go on if the two differ.
         */
        void throwIfPopulationOrderDiffers_(IonsT const& ions) const
        {
            auto const sameNames = [&] {
                for (std::size_t i = 0; i < ions.size(); ++i)
                    if (partBoundaryStrats_[i]->populationName() != ions[i].name())
                        return false;
                return true;
            };
            if (partBoundaryStrats_.size() != ions.size() or !sameNames())
                throw std::runtime_error("open face: the particle boundary strategies are not in "
                                         "the order of the ions' populations");
        }

        //! the ghost state of the face at @p location, null if that face is not open
        std::shared_ptr<typename BoundaryManagerT::boundary_type::open_face_state_type>
        openFaceStateAt_(core::BoundaryLocation const location) const
        {
            auto const* boundary = boundaryManager_->getBoundary(location);
            return boundary ? boundary->openFaceState() : nullptr;
        }

        /**
         * @brief The locations of the open faces, in increasing order. From the boundary
         * manager, which every rank builds from the same input: the same list on every rank,
         * whether or not it holds a patch on these faces.
         */
        std::vector<core::BoundaryLocation> openFaceLocations_() const
        {
            std::vector<core::BoundaryLocation> locations;
            for (auto const index : std::views::iota(std::size_t{0}, 2 * dimension))
                if (auto const location = static_cast<core::BoundaryLocation>(index);
                    openFaceStateAt_(location))
                    locations.push_back(location);
            return locations;
        }

        //! true if a face of the domain is open: it has a ghost state to fit
        bool hasOpenFace_() const { return !openFaceLocations_().empty(); }

        //! call @p fn(location, face) for each open face that @p patch touches
        template<typename Fn>
        void forEachOpenFace_(patch_t const& patch, Fn&& fn) const
        {
            auto const patchCells = phare_box_from<dimension>(patch.getBox());
            forEachPhysicalBoundaryBox<dimension>(
                patch, particleGhostWidth_, *boundaryManager_, [&](auto const& boundaryBox) {
                    bool const isOpen = boundaryBox.boundary.openFaceState() != nullptr;
                    bool const isFace = boundaryBox.codim == 1; // the face nodes, not a corner
                    if (!isOpen or !isFace)
                        return;
                    fn(boundaryBox.location,
                       core::OpenFaceOnPatch<dimension>{boundaryBox.location, patchCells,
                                                        boundaryBox.box});
                });
        }



        /**
         * @brief Create one ParticleBoundaryPatchStrategy per ion population.
         *
         * HybridModel fills info->patchGhostParticles (population names), info->sumBorderFields
         * (their particle densities) and info->ghostFlux (their fluxes) in the same population
         * order, so index i of the three lists is the same population.
         *
         * @param info the messenger info given by the model.
         */
        void registerParticleBoundaryStrategies_(std::unique_ptr<HybridMessengerInfo> const& info)
        {
            auto const& popNames = info->patchGhostParticles;
            if (info->sumBorderFields.size() != popNames.size()
                or info->ghostFlux.size() != popNames.size())
                throw std::runtime_error("registerParticleBoundaryStrategies_: expected one "
                                         "density and one flux per population");

            partBoundaryStrats_.clear(); // registerQuantities must be idempotent
            partBoundaryStrats_.reserve(popNames.size());
            daughtonSumRefiners_.clear();
            for (std::size_t i = 0; i < popNames.size(); ++i)
            {
                auto const [particlesId, densityId, fluxId] = resourcesManager_->getIDsList(
                    popNames[i], info->sumBorderFields[i], info->ghostFlux[i]);

                auto strat = std::make_shared<ParticleBoundaryPatchStrategyT>(*boundaryManager_,
                                                                              popNames[i]);
                strat->registerIDs(particlesId, densityId, fluxId);
                throwIfDaughtonAndOpenFacesShareSums_(popNames[i]);
                if (populationUsesFaceSums_(popNames[i]))
                    strat->registerSumIDs(registerDaughtonSums_(popNames[i]));
                partBoundaryStrats_.push_back(std::move(strat));
            }
        }



        /**
         * @brief A Daughton face fits from the sums of the Init and Moments stages, an open face
         * deposits its own at its fit, in the same sum fields of the population: they cannot
         * both serve one population.
         */
        void throwIfDaughtonAndOpenFacesShareSums_(std::string const& population) const
        {
            bool hasDaughtonFace = false;
            bool hasOpenFace     = false;
            for (auto const index : std::views::iota(std::size_t{0}, 2 * dimension))
            {
                auto const* boundary
                    = boundaryManager_->getBoundary(static_cast<core::BoundaryLocation>(index));
                auto const condition
                    = boundary ? boundary->getParticleCondition(population) : nullptr;
                if (!condition or !condition->usesFaceSums())
                    continue;
                bool const isDaughton
                    = condition->getType() == core::ParticleBoundaryConditionType::Daughton;
                hasDaughtonFace = hasDaughtonFace or isDaughton;
                hasOpenFace     = hasOpenFace or !isDaughton;
            }
            if (hasDaughtonFace and hasOpenFace)
                throw std::runtime_error("population '" + population
                                         + "': a Daughton face and an open face cannot be used "
                                           "together, they share the sum fields");
        }

        //! true if a face of the domain reads the Daughton sums of @p population (usesFaceSums)
        bool populationUsesFaceSums_(std::string const& population) const
        {
            for (std::size_t l = 0; l < 2 * dimension; ++l)
                if (auto const* boundary
                    = boundaryManager_->getBoundary(static_cast<core::BoundaryLocation>(l)))
                    if (auto const condition = boundary->getParticleCondition(population);
                        condition and condition->usesFaceSums())
                        return true;
            return false;
        }

        /**
         * @brief The 10 sum fields of @p population for the Daughton fit (D8): node fields owned
         * by this messenger, deposited by the particle boundary patch strategy at Init and
         * Moments, then border-summed here like the population density. Returns their ids.
         */
        std::array<int, core::daughton::nbrSums> registerDaughtonSums_(std::string const& population)
        {
            std::array<int, core::daughton::nbrSums> ids;
            for (std::size_t k = 0; k < core::daughton::nbrSums; ++k)
            {
                auto const name = "PHARE_daughtonSum" + std::to_string(k) + "_" + population;
                auto const known = std::find_if(daughtonSums_.begin(), daughtonSums_.end(),
                                                [&](auto const& f) { return f->name() == name; });
                if (known == daughtonSums_.end())
                {
                    daughtonSums_.push_back(
                        std::make_unique<FieldT>(name, core::HybridQuantity::Scalar::rho));
                    resourcesManager_->registerResources(*daughtonSums_.back());
                }
                ids[k] = *resourcesManager_->getID(name);
                daughtonSumRefiners_.emplace_back(resourcesManager_)
                    .addStaticRefiner(name, nullptr, name,
                                      std::make_shared<FieldGhostInterpOverlapFillPattern<GridLayoutT>>());
            }
            return ids;
        }



        void registerInitComms(std::unique_ptr<HybridMessengerInfo> const& info)
        {
            auto b_id = resourcesManager_->getID(info->modelMagnetic);
            BalgoInit.registerRefine(*b_id, *b_id, *b_id, BInitRefineOp_,
                                     overwriteInteriorTFfillPattern);

            // no fill pattern given for this init
            // will use boxgeometryvariable fillpattern, itself using the
            // field geometry with overwrite_interior true from SAMRAI
            // we could set the overwriteInteriorTFfillPattern it would be the same.
            // Each one keeps its own patch strategy, so that the physical-boundary ghosts of a new
            // or regridded level, and the coarse data refined next to a physical boundary, are
            // filled by its boundary condition.
            registerGhostRefinePatchStrategies_(elecInitPatchStrats_, info->initElectric);
            for (std::size_t i = 0; i < info->initElectric.size(); ++i)
            {
                electricInitRefiners_.addStaticRefiner(info->initElectric[i], EfieldRefineOp_,
                                                       info->initElectric[i], nullptr,
                                                       elecInitPatchStrats_[i]);
            }

            // level 0 only, never refined: an op for the schedule to be valid
            momentRebalanceRefiners_.addStaticRefiners(info->rebalancedMomentFields, fieldRefineOp_,
                                                       info->rebalancedMomentFields);
            momentRebalanceRefiners_.addStaticRefiners(
                info->rebalancedMomentVecFields, EfieldRefineOp_, info->rebalancedMomentVecFields);


            domainParticlesRefiners_.addStaticRefiners(
                info->interiorParticles, interiorParticleRefineOp_, info->interiorParticles);


            lvlGhostPartOldRefiners_.addStaticRefiners(info->levelGhostParticlesOld,
                                                       levelGhostParticlesOldOp_,
                                                       info->levelGhostParticlesOld);


            lvlGhostPartNewRefiners_.addStaticRefiners(info->levelGhostParticlesNew,
                                                       levelGhostParticlesNewOp_,
                                                       info->levelGhostParticlesNew);


            domainGhostPartRefiners_.addStaticRefiners(
                info->patchGhostParticles, nullptr, info->patchGhostParticles,
                std::make_shared<ParticleDomainFromGhostFillPattern<GridLayoutT>>());


            for (auto const& vecfield : info->ghostFlux)
                popFluxBorderSumRefiners_.emplace_back(resourcesManager_)
                    .addStaticRefiner(
                        vecfield, nullptr, vecfield,
                        std::make_shared<
                            TensorFieldGhostInterpOverlapFillPattern<GridLayoutT, /*rank_=*/1>>());

            for (auto const& field : info->sumBorderFields)
                popDensityBorderSumRefiners_.emplace_back(resourcesManager_)
                    .addStaticRefiner(
                        field, nullptr, field,
                        std::make_shared<FieldGhostInterpOverlapFillPattern<GridLayoutT>>());
        }



        void registerSyncComms(std::unique_ptr<HybridMessengerInfo> const& info)
        {
            electroSynchronizers_.add(info->modelElectric, electricFieldCoarseningOp_,
                                      info->modelElectric);

            // no patch ghost refill after sync for the charge flux: the electron velocity
            // is only computed and used on the physical box
            ionChargeFluxSynchronizers_.add(info->modelIonChargeFlux, vecFieldMomentsCoarseningOp_,
                                            info->modelIonChargeFlux);

            chargeDensitySynchronizers_.add(info->modelIonDensity, fieldMomentsCoarseningOp_,
                                            info->modelIonDensity);
        }




        void copyLevelGhostOldToPushable_(level_t& level, IPhysicalModel& model)
        {
            auto& hybridModel = static_cast<HybridModel&>(model);
            for (auto& patch : level)
            {
                auto& ions       = hybridModel.state.ions;
                auto dataOnPatch = resourcesManager_->setOnPatch(*patch, ions);
                for (auto& pop : ions)
                {
                    auto& levelGhostParticlesOld = pop.levelGhostParticlesOld();
                    auto& levelGhostParticles    = pop.levelGhostParticles();

                    levelGhostParticles = levelGhostParticlesOld;
                }
            }
        }




        double timeInterpCoef_(double const afterPushTime, std::size_t levelNumber)
        {
            return (afterPushTime - beforePushCoarseTime_[levelNumber])
                   / (afterPushCoarseTime_[levelNumber] - beforePushCoarseTime_[levelNumber]);
        }




        void magneticRegriding_(hierarchy_ptr const& hierarchy, level_ptr const& level,
                                level_ptr const& oldLevel, HybridModel& hybridModel,
                                double const initDataTime)
        {
            auto magSchedule = BregridAlgo.createSchedule(
                level, oldLevel, level->getNextCoarserHierarchyLevelNumber(), hierarchy,
                &magneticRefinePatchStrategy_);
            magSchedule->fillData(initDataTime);
        }


        /** * @brief setNaNsOnFieldGhosts sets NaNs on all the ghost nodes of the field on this
         * patch.
         *
         * The ghost refiners (magGhostsRefiners_, elecGhostsRefiners_) run one
         * SAMRAI RefineSchedule per fill. It first copies from the interiors of the other
         * patches of the same level (patch ghosts, periodic images included), then refines from
         * the coarser level only where no patch of this level overlaps (level ghosts). The refine
         * operators only write nodes that are still NaN, so the NaNs left after the copy are
         * exactly the level ghost nodes, and the nodes the copy already filled are not
         * overwritten. Setting NaNs on the patch ghosts too is therefore harmless: the copy
         * fills them before the refinement reads anything.
         *
         * This is needed because the schedule copy is done before refinement
         * as a result of FieldVariable::fineBoundaryRepresentsVariable=false
         */
        void setNaNsOnFieldGhosts(FieldT& field)
        {
            auto const nGhosts = GridLayoutT::nDNbrGhosts(core::QtyCentering::primal)[0];
            field[core::NdArrayMask{0, nGhosts - 1}]
                = std::numeric_limits<typename FieldT::type>::quiet_NaN();
        }

        void setNaNsOnFieldGhosts(FieldT& field, level_t const& level)
        {
            for ([[maybe_unused]] auto& patch : resourcesManager_->enumerate(level, field))
                setNaNsOnFieldGhosts(field);
        }

        void setNaNsOnVecfieldGhosts(VecFieldT& vf, level_t const& level)
        {
            for ([[maybe_unused]] auto& patch : resourcesManager_->enumerate(level, vf))
                for (auto& field : vf)
                    setNaNsOnFieldGhosts(field);
        }

        VecFieldT Bold_{stratName + "_Bold", core::HybridQuantity::Vector::B};
        VecFieldT Eold_{stratName + "_Eold", core::HybridQuantity::Vector::E};

        // scratch fields of the diagnostics, which use them under these names
        // (diagnostic_model_view.hpp)
        TensorFieldT sumTensor_{"PHARE_sumTensor", core::HybridQuantity::Tensor::M};
        VecFieldT sumVec_{"PHARE_sumVec", core::HybridQuantity::Vector::V};
        FieldT sumField_{"PHARE_sumField", core::HybridQuantity::Scalar::rho};




        //! ResourceManager shared with other objects (like the HybridModel)
        std::shared_ptr<ResourcesManagerT> resourcesManager_;
        std::shared_ptr<BoundaryManagerT> boundaryManager_;

        //! the ghost cells beyond a face that the boundary boxes cover, as for the particles
        SAMRAI::hier::IntVector const particleGhostWidth_{
            SAMRAI::tbox::Dimension{static_cast<unsigned short>(dimension)},
            static_cast<int>(GridLayoutT::options.particle_ghost_width)};


        int const firstLevel_;
        std::unordered_map<std::size_t, double> beforePushCoarseTime_;
        std::unordered_map<std::size_t, double> afterPushCoarseTime_;

        core::Interpolator<dimension, interpOrder> interpolate_;

        using rm_t                    = ResourcesManagerT;
        using RefineOperator          = SAMRAI::hier::RefineOperator;
        using TimeInterpolateOperator = SAMRAI::hier::TimeInterpolateOperator;

        // these refiners are used to initialize electromagnetic fields when creating
        // a new level (initLevel) or regridding (regrid)
        using InitRefinerPool             = RefinerPool<rm_t, RefinerType::InitField>;
        using GhostRefinerPool            = RefinerPool<rm_t, RefinerType::GhostField>;
        using InitDomPartRefinerPool      = RefinerPool<rm_t, RefinerType::InitInteriorPart>;
        using LevelBorderFieldRefinerPool = RefinerPool<rm_t, RefinerType::LevelBorderField>;
        using DomainGhostPartRefinerPool  = RefinerPool<rm_t, RefinerType::ExteriorGhostParticles>;
        using PatchGhostRefinerPool       = RefinerPool<rm_t, RefinerType::PatchGhostField>;
        using FieldGhostSumRefinerPool    = RefinerPool<rm_t, RefinerType::PatchFieldBorderSum>;
        using VecFieldGhostSumRefinerPool = RefinerPool<rm_t, RefinerType::PatchVecFieldBorderSum>;
        using VecFieldGhostMaxRefinerPool = RefinerPool<rm_t, RefinerType::PatchVecFieldBorderMax>;
        using FieldFillPattern_t          = FieldFillPattern<dimension>;
        using TensorFieldFillPattern_t    = TensorFieldFillPattern<dimension /*, rank=1*/>;

        //! += flux on ghost box overlap incomplete population moment nodes
        std::vector<VecFieldGhostSumRefinerPool> popFluxBorderSumRefiners_;
        //! += density on ghost box overlap incomplete population moment nodes
        std::vector<FieldGhostSumRefinerPool> popDensityBorderSumRefiners_;
        //! the 10 sum fields of the Daughton fit, per population that has a Daughton face (D8)
        std::vector<std::unique_ptr<FieldT>> daughtonSums_;
        std::vector<FieldGhostSumRefinerPool> daughtonSumRefiners_;

        InitRefinerPool electricInitRefiners_{resourcesManager_};

        //! the ion moments of level 0, moved by a rebalance
        InitRefinerPool momentRebalanceRefiners_{resourcesManager_};


        SAMRAI::xfer::RefineAlgorithm BalgoPatchGhost;
        SAMRAI::xfer::RefineAlgorithm BalgoInit;
        SAMRAI::xfer::RefineAlgorithm BregridAlgo;
        SAMRAI::xfer::RefineAlgorithm EalgoPatchGhost;
        std::map<int, std::shared_ptr<SAMRAI::xfer::RefineSchedule>> magPatchGhostsRefineSchedules;
        std::map<int, std::shared_ptr<SAMRAI::xfer::RefineSchedule>> magGhostsRefineSchedules;
        std::map<int, std::shared_ptr<SAMRAI::xfer::RefineSchedule>> BpredGhostsRefineSchedules;
        std::map<int, std::shared_ptr<SAMRAI::xfer::RefineSchedule>> elecPatchGhostsRefineSchedules;

        SAMRAI::xfer::CoarsenAlgorithm RefluxAlgo{SAMRAI::tbox::Dimension{dimension}};
        SAMRAI::xfer::RefineAlgorithm PatchGhostRefluxedAlgo;
        std::map<int, std::shared_ptr<SAMRAI::xfer::CoarsenSchedule>> refluxSchedules;
        std::map<int, std::shared_ptr<SAMRAI::xfer::RefineSchedule>> patchGhostRefluxedSchedules;

        // Level objects each level's schedules were built against: {L} for same-level schedules,
        // [root, L] for inter-level ones (coarse interpolation can read below L-1). SAMRAI
        // replaces a reinitialised level object and never changes a kept one in place.
        std::map<int, std::vector<std::weak_ptr<level_t>>> sameLevelBuiltOn_;
        std::map<int, std::vector<std::weak_ptr<level_t>>> interLevelBuiltOn_;

        //! store refiners for electric fields that need ghosts to be filled
        GhostRefinerPool elecGhostsRefiners_{resourcesManager_};

        GhostRefinerPool magGhostsRefiners_{resourcesManager_};
        // root level only, for the one-time B equalization in fillRootGhosts
        VecFieldGhostMaxRefinerPool magMaxRootRefiners_{resourcesManager_};

        // moment ghosts
        // There is no level ghost refiner for the moments: on level ghost nodes they come
        // only from the deposit of level ghost particles, which leaves the outermost level
        // ghost nodes incomplete (missing the outside contribution). A level ghost schedule
        // cannot replace that deposit: at interp order >= 2, level ghost particles also
        // contribute to domain nodes. Such a schedule would be needed to fill the pure level
        // ghost nodes of the charge density and charge flux, or to coarsen moments with a
        // multiple point operator.

        PatchGhostRefinerPool chargeDensityPatchGhostsRefiners_{resourcesManager_};

        // pool of refiners for interior particles of each population
        // and the associated refinement operator
        InitDomPartRefinerPool domainParticlesRefiners_{resourcesManager_};

        using RefOp_ptr = std::shared_ptr<RefineOperator>;

        RefOp_ptr interiorParticleRefineOp_{std::make_shared<InteriorParticleRefineOp>()};

        //! store communicators for coarse to fine particles old
        // pools of refiners to fill level ghost particles, old and new ones
        // and their associated refinement operator
        static auto constexpr LGRefT = RefinerType::LevelBorderParticles;
        RefinerPool<rm_t, LGRefT> lvlGhostPartOldRefiners_{resourcesManager_};
        RefinerPool<rm_t, LGRefT> lvlGhostPartNewRefiners_{resourcesManager_};
        RefOp_ptr levelGhostParticlesOldOp_{std::make_shared<CoarseToFineRefineOpOld>()};
        RefOp_ptr levelGhostParticlesNewOp_{std::make_shared<CoarseToFineRefineOpNew>()};

        // per level and patch, the level ghost particles the patch deposits
        std::map<int, std::map<SAMRAI::hier::GlobalId,
                               core::LevelGhostOwnership<GridLayoutT::dimension>>>
            levelGhostOwnership_;

        // per refined level and patch, the same-level boxes near the patch: an open face draws
        // its reservoir in front of the ghost cells no same-level neighbour covers
        std::map<int, std::map<SAMRAI::hier::GlobalId,
                               std::vector<core::Box<int, GridLayoutT::dimension>>>>
            sameLevelNeighbourBoxes_;


        //! to grab particle leaving neighboring patches and inject into domain
        DomainGhostPartRefinerPool domainGhostPartRefiners_{resourcesManager_};

        SynchronizerPool<rm_t> chargeDensitySynchronizers_{resourcesManager_};
        SynchronizerPool<rm_t> ionChargeFluxSynchronizers_{resourcesManager_};
        SynchronizerPool<rm_t> electroSynchronizers_{resourcesManager_};


        // built in the ctor body (makeRefineOperators_) from the composite runtime kernels.
        RefOp_ptr fieldRefineOp_;


        RefOp_ptr BInitRefineOp_;
        RefOp_ptr BRefineOp_;
        RefOp_ptr EfieldRefineOp_;
        std::shared_ptr<FieldFillPattern_t> nonOverwriteInteriorFieldFillPattern
            = std::make_shared<FieldFillPattern<dimension>>(); // stateless (mostly)

        std::shared_ptr<TensorFieldFillPattern_t> nonOverwriteInteriorTFfillPattern
            = std::make_shared<TensorFieldFillPattern<dimension /*, rank=1*/>>();

        std::shared_ptr<TensorFieldFillPattern<dimension, 1, /*overwrite_interior=*/true>>
            overwriteInteriorTFfillPattern
            = std::make_shared<TensorFieldFillPattern<dimension, 1, /*overwrite_interior=*/true>>();

        std::shared_ptr<TimeInterpolateOperator> vecFieldTimeOp_{
            std::make_shared<VecFieldTimeInterp>()};

        using CoarsenOperator_ptr = std::shared_ptr<SAMRAI::hier::CoarsenOperator>;

        CoarsenOperator_ptr fieldMomentsCoarseningOp_{std::make_shared<MomentsFieldCoarsenOp>()};
        CoarsenOperator_ptr vecFieldMomentsCoarseningOp_{
            std::make_shared<MomentsVecFieldCoarsenOp>()};
        CoarsenOperator_ptr electricFieldCoarseningOp_{std::make_shared<ElectricFieldCoarsenOp>()};

        using MagneticRefinePatchStrategyT
            = MagneticRefinePatchStrategy<VectorFieldDataT, BoundaryManagerT>;
        using MagneticRefinePatchStrategyList
            = std::vector<std::shared_ptr<MagneticRefinePatchStrategyT>>;

        using VectorFieldRefinePatchStrategyT
            = FieldRefinePatchStrategy<VectorFieldDataT, BoundaryManagerT>;
        using VectorFieldRefinePatchStrategyList
            = std::vector<std::shared_ptr<VectorFieldRefinePatchStrategyT>>;

        MagneticRefinePatchStrategyT magneticRefinePatchStrategy_{*boundaryManager_};

        MagneticRefinePatchStrategyList magPatchStrats_;
        VectorFieldRefinePatchStrategyList elecPatchStrats_;
        VectorFieldRefinePatchStrategyList elecInitPatchStrats_;

        using ParticleBoundaryPatchStrategyT
            = ParticleBoundaryPatchStrategy<GridLayoutT, GridT, BoundaryManagerT>;
        using ParticleBoundaryPatchStrategyList
            = std::vector<std::shared_ptr<ParticleBoundaryPatchStrategyT>>;
        ParticleBoundaryPatchStrategyList partBoundaryStrats_; //!< one per ion population
    };


} // namespace amr

} // namespace PHARE

#endif
