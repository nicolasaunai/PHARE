#ifndef PHARE_AMR_SOLVERS_SOLVER_HYBRID_FIELD_EVOLVERS_HPP
#define PHARE_AMR_SOLVERS_SOLVER_HYBRID_FIELD_EVOLVERS_HPP

#include "core/models/total_magnetic_field.hpp"
#include "core/numerics/ohm/ohm.hpp"
#include "solver_field_evolvers.hpp"

namespace PHARE::solver
{

// What Ohm's law reads of the electrons (velocity, pressure term, Hall term when it is limited), on
// all the patches of a level.
// B1: the evolved magnetic field, the electrons take the total one
template<typename Model>
void updateElectrons(typename Model::amr_types::level_t& level, Model& model,
                     typename Model::vecfield_type& B1)
{
    auto& electrons     = model.state.electrons;
    auto& externalField = model.externalFieldManager.state();
    for (auto& patch : model.resourcesManager->enumerate(level, electrons, B1, externalField))
    {
        core::TotalMagneticField const B{externalField, B1};
        electrons.update(amr::layoutFromPatch<typename Model::gridlayout_type>(*patch), *B);
    }
}


template<typename Model>
class OhmLevelTransformer
{
    using GridLayout = Model::gridlayout_type;
    using level_t    = Model::amr_types::level_t;
    using info_type  = core::OhmInfo;
    using core_type  = core::Ohm<GridLayout>;

public:
    explicit OhmLevelTransformer(info_type const& info, level_t& level, Model& model)
        : info_{info}
        , level_{level}
        , model_{model}
    {
    }

    void operator()(GridLayout& layout, auto&&... args) { core_type{info_, layout}(args...); }

    // B1: the evolved magnetic field. Ohm's law takes the total one, B0 + B1; J = curl B1
    void operator()(auto& B1, auto& J, auto& E, auto& electrons)
    {
        auto& rm            = *model_.resourcesManager;
        auto& ions          = model_.state.ions;
        auto& externalField = model_.externalFieldManager.state();
        for (auto& patch : rm.enumerate(level_, electrons, ions, B1, J, E, externalField))
        {
            auto layout = amr::layoutFromPatch<GridLayout>(*patch);
            core::TotalMagneticField const B{externalField, B1};
            // Ohm takes the electron flux n Ve = Ji - J on the E nodes, formed where J and E
            // live (#1577), not Ve on the moment nodes
            (*this)(layout, ions.chargeDensity(), electrons.flux(), electrons.pressureTerm(), *B, J,
                    electrons.driftTerm(), E);
        }
    }

    void operator()(auto& B1, auto& E, auto& electrons)
    {
        (*this)(B1, model_.state.J, E, electrons);
    }

    info_type info_;
    level_t& level_;
    Model& model_;
};

template<typename Model>
OhmLevelTransformer(core::OhmInfo, typename Model::amr_types::level_t&, Model&)
    -> OhmLevelTransformer<Model>;


} // namespace PHARE::solver


#endif /* PHARE_AMR_SOLVERS_SOLVER_HYBRID_FIELD_EVOLVERS_HPP */
