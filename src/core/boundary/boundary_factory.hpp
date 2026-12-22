#ifndef PHARE_CORE_BOUNDARY_BOUNDARY_FACTORY
#define PHARE_CORE_BOUNDARY_BOUNDARY_FACTORY

#include "core/boundary/boundary.hpp"
#include "core/boundary/boundary_defs.hpp"
#include "core/data/field/field_traits.hpp"
#include "core/models/quantities/hybrid_quantities.hpp"
#include "core/models/quantities/mhd_quantities.hpp"
#include "core/numerics/boundary_condition/face_profile.hpp"
#include "core/numerics/hybrid_inflow/hybrid_inflow_wind.hpp"
#include "core/numerics/primite_conservative_converter/to_conservative_converter.hpp"

#include "initializer/data_provider.hpp"
#include "initializer/dict_utils.hpp"

#include <algorithm>
#include <array>
#include <concepts>
#include <memory>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

namespace PHARE::core
{

template<typename T>
concept IsMHDQuantity = std::same_as<T, MHDQuantity>;

template<typename T>
concept IsHybridQuantity = std::same_as<T, HybridQuantity>;

/**
 * @brief Contains all the recipes to create a boundary object according to the desired
 * type of physical boundary (reflective, open, ...). It extracts all the necessary data from
 * the input data dict associated to the boundary (value of physical quantities on the boundary for
 * an Inflow condition for instance), and create the right boundary conditions associated to each
 * physical quantity that requires one.
 *
 * @tparam GridLayoutT The type for the grid layout.
 */
template<typename GridLayoutT, IsField FieldT, typename ParticleArrayT = void>
class BoundaryFactory
{
public:
    using physical_quantity_type    = decltype(GridLayoutT::options.field_options)::Quantity;
    using field_type                = FieldT;
    using boundary_type             = Boundary<GridLayoutT, FieldT, ParticleArrayT>;
    using boundary_ptr_type         = std::unique_ptr<boundary_type>;
    using scalar_quantity_list_type = std::vector<typename physical_quantity_type::Scalar>;
    using vector_quantity_list_type = std::vector<typename physical_quantity_type::Vector>;

    static constexpr std::size_t dimension = GridLayoutT::dimension;

    BoundaryFactory() = delete;

    /**
     * @brief Create a boundary with the type indicated in the input dict, and register to it all
     * corresponding field boundary conditions.
     *
     * @param location The location of the boundary.
     * @param dict Input dictionnary related to the boundary.
     * @param scalars Scalar quantities for which it is necessary to register a field boundary
     *                condition.
     * @param vectors Vector quantities for which it is necessary to register a field boundary
     *                condition.
     * @param gamma Heat capacity ratio, used to compute the inflow total energy.
     * @param populations The ion populations for which it is necessary to register a particle
     *                    boundary condition.
     *
     * @return A unique pointer to the created @c Boundary object.
     */
    static boundary_ptr_type create(BoundaryLocation location, initializer::PHAREDict const& dict,
                                    scalar_quantity_list_type const& scalars,
                                    vector_quantity_list_type const& vectors,
                                    double const gamma                              = 0.0,
                                    std::vector<ParticleBoundaryInfo> const& populations = {})
    {
        BoundaryType const type = cppdict::get_value(dict, "type", BoundaryType::None);
        _model_menu_type const quantities{scalars, vectors, populations};

        // initialize the boundary
        boundary_ptr_type boundary = std::make_unique<boundary_type>(type, location);

        // register the right boundary condition per physical quantity following the boundary type
        switch (type)
        {
            case BoundaryType::None: register_none_conditions_(boundary, quantities); break;
            case BoundaryType::Reflective:
                register_reflective_conditions_(boundary, quantities);
                break;
            case BoundaryType::SuperMagnetofastInflow:
                register_inflow_conditions_(boundary, dict, quantities, gamma);
                break;
            case BoundaryType::Open: register_open_conditions_(boundary, quantities); break;
            case BoundaryType::SuperMagnetofastHybridInflow:
                register_super_magnetofast_hybrid_inflow_conditions_(boundary, dict, quantities);
                break;
            default: throw std::runtime_error("Boundary type not implemented.");
        }
        return boundary;
    }

private:
    /** @brief Utility struct to group scalar and vector quantities together */
    struct _model_menu_type
    {
        scalar_quantity_list_type const& scalars;
        vector_quantity_list_type const& vectors;
        std::vector<ParticleBoundaryInfo> const& populations;
    };


    /** @brief Register no-op (None) conditions so a "none" boundary leaves ghosts untouched
     * rather than falling through to another type or throwing "condition not found". */
    static void register_none_conditions_(boundary_ptr_type& boundary,
                                          _model_menu_type const& quantities)
    {
        for (auto const quantity : quantities.scalars)
            boundary->template registerFieldCondition<FieldBoundaryConditionType::None>(quantity);
        for (auto const quantity : quantities.vectors)
            boundary->template registerFieldCondition<FieldBoundaryConditionType::None>(quantity);
        if constexpr (!std::is_void_v<ParticleArrayT>)
        {
            for (auto const& pop : quantities.populations)
                boundary->template registerParticleCondition<ParticleBoundaryConditionType::None>(
                    pop.name);
        }
    }

    /** @brief Register boundary conditions to make a reflective boundary */
    static void register_reflective_conditions_(boundary_ptr_type& boundary,
                                                _model_menu_type const& quantities)
    {
        if constexpr (IsHybridQuantity<physical_quantity_type>)
        {
            // B and E follow a perfect conductor, as in MHD. No ion crosses the face.
            register_hybrid_fields_<FieldBoundaryConditionType::DivergenceFreeTransverseNeumann,
                                    FieldBoundaryConditionType::AntiSymmetric,
                                    FieldBoundaryConditionType::Symmetric>(boundary, quantities);
            register_particles_<ParticleBoundaryConditionType::Reflective>(boundary, quantities);
        }
        else if constexpr (!IsMHDQuantity<physical_quantity_type>)
            throw std::runtime_error(
                "Reflective boundary type is only supported by the MHD and hybrid models.");
        else
        {
            for (auto const quantity : quantities.scalars)
            {
                boundary->template registerFieldCondition<FieldBoundaryConditionType::Neumann>(
                    quantity);
            }
            for (auto const quantity : quantities.vectors)
            {
                switch (quantity)
                {
                    case (physical_quantity_type::Vector::B):
                        // Fill outside-domain B ghosts with a divergence-free transverse Neumann
                        // extrapolation of the interior field.
                        boundary->template registerFieldCondition<
                            FieldBoundaryConditionType::DivergenceFreeTransverseNeumann>(quantity);
                        break;
                    case (physical_quantity_type::Vector::E):
                        boundary->template registerFieldCondition<
                            FieldBoundaryConditionType::AntiSymmetric>(quantity);
                        break;
                    case (physical_quantity_type::Vector::rhoV):
                        boundary->template registerFieldCondition<
                            FieldBoundaryConditionType::Symmetric>(quantity);
                        break;
                    default:
                        boundary->template registerFieldCondition<FieldBoundaryConditionType::None>(
                            quantity);
                        break;
                }
            }
        }
    }

    /** @brief Register boundary conditions to make an open boundary */
    static void register_open_conditions_(boundary_ptr_type& boundary,
                                          _model_menu_type const& quantities)
    {
        if constexpr (IsHybridQuantity<physical_quantity_type>)
        {
            // Zero-gradient B and E. Particles: outflow, the updater erases those that cross the
            // face, nothing is kept beyond it.
            register_hybrid_fields_<FieldBoundaryConditionType::DivergenceFreeTransverseNeumann,
                                    FieldBoundaryConditionType::Neumann,
                                    FieldBoundaryConditionType::Neumann>(boundary, quantities);
            register_particles_<ParticleBoundaryConditionType::Outflow>(boundary, quantities);
        }
        else if constexpr (!IsMHDQuantity<physical_quantity_type>)
            throw std::runtime_error(
                "Open boundary type is only supported by the MHD and hybrid models.");
        else
        {
            for (auto const quantity : quantities.scalars)
            {
                switch (quantity)
                {
                    case (physical_quantity_type::Scalar::rho):
                    case (physical_quantity_type::Scalar::Etot):
                        boundary
                            ->template registerFieldCondition<FieldBoundaryConditionType::Neumann>(
                                quantity);
                        break;
                    default:
                        boundary->template registerFieldCondition<FieldBoundaryConditionType::None>(
                            quantity);
                }
            }
            for (auto const quantity : quantities.vectors)
            {
                switch (quantity)
                {
                    case (physical_quantity_type::Vector::rhoV):
                        boundary
                            ->template registerFieldCondition<FieldBoundaryConditionType::Neumann>(
                                quantity);
                        break;
                    case (physical_quantity_type::Vector::B):
                        boundary->template registerFieldCondition<
                            FieldBoundaryConditionType::DivergenceFreeTransverseNeumann>(quantity);
                        break;
                    default:
                        boundary->template registerFieldCondition<FieldBoundaryConditionType::None>(
                            quantity);
                        break;
                }
            }
        }
    }

    /** @brief Register boundary conditions to make a super-magnetofast inflow boundary.
     *
     *  Density, momentum and total energy are imposed, the latter being computed from the
     *  prescribed inflow state (density, velocity, B, pressure). The magnetic field is imposed
     *  through the motional electric field E = -v x B on the boundary, and its ghosts are filled
     *  with the inflow B by a divergence-free transverse Dirichlet condition.
     */
    static void register_inflow_conditions_(boundary_ptr_type& boundary,
                                            initializer::PHAREDict const& data,
                                            _model_menu_type const& quantities, double const gamma)
    {
        if constexpr (!IsMHDQuantity<physical_quantity_type>)
            throw std::runtime_error(
                "SuperMagnetofastInflow boundary type is only supported by the MHD model.");
        else
        {
            if (!(gamma > 1.0))
                throw std::runtime_error(
                    "BoundaryFactory: a heat capacity ratio > 1 is required for "
                    "SuperMagnetofastInflow boundaries, got "
                    + std::to_string(gamma) + ".");

            if (!data.contains("B"))
                throw std::runtime_error(
                    "BoundaryFactory: SuperMagnetofastInflow requires the magnetic field 'B'.");

            auto const rho  = data["density"].template to<double>();
            auto const P    = data["pressure"].template to<double>();
            auto const v    = initializer::parseDimXYZType<double, 3>(data, "velocity");
            auto const B    = initializer::parseDimXYZType<double, 3>(data, "B");
            auto const Etot = eosPToEtot(gamma, rho, v[0], v[1], v[2], B[0], B[1], B[2], P);

            for (auto const quantity : quantities.scalars)
            {
                switch (quantity)
                {
                    case (physical_quantity_type::Scalar::rho):
                        boundary->template registerFieldCondition<
                            FieldBoundaryConditionType::Dirichlet>(
                            quantity, rho, DirichletExtrapolation::Constant);
                        break;
                    case (physical_quantity_type::Scalar::Etot):
                        boundary->template registerFieldCondition<
                            FieldBoundaryConditionType::Dirichlet>(
                            quantity, Etot, DirichletExtrapolation::Constant);
                        break;
                    default:
                        boundary->template registerFieldCondition<FieldBoundaryConditionType::None>(
                            quantity);
                        break;
                }
            }

            for (auto const quantity : quantities.vectors)
            {
                switch (quantity)
                {
                    case (physical_quantity_type::Vector::rhoV):
                        boundary->template registerFieldCondition<
                            FieldBoundaryConditionType::Dirichlet>(
                            quantity, vToRhoV(rho, v), DirichletExtrapolation::Constant);
                        break;
                    case (physical_quantity_type::Vector::B):
                        boundary->template registerFieldCondition<
                            FieldBoundaryConditionType::DivergenceFreeTransverseDirichlet>(
                            quantity, B, DirichletExtrapolation::Constant);
                        break;
                    case (physical_quantity_type::Vector::E):
                        boundary->template registerFieldCondition<
                            FieldBoundaryConditionType::Dirichlet>(
                            quantity,
                            std::array<double, 3>{v[2] * B[1] - v[1] * B[2],
                                                  v[0] * B[2] - v[2] * B[0],
                                                  v[1] * B[0] - v[0] * B[1]},
                            DirichletExtrapolation::Constant);
                        break;
                    default:
                        boundary->template registerFieldCondition<FieldBoundaryConditionType::None>(
                            quantity);
                        break;
                }
            }
        }
    }

    /** @brief Register boundary conditions to make a super-magnetofast hybrid inflow boundary.
     *
     *  Super-magnetofast: the field conditions are those of SuperMagnetofastInflow (MHD), right
     *  only while the wind is faster than the fast wave. With a slower wind, B piles up against
     *  the fixed ghost B. Only these field conditions depend on that: the particles
     *  (register_hybrid_inflow_particles_) do not, and a sub-fast type would reuse them.
     *
     *  The magnetic field is imposed through the motional electric field E = -v x B on the
     *  boundary, and its ghosts are filled with the inflow B by a divergence-free transverse
     *  Dirichlet condition. B belongs to the face; v is the charge-weighted velocity of the
     *  wind (windChargeVelocity), so that E matches Ohm's law on the other side of the face.
     *  With an external field B0, the face's B is the evolved part of the wind's field, as in the
     *  ghosts, and E takes the total one.
     *
     *  Particles, population by population:
     *
     *      listed in data["populations"]   ->  Inflow, with its own density, velocity, vth
     *      not listed                      ->  Outflow: its particles leave freely
     *
     *  The wind is usually made of a few populations only (protons, alphas). The others must
     *  not be drawn at this face, but their particles may still leave through it.
     *  The ion moments are not imposed: the particles give them on the domain nodes, and the ghost
     *  nodes take the values inside (zero gradient).
     */
    static void
    register_super_magnetofast_hybrid_inflow_conditions_(boundary_ptr_type& boundary,
                                                         initializer::PHAREDict const& data,
                                                         _model_menu_type const& quantities)
    {
        if constexpr (!IsHybridQuantity<physical_quantity_type>)
            throw std::runtime_error("SuperMagnetofastHybridInflow boundary type is only supported "
                                     "by the hybrid model.");
        else
        {
            for (auto const key : {"B", "populations"})
                if (!data.contains(key))
                    throw std::runtime_error(
                        std::string{"BoundaryFactory: SuperMagnetofastHybridInflow requires '"}
                        + key + "'.");

            // first: windChargeVelocity skips an unknown name, and with a typo as the only wind
            // population it would only say "no positive charge density", without the name
            refuse_unknown_wind_populations_(data["populations"], quantities);

            auto const Vq
                = windChargeVelocity<dimension>(data["populations"], quantities.populations);
            auto const B = face_B_(data);

            register_charge_density_(boundary, quantities);
            for (auto const quantity : quantities.vectors)
            {
                switch (quantity)
                {
                    case (physical_quantity_type::Vector::B):
                        boundary->template registerFieldCondition<
                            FieldBoundaryConditionType::DivergenceFreeTransverseDirichlet>(
                            quantity, B, DirichletExtrapolation::Constant);
                        break;
                    case (physical_quantity_type::Vector::E):
                        boundary->template registerFieldCondition<
                            FieldBoundaryConditionType::Dirichlet>(
                            quantity, motionalElectricField(Vq, totalFaceField(B, data)),
                            DirichletExtrapolation::Constant);
                        break;
                    case (physical_quantity_type::Vector::J):
                        boundary
                            ->template registerFieldCondition<FieldBoundaryConditionType::Neumann>(
                                quantity);
                        break;
                    default:
                        boundary->template registerFieldCondition<FieldBoundaryConditionType::None>(
                            quantity);
                        break;
                }
            }
            register_hybrid_inflow_particles_(boundary, data["populations"], quantities);
        }
    }

    //! the "B" of a hybrid inflow face, each component a number or a function (FaceProfile)
    static std::array<FaceProfile<dimension>, 3> face_B_(initializer::PHAREDict const& data)
    {
        return faceProfiles<dimension>(data, "B");
    }

    /** @brief A typo in a wind population name would silently give no wind: refuse it, naming
     *  it. pyphare refuses it first (boundary.check_wind_populations_exist); this is the safety
     *  net for a dict written by hand. */
    static void refuse_unknown_wind_populations_(initializer::PHAREDict const& windPopulations,
                                                 _model_menu_type const& quantities)
    {
        auto const& pops = quantities.populations;
        for (auto const& [name, _] : windPopulations)
            if (std::none_of(pops.begin(), pops.end(),
                             [&](auto const& pop) { return pop.name == name; }))
                throw std::runtime_error(
                    "BoundaryFactory: SuperMagnetofastHybridInflow lists population '" + name
                    + "', which the model does not have.");
    }

    /** @brief Particle conditions of a hybrid inflow face: Inflow for the populations of the
     *  wind, Outflow for the others. See register_super_magnetofast_hybrid_inflow_conditions_. */
    static void register_hybrid_inflow_particles_(boundary_ptr_type& boundary,
                                                  initializer::PHAREDict const& windPopulations,
                                                  _model_menu_type const& quantities)
    {
        if constexpr (!std::is_void_v<ParticleArrayT>)
        {
            // the wind names were checked by
            // register_super_magnetofast_hybrid_inflow_conditions_, which calls this
            auto const& pops = quantities.populations;

            for (auto const& pop : pops)
            {
                if (windPopulations.contains(pop.name))
                {
                    auto const& wind   = windPopulations[pop.name];
                    auto const density = faceProfile<dimension>(wind["density"]);
                    auto const v       = faceProfiles<dimension>(wind, "velocity");
                    auto const vth     = faceProfiles<dimension>(wind, "vth");
                    boundary
                        ->template registerParticleCondition<ParticleBoundaryConditionType::Inflow>(
                            pop.name, density, v, vth, pop);
                }
                else
                    boundary->template registerParticleCondition<
                        ParticleBoundaryConditionType::Outflow>(pop.name);
            }
        }
    }

    /** @brief Hybrid fields of a face: B gets @p BType, E gets @p EType. Ohm's law reads the ion
     *  charge density and the ion current (centred as J, see Ions::chargeFluxE) one node beyond the
     *  face, where few or no particles are deposited: the current gets @p IonCurrentType, the
     *  density a zero gradient. */
    template<FieldBoundaryConditionType BType, FieldBoundaryConditionType EType,
             FieldBoundaryConditionType IonCurrentType>
    static void register_hybrid_fields_(boundary_ptr_type& boundary,
                                        _model_menu_type const& quantities)
    {
        register_charge_density_(boundary, quantities);
        for (auto const quantity : quantities.vectors)
        {
            if (quantity == physical_quantity_type::Vector::B)
                boundary->template registerFieldCondition<BType>(quantity);
            else if (quantity == physical_quantity_type::Vector::E)
                boundary->template registerFieldCondition<EType>(quantity);
            else if (quantity == physical_quantity_type::Vector::J)
                boundary->template registerFieldCondition<IonCurrentType>(quantity);
            else
                boundary->template registerFieldCondition<FieldBoundaryConditionType::None>(
                    quantity);
        }
    }

    /** @brief The ion charge density, the only scalar of the hybrid model, has a zero gradient at
     *  all the faces. */
    static void register_charge_density_(boundary_ptr_type& boundary,
                                         _model_menu_type const& quantities)
    {
        for (auto const quantity : quantities.scalars)
            boundary->template registerFieldCondition<FieldBoundaryConditionType::Neumann>(
                quantity);
    }

    /** @brief Register the particle condition @p type, built from @p args, for every population.
     *  Does nothing when the boundary has no particle array type. */
    template<ParticleBoundaryConditionType type, typename... Args>
    static void register_particles_(boundary_ptr_type& boundary,
                                    _model_menu_type const& quantities, Args const&... args)
    {
        if constexpr (!std::is_void_v<ParticleArrayT>)
        {
            for (auto const& pop : quantities.populations)
                boundary->template registerParticleCondition<type>(pop.name, args...);
        }
    }
};

} // namespace PHARE::core

#endif // PHARE_CORE_BOUNDARY_BOUNDARY_FACTORY
