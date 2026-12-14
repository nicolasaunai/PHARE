#ifndef PHARE_CORE_BOUNDARY_BOUNDARY_FACTORY
#define PHARE_CORE_BOUNDARY_BOUNDARY_FACTORY

#include "core/boundary/boundary.hpp"
#include "core/boundary/boundary_defs.hpp"
#include "core/data/field/field_traits.hpp"
#include "core/models/quantities/hybrid_quantities.hpp"
#include "core/models/quantities/mhd_quantities.hpp"
#include "core/numerics/boundary_condition/face_profile.hpp"
#include "core/numerics/boundary_condition/open_face_state.hpp"
#include "core/numerics/boundary_condition/ramp.hpp"
#include "core/numerics/hybrid_inflow/hybrid_inflow_wind.hpp"
#include "core/numerics/primite_conservative_converter/to_conservative_converter.hpp"

#include "initializer/data_provider.hpp"
#include "initializer/dict_utils.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <limits>
#include <memory>
#include <sstream>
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
    using open_face_state_type      = boundary_type::open_face_state_type;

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
            case BoundaryType::Open: register_open_conditions_(boundary, dict, quantities); break;
            case BoundaryType::SuperMagnetofastHybridInflow:
                register_super_magnetofast_hybrid_inflow_conditions_(boundary, dict, quantities);
                break;
            case BoundaryType::DaughtonOpen:
                register_daughton_open_conditions_(boundary, dict, quantities);
                break;
            case BoundaryType::PrescribedHybridFace:
                register_prescribed_hybrid_face_conditions_(boundary, dict, quantities,
                                                            fields_fixed_by_(dict));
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

    /** @brief Which fields a hybrid inflow face imposes: true = the given value (B, or
     *  E = -V_q x B), false = zero gradient, as an open face. */
    struct _fixed_fields_type
    {
        bool B;
        bool E;
    };

    static _fixed_fields_type fields_fixed_by_(initializer::PHAREDict const& dict)
    {
        return {.B = cppdict::get_value(dict, "fixed_B", false),
                .E = cppdict::get_value(dict, "fixed_E", false)};
    }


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
            // B and E follow a perfect conductor, as in MHD. The ion moments are not read in the
            // physical ghost cells: the particles give their values on the domain nodes.
            register_hybrid_fields_<FieldBoundaryConditionType::DivergenceFreeTransverseNeumann,
                                    FieldBoundaryConditionType::AntiSymmetric>(boundary,
                                                                               quantities);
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
                                          initializer::PHAREDict const& data,
                                          _model_menu_type const& quantities)
    {
        if constexpr (IsHybridQuantity<physical_quantity_type>)
            register_hybrid_open_face_(boundary, data, quantities);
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

    /** @brief Register boundary conditions to make a hybrid open face (IMPL_SPEC_v1 section
     *  2.4): ONE ghost state, fitted by the messenger at each step, shared by the particle
     *  conditions of all the populations of the face.
     *
     *      B            ->  DivergenceFreeTransverseNeumann: plain mirror, no state (see
     *                       FieldBoundaryConditionDivergenceFreeTransverseNeumann): the wave
     *                       comes in with the particles, its B forms inside from E_t
     *      E            ->  OpenFaceE: ghosts take the face value of E_t, E_n is mirrored
     *      each pop     ->  Open with the state: particles leave, a reservoir drawn from the
     *                       ghost state comes in
     *      scalars      ->  None (the particles give the moments)
     *
     *  Options, from the dict (defaults in brackets): "stiffness" [0, the mirror],
     *  "total_pressure" [0, required > 0 when stiffness > 0], "max_amplitude" [0.2],
     *  "wave_memory" [0, the face holds its total pressure at once].
     */
    static void register_hybrid_open_face_(boundary_ptr_type& boundary,
                                           initializer::PHAREDict const& data,
                                           _model_menu_type const& quantities)
    {
        // the state needs the side of its face too: the incoming wave shifts the normal velocity
        // toward the box
        auto const state = std::make_shared<open_face_state_type>(open_face_options_(data),
                                                                  boundary->getLocation());
        boundary->setOpenFaceState(state);

        register_scalars_none_(boundary, quantities);
        for (auto const quantity : quantities.vectors)
        {
            if (quantity == physical_quantity_type::Vector::B)
                boundary->template registerFieldCondition<
                    FieldBoundaryConditionType::DivergenceFreeTransverseNeumann>(quantity);
            else if (quantity == physical_quantity_type::Vector::E)
                boundary->template registerFieldCondition<FieldBoundaryConditionType::OpenFaceE>(
                    quantity);
            else
                boundary->template registerFieldCondition<FieldBoundaryConditionType::None>(
                    quantity);
        }
        register_open_face_particles_(boundary, quantities, state);
    }

    /** @brief One Open condition per population, sharing @p state. The index given to each is
     *  its place among the populations, which is the ions' order (HybridModel builds them so):
     *  the order in which the messenger fits the state (domainParticlesOnSetPatch_). */
    static void register_open_face_particles_(boundary_ptr_type& boundary,
                                              _model_menu_type const& quantities,
                                              std::shared_ptr<open_face_state_type> const& state)
    {
        if constexpr (!std::is_void_v<ParticleArrayT>)
        {
            auto const& pops = quantities.populations;
            for (std::size_t populationIndex = 0; populationIndex < pops.size(); ++populationIndex)
            {
                auto const& pop = pops[populationIndex];
                boundary->template registerParticleCondition<ParticleBoundaryConditionType::Open>(
                    pop.name, pop, state, populationIndex);
            }
        }
    }

    static OpenFaceOptions open_face_options_(initializer::PHAREDict const& data)
    {
        OpenFaceOptions const options{
            .stiffness        = cppdict::get_value(data, "stiffness", 0.),
            .totalPressureRef = cppdict::get_value(data, "total_pressure", 0.),
            .maxAmplitude     = cppdict::get_value(data, "max_amplitude", 0.2),
            .waveMemory       = cppdict::get_value(data, "wave_memory", 0.),
            .insideBandOffset = cppdict::get_value(data, "reference_inside", 0)};
        refuse_meaningless_open_face_options_(options);
        return options;
    }

    /** @brief pyphare refuses these too, but a dict written by hand reaches this point
     *  directly: a negative stiffness pushes the box away from the reference, an amplitude of 1
     *  or more gives a negative ghost density, and a NaN reaches every ghost of the face. */
    static void refuse_meaningless_open_face_options_(OpenFaceOptions const& options)
    {
        auto const refuse = [](std::string const& what, double const value) {
            std::ostringstream message;
            message << "BoundaryFactory: open face: " << what << ", got " << value << ".";
            throw std::runtime_error(message.str());
        };
        auto const isFiniteAndNotNegative
            = [](double const value) { return std::isfinite(value) and value >= 0.; };
        auto const isStrictlyBetweenZeroAndOne
            = [](double const value) { return value > 0. and value < 1.; }; // false for a NaN

        if (!isFiniteAndNotNegative(options.stiffness))
            refuse("'stiffness' must be a finite number >= 0", options.stiffness);
        if (!std::isfinite(options.totalPressureRef))
            refuse("'total_pressure' must be finite", options.totalPressureRef);
        if (!isStrictlyBetweenZeroAndOne(options.maxAmplitude))
            refuse("'max_amplitude' must be > 0 and < 1", options.maxAmplitude);
        if (!isFiniteAndNotNegative(options.waveMemory))
            refuse("'wave_memory' must be a finite number >= 0", options.waveMemory);

        if (options.insideBandOffset < 0)
            refuse("'reference_inside' must be a number of cells >= 0", options.insideBandOffset);
        if (options.readsItsReferenceInside() and options.remembersTheWaves())
            refuse("'wave_memory' > 0 is for a face that remembers its references "
                   "('reference_inside' = 0), not for one that reads them inside the box",
                   options.waveMemory);

        if (options.pullsTowardsAReference() and !(options.totalPressureRef > 0.))
            refuse("'stiffness' > 0 pulls the face towards 'total_pressure', which must then be "
                   "given and > 0",
                   options.totalPressureRef);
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
     *
     *  Particles, population by population:
     *
     *      listed in data["populations"]   ->  Inflow, with its own density, velocity, vth
     *      not listed                      ->  Open: its particles leave freely
     *
     *  The wind is usually made of a few populations only (protons, alphas). The others must
     *  not be drawn at this face, but their particles may still leave through it.
     *  The ion moments are not imposed: the particles give them.
     */
    static void
    register_super_magnetofast_hybrid_inflow_conditions_(boundary_ptr_type& boundary,
                                                         initializer::PHAREDict const& data,
                                                         _model_menu_type const& quantities)
    {
        // a ramp starts a driven face; this wind is imposed from the start (pyphare refuses the
        // key too, this is the safety net for a dict written by hand)
        if (ramp_of_(data).ramps())
            throw std::runtime_error("BoundaryFactory: a super-magnetofast hybrid inflow face "
                                     "takes no 'ramp_time'.");
        register_prescribed_hybrid_face_conditions_(boundary, data, quantities,
                                                    {.B = true, .E = true});
    }

    /** @brief Register boundary conditions to make a prescribed hybrid face: the particles of
     *  the super-magnetofast hybrid inflow (register_hybrid_inflow_particles_), and each of B and
     *  E either imposed as there, or zero gradient as on a hybrid open face:
     *
     *      fixed.B   B -> DivergenceFreeTransverseDirichlet with data["B"]
     *      else      B -> DivergenceFreeTransverseNeumann
     *      fixed.E   E -> Dirichlet, E = -V_q x B (V_q: windChargeVelocity)
     *      else      E -> Neumann
     *
     *  Both fixed: the super-magnetofast hybrid inflow. Neither: a known plasma comes in (or
     *  goes out, pyphare lets the wind point out for this type) through mirror fields, and
     *  data["B"] is not needed. Fixed E only: a driven face, E_t is the drive and B_t floats.
     *
     *  The plasma (the density, velocity and vth of each population) and data["B"] are numbers,
     *  or user functions of the position and the time (FaceProfile): the particles are drawn
     *  from the plasma at their cell and time, B and E = -V_q x B are imposed node by node.
     *
     *  data["ramp_time"] (default 0, none): the drive rises smoothly from 0 (Ramp): the imposed
     *  E and the bulk velocity of the drawn particles are both factor(t) x their value, so they
     *  stay consistent. B, the densities and the thermal velocities are not ramped.
     */
    static void register_prescribed_hybrid_face_conditions_(boundary_ptr_type& boundary,
                                                            initializer::PHAREDict const& data,
                                                            _model_menu_type const& quantities,
                                                            _fixed_fields_type const fixed)
    {
        if constexpr (!IsHybridQuantity<physical_quantity_type>)
            throw std::runtime_error("Hybrid inflow boundary types are only supported by the "
                                     "hybrid model.");
        else
        {
            if (!data.contains("populations"))
                throw std::runtime_error(
                    "BoundaryFactory: a hybrid inflow face requires 'populations'.");
            // E = -V_q x B reads B too; with neither field fixed, B is not used
            bool const fieldsReadTheFaceB = fixed.B or fixed.E;
            if (fieldsReadTheFaceB and !data.contains("B"))
                throw std::runtime_error("BoundaryFactory: a hybrid inflow face with a fixed B or "
                                         "E requires 'B'.");

            // first: windChargeVelocity skips an unknown name, and with a typo as the only wind
            // population it would only say "no positive charge density", without the name
            refuse_unknown_wind_populations_(data["populations"], quantities);

            auto const Vq
                = windChargeVelocity<dimension>(data["populations"], quantities.populations);
            auto const ramp = ramp_of_(data);

            register_scalars_none_(boundary, quantities);
            for (auto const quantity : quantities.vectors)
            {
                switch (quantity)
                {
                    case (physical_quantity_type::Vector::B):
                        if (fixed.B)
                            boundary->template registerFieldCondition<
                                FieldBoundaryConditionType::DivergenceFreeTransverseDirichlet>(
                                quantity, face_B_(data), DirichletExtrapolation::Constant);
                        else
                            boundary->template registerFieldCondition<
                                FieldBoundaryConditionType::DivergenceFreeTransverseNeumann>(
                                quantity);
                        break;
                    case (physical_quantity_type::Vector::E):
                        if (fixed.E)
                            boundary->template registerFieldCondition<
                                FieldBoundaryConditionType::Dirichlet>(
                                quantity, motionalElectricField(Vq, face_B_(data)),
                                DirichletExtrapolation::Constant, ramp);
                        else
                            boundary->template registerFieldCondition<
                                FieldBoundaryConditionType::Neumann>(quantity);
                        break;
                    default:
                        boundary->template registerFieldCondition<FieldBoundaryConditionType::None>(
                            quantity);
                        break;
                }
            }
            register_hybrid_inflow_particles_(boundary, data["populations"], quantities, ramp);
        }
    }

    //! the ramp of a driven face, data["ramp_time"]; pyphare refuses a bad one too, but a dict
    //! written by hand reaches this point directly, and a NaN duration would mean no ramp
    static Ramp ramp_of_(initializer::PHAREDict const& data)
    {
        Ramp const ramp{.duration = cppdict::get_value(data, "ramp_time", 0.)};
        if (!std::isfinite(ramp.duration) or ramp.duration < 0.)
        {
            std::ostringstream message;
            message << "BoundaryFactory: 'ramp_time' must be a finite number >= 0, got "
                    << ramp.duration << ".";
            throw std::runtime_error(message.str());
        }
        return ramp;
    }

    //! the "B" of a hybrid inflow face: present when a field reads it (checked by the caller)
    static std::array<FaceProfile<dimension>, 3> face_B_(initializer::PHAREDict const& data)
    {
        return faceProfiles<dimension>(data, "B");
    }

    /** @brief Register boundary conditions to make a hybrid open face with the Daughton
     *  injection (Daughton, Scudder & Karimabadi 2006, Sec. II.A).
     *
     *  Fields:
     *
     *      no "B"            ->  B divergence-free Neumann (zero gradient, as an open face)
     *      "B" = [Bx,By,Bz]  ->  B divergence-free Dirichlet: the components along the face are
     *                            set, the normal one comes from div B = 0
     *      E                 ->  Neumann (zero gradient)
     *
     *  Particles, population by population:
     *
     *      named in data["populations"] (a list of names)  ->  Daughton: they leave freely, and
     *                                         come in from a Maxwellian fitted inside; filters
     *                                         off by default: "space_filter" (bool) = box9,
     *                                         "time_filter" (bool) with "tau_R" (1/Omega_ci,
     *                                         default 1)
     *      not named                      ->  Open: their particles leave freely
     */
    static void register_daughton_open_conditions_(boundary_ptr_type& boundary,
                                                   initializer::PHAREDict const& data,
                                                   _model_menu_type const& quantities)
    {
        if constexpr (!IsHybridQuantity<physical_quantity_type>)
            throw std::runtime_error("DaughtonOpen boundary type is only supported by the "
                                     "hybrid model.");
        else
        {
            if (!data.contains("populations"))
                throw std::runtime_error("BoundaryFactory: DaughtonOpen requires 'populations'.");
            auto const listed = data["populations"].template to<std::vector<std::string>>();
            for (auto const& name : listed)
                if (std::none_of(quantities.populations.begin(), quantities.populations.end(),
                                 [&](auto const& pop) { return pop.name == name; }))
                    throw std::runtime_error("BoundaryFactory: DaughtonOpen lists population '"
                                             + name + "', which the model does not have.");

            if (data.contains("B"))
            {
                auto const B = initializer::parseDimXYZType<double, 3>(data, "B");
                // "constant": ghost B_t = B (B_t = B in the ghost cells); "linear": ghost B_t =
                // 2 B - mirror (B_t = B on the face itself) (R23, 2026-12-10)
                auto const extrapolation
                    = cppdict::get_value(data, "B_extrapolation", std::string{"constant"});
                if (extrapolation != "constant" and extrapolation != "linear")
                    throw std::runtime_error("BoundaryFactory: DaughtonOpen 'B_extrapolation' must "
                                             "be 'constant' or 'linear', got '"
                                             + extrapolation + "'.");
                register_scalars_none_(boundary, quantities);
                for (auto const quantity : quantities.vectors)
                {
                    if (quantity == physical_quantity_type::Vector::B)
                        boundary->template registerFieldCondition<
                            FieldBoundaryConditionType::DivergenceFreeTransverseDirichlet>(
                            quantity, B,
                            extrapolation == "linear" ? DirichletExtrapolation::Linear
                                                      : DirichletExtrapolation::Constant);
                    else if (quantity == physical_quantity_type::Vector::E)
                        boundary->template registerFieldCondition<
                            FieldBoundaryConditionType::Neumann>(quantity);
                    else
                        boundary->template registerFieldCondition<
                            FieldBoundaryConditionType::None>(quantity);
                }
            }
            else
                register_hybrid_fields_<FieldBoundaryConditionType::DivergenceFreeTransverseNeumann,
                                        FieldBoundaryConditionType::Neumann>(boundary, quantities);

            if constexpr (!std::is_void_v<ParticleArrayT>)
            {
                DaughtonOptions options;
                if (cppdict::get_value(data, "time_filter", false))
                    options.tauR = cppdict::get_value(data, "tau_R", 1.);
                options.spaceFilter = cppdict::get_value(data, "space_filter", options.spaceFilter);

                for (auto const& pop : quantities.populations)
                {
                    if (std::find(listed.begin(), listed.end(), pop.name) != listed.end())
                        boundary->template registerParticleCondition<
                            ParticleBoundaryConditionType::Daughton>(pop.name, pop, options);
                    else
                        boundary->template registerParticleCondition<
                            ParticleBoundaryConditionType::Open>(pop.name);
                }
            }
        }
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
                throw std::runtime_error("BoundaryFactory: a hybrid inflow face lists population '"
                                         + name + "', which the model does not have.");
    }

    /** @brief Particle conditions of a hybrid inflow face: Inflow for the populations of the
     *  wind, their bulk velocity ramped by @p ramp, Open for the others. See
     *  register_super_magnetofast_hybrid_inflow_conditions_. */
    static void register_hybrid_inflow_particles_(boundary_ptr_type& boundary,
                                                  initializer::PHAREDict const& windPopulations,
                                                  _model_menu_type const& quantities,
                                                  Ramp const ramp)
    {
        if constexpr (!std::is_void_v<ParticleArrayT>)
        {
            // the wind names were checked by
            // register_prescribed_hybrid_face_conditions_, which calls this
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
                            pop.name, density, v, vth, pop, ramp);
                }
                else
                    boundary->template registerParticleCondition<
                        ParticleBoundaryConditionType::Open>(pop.name);
            }
        }
    }

    /** @brief Hybrid fields of a face: B gets @p BType, E gets @p EType, the other vectors and
     *  all the scalars get None. */
    template<FieldBoundaryConditionType BType, FieldBoundaryConditionType EType>
    static void register_hybrid_fields_(boundary_ptr_type& boundary,
                                        _model_menu_type const& quantities)
    {
        register_scalars_none_(boundary, quantities);
        for (auto const quantity : quantities.vectors)
        {
            if (quantity == physical_quantity_type::Vector::B)
                boundary->template registerFieldCondition<BType>(quantity);
            else if (quantity == physical_quantity_type::Vector::E)
                boundary->template registerFieldCondition<EType>(quantity);
            else
                boundary->template registerFieldCondition<FieldBoundaryConditionType::None>(
                    quantity);
        }
    }

    /** @brief Register a no-op condition for every scalar quantity. */
    static void register_scalars_none_(boundary_ptr_type& boundary,
                                       _model_menu_type const& quantities)
    {
        for (auto const quantity : quantities.scalars)
            boundary->template registerFieldCondition<FieldBoundaryConditionType::None>(quantity);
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
