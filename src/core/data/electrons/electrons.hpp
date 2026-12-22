#ifndef PHARE_ELECTRONS_HPP
#define PHARE_ELECTRONS_HPP

#include "core/def.hpp"
#include "core/models/quantities/hybrid_quantities.hpp"
#include "core/data/electrons/density_floor.hpp"
#include "core/data/electrons/hall_limiter.hpp"
#include "core/data/vecfield/vecfield_component.hpp"
#include "core/numerics/pressure_term/pressure_term.hpp"
#include "core/numerics/ion_friction/ion_friction.hpp"
#include "core/utilities/logic.hpp"

#include "initializer/data_provider.hpp"

#include <vector>


namespace PHARE::core
{


template<typename Ions>
class StandardHybridElectronFluxComputer
{
public:
    using VecField   = Ions::vecfield_type;
    using Field      = Ions::field_type;
    using GridLayout = Ions::gridlayout_type;
    using Scalar     = GridLayout::Scalar;

    StandardHybridElectronFluxComputer(Ions& ions, VecField& J,
                                       ElectronDensityFloor const& densityFloor,
                                       LimitedHallTerm<VecField, GridLayout> const& limitedHallTerm)
        : densityFloor_{densityFloor}
        , limitedHallTerm_{limitedHallTerm}
        , ions_{ions}
        , J_{J}
        , Ve_{"StandardHybridElectronFluxComputer_Ve", HybridQuantity::Vector::V}
    {
        // the differential drift term of Ohm's law is zero unless the charges differ: its field
        // exists, and is allocated, only then
        if (IonDrift::hasMixedCharges(ions_))
            driftTerm_.emplace_back("StandardHybridElectronFluxComputer_driftTerm",
                                    HybridQuantity::Vector::V);
    }

    //-------------------------------------------------------------------------
    //                  start the ResourcesUser interface
    //-------------------------------------------------------------------------


    NO_DISCARD bool isUsable() const
    {
        return ions_.isUsable() && J_.isUsable() && Ve_.isUsable() && limitedHallTerm_.isUsable()
               && core::all(driftTerm_, [](auto const& G) { return G.isUsable(); });
    }

    NO_DISCARD bool isSettable() const
    {
        return Ve_.isSettable() && ions_.isSettable() && J_.isSettable()
               && limitedHallTerm_.isSettable()
               && core::all(driftTerm_, [](auto const& G) { return G.isSettable(); });
    }

    NO_DISCARD auto getCompileTimeResourcesViewList() const
    {
        return std::forward_as_tuple(Ve_, ions_, J_, limitedHallTerm_);
    }

    NO_DISCARD auto getCompileTimeResourcesViewList()
    {
        return std::forward_as_tuple(Ve_, ions_, J_, limitedHallTerm_);
    }

    // the drift term field, when there is one
    NO_DISCARD std::vector<VecField>& getRunTimeResourcesViewList() { return driftTerm_; }
    NO_DISCARD std::vector<VecField> const& getRunTimeResourcesViewList() const
    {
        return driftTerm_;
    }

    //-------------------------------------------------------------------------
    //                  ends the ResourcesUser interface
    //-------------------------------------------------------------------------




    NO_DISCARD Field const& density() const { return ions_.chargeDensity(); }

    NO_DISCARD Field& density() { return ions_.chargeDensity(); }


    // with the Hall limiter, this is the F / Ne part only: the current is in the limited Hall term
    NO_DISCARD VecField& velocity() { return Ve_; }


    void computeDensity() {}

    void computeBulkVelocity(GridLayout const& layout)
    {
        auto const& Jx = J_(Component::X);
        auto const& Jy = J_(Component::Y);
        auto const& Jz = J_(Component::Z);
        // Ve = F / Ne - J / max(Ne, n_f), with F = sum_s q_s F_s and Ne the total ion charge
        // density. The ion bulk velocity is mass weighted and cannot be used here, see #1466.
        // Only the Hall current J is floored: F / Ne is bounded by the particle velocities
        auto const& Fx = ions_.chargeFlux()(Component::X);
        auto const& Fy = ions_.chargeFlux()(Component::Y);
        auto const& Fz = ions_.chargeFlux()(Component::Z);
        auto const& Ne = ions_.chargeDensity();

        auto& Vex = Ve_(Component::X);
        auto& Vey = Ve_(Component::Y);
        auto& Vez = Ve_(Component::Z);

        // from Ni because all components defined on primal
        layout.evalOnBox(Ne, [&](auto const&... args) {
            auto arr = std::array{args...};

            auto const JxOnVx = GridLayout::template project<Scalar::Jx, Scalar::Vx>(Jx, arr);
            auto const JyOnVy = GridLayout::template project<Scalar::Jy, Scalar::Vy>(Jy, arr);
            auto const JzOnVz = GridLayout::template project<Scalar::Jz, Scalar::Vz>(Jz, arr);

            auto const n = Ne(arr);

            Vex(arr) = electronVelocity_(Fx(arr), JxOnVx, n);
            Vey(arr) = electronVelocity_(Fy(arr), JyOnVy, n);
            Vez(arr) = electronVelocity_(Fz(arr), JzOnVz, n);
        });
    }


    // B: the total magnetic field, external part included
    void computeLimitedHallTerm(GridLayout const& layout, VecField const& B)
    {
        limitedHallTerm_.compute(layout, density(), J_, B);
    }

    NO_DISCARD auto const& limitedHallTerm() const { return limitedHallTerm_; }
    NO_DISCARD auto& limitedHallTerm() { return limitedHallTerm_; }


    // G of the differential drift term D = eta G of Ohm's law (IonDrift in ion_friction.hpp),
    // from the ion moments. Nothing to do when the charges are all equal (D = 0)
    void computeDriftTerm()
    {
        if (!driftTerm_.empty())
            IonDrift::drift(ions_, driftTerm_[0]);
    }

    // nullptr when the charges are all equal
    NO_DISCARD VecField const* driftTerm() const
    {
        return driftTerm_.empty() ? nullptr : &driftTerm_[0];
    }

    auto& getIons() const { return ions_; }

private:
    // F / n - J / max(n, n_f), F / n with the Hall limiter, 0 for the ion part where there is no
    // ion. With a common denominator, so that n >= n_f gives (F - J) / n to the last bit
    double electronVelocity_(double const F, double const J, double const n) const
    {
        if (limitedHallTerm_.isOn())
            return n == 0. ? 0. : F / n;

        auto const nHall = densityFloor_.floored(n);
        return n == 0. ? -J / nHall : (F - J * (n / nHall)) / n;
    }

    ElectronDensityFloor densityFloor_;
    LimitedHallTerm<VecField, GridLayout> limitedHallTerm_;
    Ions ions_;
    VecField J_;
    VecField Ve_;
    std::vector<VecField> driftTerm_; // empty, or the G of the drift term
};



template<typename Ions>
class IsothermalElectronPressureClosure
{
    using GridLayout = Ions::gridlayout_type;
    using VecField   = Ions::vecfield_type;
    using Field      = Ions::field_type;

public:
    using field_type = Field;

    IsothermalElectronPressureClosure(PHARE::initializer::PHAREDict const& dict, Ions const& ions,
                                      ElectronDensityFloor const& densityFloor)
        : ions_{ions}
        , Te_{dict["Te"].template to<double>()}
        , Pe_{"Pe", HybridQuantity::Scalar::P}
        , pressureTerm_{"pressureTerm", HybridQuantity::Vector::E}
        , isothermalPressureTerm_{Te_, densityFloor}
    {
    }


    //-------------------------------------------------------------------------
    //                  start the ResourcesUser interface
    //-------------------------------------------------------------------------


    NO_DISCARD bool isUsable() const { return core::isUsable(Pe_, pressureTerm_, ions_); }

    NO_DISCARD bool isSettable() const { return core::isSettable(Pe_, pressureTerm_); }

    struct PressureProperty
    {
        std::string name;
        HybridQuantity::Scalar qty;
    };

    using PressureProperties = std::vector<PressureProperty>;

    NO_DISCARD auto getCompileTimeResourcesViewList() const
    {
        return std::forward_as_tuple(ions_, Pe_, pressureTerm_);
    }

    NO_DISCARD auto getCompileTimeResourcesViewList()
    {
        return std::forward_as_tuple(ions_, Pe_, pressureTerm_);
    }

    //-------------------------------------------------------------------------
    //                  ends the ResourcesUser interface
    //-------------------------------------------------------------------------



    // Ohm does not read Pe: its pressure term comes from computePressureTerm, which only needs n
    // and Te here. Pe is kept for now for further internal use by non-isothermal pressure laws, and
    // for the upcoming electron pressure diagnostics (#1548).
    NO_DISCARD Field& pressure() { return Pe_; }
    NO_DISCARD Field const& pressure() const { return Pe_; }

    void computePressure(GridLayout const& /*layout*/)
    {
        static_assert(Field::is_contiguous, "Error - assumes Field date is contiguous");

        if (!Pe_.isUsable())
            throw std::runtime_error("Error - isothermal closure pressure not usable");

        auto const& Ne_ = ions_.chargeDensity();
        std::transform(std::begin(Ne_), std::end(Ne_), std::begin(Pe_),
                       [this](auto n) { return n * Te_; });
    }

    // Ohm's electron pressure term on the E edges of this patch (see pressure_term.hpp).
    // Electrons::update calls it after computePressure; code that runs the electron steps one by
    // one must call it too.
    void computePressureTerm(GridLayout const& layout)
    {
        isothermalPressureTerm_(layout, ions_.chargeDensity(), pressureTerm_);
    }

    NO_DISCARD VecField const& pressureTerm() const { return pressureTerm_; }

private:
    Ions ions_;
    double const Te_ = 0;
    Field Pe_;
    VecField pressureTerm_;
    IsothermalPressureTerm<GridLayout> isothermalPressureTerm_;
};




template<typename Ions>
class ElectronMomentModel
{
    using VecField     = Ions::vecfield_type;
    using Field        = Ions::field_type;
    using GridLayout   = Ions::gridlayout_type;
    using FluxComputer = StandardHybridElectronFluxComputer<Ions>;

public:
    ElectronMomentModel(PHARE::initializer::PHAREDict const& dict, Ions& ions, VecField& J)
        : ElectronMomentModel{dict, ions, J, ElectronDensityFloor::FROM(dict)}
    {
    }

    //-------------------------------------------------------------------------
    //                  start the ResourcesUser interface
    //-------------------------------------------------------------------------

    NO_DISCARD bool isUsable() const
    {
        return fluxComput_.isUsable() and pressureClosure_.isUsable();
    }

    NO_DISCARD bool isSettable() const { return fluxComput_.isSettable(); }

    NO_DISCARD auto getCompileTimeResourcesViewList() const
    {
        return std::forward_as_tuple(fluxComput_, pressureClosure_);
    }

    NO_DISCARD auto getCompileTimeResourcesViewList()
    {
        return std::forward_as_tuple(fluxComput_, pressureClosure_);
    }

    //-------------------------------------------------------------------------
    //                  ends the ResourcesUser interface
    //-------------------------------------------------------------------------


    NO_DISCARD Field const& density() const { return fluxComput_.density(); }

    NO_DISCARD Field& density() { return fluxComput_.density(); }


    NO_DISCARD VecField const& velocity() const { return fluxComput_.velocity(); }

    NO_DISCARD VecField& velocity() { return fluxComput_.velocity(); }


    NO_DISCARD Field const& pressure() const { return pressureClosure_.pressure(); }
    NO_DISCARD Field& pressure() { return pressureClosure_.pressure(); }



    void computeDensity() { fluxComput_.computeDensity(); }
    void computeBulkVelocity(GridLayout const& layout) { fluxComput_.computeBulkVelocity(layout); }
    void computeLimitedHallTerm(GridLayout const& layout, VecField const& B)
    {
        fluxComput_.computeLimitedHallTerm(layout, B);
    }
    NO_DISCARD auto const& limitedHallTerm() const { return fluxComput_.limitedHallTerm(); }
    NO_DISCARD auto& limitedHallTerm() { return fluxComput_.limitedHallTerm(); }
    void computeDriftTerm() { fluxComput_.computeDriftTerm(); }
    void computePressure(GridLayout const& layout) { pressureClosure_.computePressure(layout); }

    void computePressureTerm(GridLayout const& layout)
    {
        pressureClosure_.computePressureTerm(layout);
    }

    NO_DISCARD VecField const& pressureTerm() const { return pressureClosure_.pressureTerm(); }

    NO_DISCARD VecField const* driftTerm() const { return fluxComput_.driftTerm(); }

private:
    // the Hall current and the pressure term take the same floor
    ElectronMomentModel(PHARE::initializer::PHAREDict const& dict, Ions& ions, VecField& J,
                        ElectronDensityFloor const& densityFloor)
        : fluxComput_{ions, J, densityFloor,
                      LimitedHallTerm<VecField, GridLayout>::FROM(dict, densityFloor)}
        , pressureClosure_{dict["pressure_closure"], fluxComput_.getIons(), densityFloor}
    {
    }

    FluxComputer fluxComput_;
    IsothermalElectronPressureClosure<Ions> pressureClosure_;
};



template<typename Ions>
class Electrons
{
    using VecField   = Ions::vecfield_type;
    using Field      = Ions::field_type;
    using GridLayout = Ions::gridlayout_type;

public:
    Electrons(PHARE::initializer::PHAREDict const& dict, Ions& ions, VecField& J)
        : momentModel_{dict, ions, J}
    {
    }


    // B: the total magnetic field, external part included. Only the Hall limiter reads it
    void update(GridLayout const& layout, VecField const& B)
    {
        if (!isUsable())
            throw std::runtime_error("Error - Electron is not usable");

        momentModel_.computeDensity();
        momentModel_.computeBulkVelocity(layout);
        momentModel_.computeLimitedHallTerm(layout, B);
        momentModel_.computeDriftTerm();
        momentModel_.computePressure(layout);
        momentModel_.computePressureTerm(layout);
    }


    //-------------------------------------------------------------------------
    //                  start the ResourcesUser interface
    //-------------------------------------------------------------------------

    NO_DISCARD bool isUsable() const { return momentModel_.isUsable(); }

    NO_DISCARD bool isSettable() const { return momentModel_.isSettable(); }

    NO_DISCARD auto getCompileTimeResourcesViewList() const
    {
        return std::forward_as_tuple(momentModel_);
    }

    NO_DISCARD auto getCompileTimeResourcesViewList()
    {
        return std::forward_as_tuple(momentModel_);
    }



    //-------------------------------------------------------------------------
    //                  ends the ResourcesUser interface
    //-------------------------------------------------------------------------




    NO_DISCARD Field const& density() const { return momentModel_.density(); }
    NO_DISCARD VecField const& velocity() const { return momentModel_.velocity(); }
    NO_DISCARD Field const& pressure() const { return momentModel_.pressure(); }


    NO_DISCARD Field& density() { return momentModel_.density(); }
    NO_DISCARD VecField& velocity() { return momentModel_.velocity(); }
    NO_DISCARD Field& pressure() { return momentModel_.pressure(); }

    void computePressureTerm(GridLayout const& layout) { momentModel_.computePressureTerm(layout); }
    NO_DISCARD VecField const& pressureTerm() const { return momentModel_.pressureTerm(); }

    // G of the differential drift term of Ohm's law, nullptr when the charges are all equal
    NO_DISCARD VecField const* driftTerm() const { return momentModel_.driftTerm(); }

    // Ohm's Hall term, when the Hall limiter is on: velocity() does not hold the current then
    void addLimitedHallTerm(VecField& E, GridLayout const& layout) const
    {
        momentModel_.limitedHallTerm().addTo(E, layout);
    }

    // no -Ve x B, Hall term included, from the moment nodes where isStopped(node indexes...), until
    // the next update
    void stopWhere(auto const& isStopped, GridLayout const& layout)
    {
        auto const& [Vex, Vey, Vez] = velocity()();
        layout.evalOnBox(Vex, [&](auto const&... node) {
            if (isStopped(node...))
                Vex(node...) = Vey(node...) = Vez(node...) = 0.;
        });
        momentModel_.limitedHallTerm().removeWhere(layout, isStopped);
    }

private:
    ElectronMomentModel<Ions> momentModel_;
};

} // namespace PHARE::core


#endif
