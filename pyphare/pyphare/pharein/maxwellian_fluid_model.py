import numbers

import numpy as np

from pyphare import cpp
from pyphare.core import phare_utilities
from pyphare.core.box import Box
from pyphare.core.gridlayout import HybridGridLayoutFor
from pyphare.core.phare_utilities import is_finite_number
from pyphare.pharein import global_vars
from pyphare.pharein.boundary_checks import (
    check_inflow_normal_b,
    check_wind_populations_exist,
)

_REQUIRED_SOURCE_KEYS = ("rate", "vth", "weight")


def _is_3_numbers(value):
    is_sequence = isinstance(value, (tuple, list)) or np.ndim(value) == 1
    return (
        is_sequence and len(value) == 3 and all(is_finite_number(number) for number in value)
    )


def _check_source(population_name, source, seed):
    """The parameters of an ion source, with the default velocity if none is given."""
    where = f"Error: the 'source' of population '{population_name}'"
    if not isinstance(source, dict):
        raise TypeError(f"{where} must be a dict, got {source!r}")
    missing = [key for key in _REQUIRED_SOURCE_KEYS if key not in source]
    if missing:
        raise KeyError(f"{where} needs {missing}")
    unknown = phare_utilities.not_in_keywords_list(
        (*_REQUIRED_SOURCE_KEYS, "velocity"), **source
    )
    if unknown:
        raise ValueError(f"{where} does not take {unknown}")
    if seed is None:
        raise ValueError(
            f"{where} needs the population to have a seed, init={{'seed': <int>}}:"
            " a restarted run would create other ions"
        )

    rate, vth, weight = source["rate"], source["vth"], source["weight"]
    velocity = source.get("velocity", (0.0, 0.0, 0.0))
    if not (callable(rate) or is_finite_number(rate)):
        raise TypeError(f"{where}: 'rate' must be a function or a number, got {rate!r}")
    if not is_finite_number(vth) or vth < 0:
        raise ValueError(f"{where}: 'vth' must be a finite number >= 0, got {vth!r}")
    if not is_finite_number(weight) or weight <= 0:
        raise ValueError(
            f"{where}: 'weight' must be a finite number > 0, got {weight!r}"
        )
    if not _is_3_numbers(velocity):
        raise ValueError(
            f"{where}: 'velocity' must be 3 finite numbers, got {velocity!r}"
        )
    return {"rate": rate, "vth": vth, "weight": weight, "velocity": velocity}


class MaxwellianFluidModel:
    """
    MaxwellianFluidModel sets up the Hybrid simulation type: the magnetic field
    profile and one or more ion populations, each assumed to locally follow a
    Maxwellian velocity distribution described by its density, bulk velocity and
    thermal velocity moments. Every population is loaded as macro-particles
    from these moments; the resulting particles are pushed kinetically while
    the field is advanced from the fluid electron/Ohm's law closure set by
    :class:`~pyphare.pharein.ElectronModel`.

    Used for a Hybrid simulation (the default `model_options`). For an MHD
    simulation, use :class:`~pyphare.pharein.MHDModel` instead.

    **Usage example:**

    .. code-block:: python

        ph.MaxwellianFluidModel(
            bx=bx,
            by=by,
            bz=bz,
            protons={"charge": 1,
                     "density": density,
                     "vbulkx": vx,
                     "vbulky": vy,
                     "vbulkz": vz,
                     "vthx": vthx,
                     "vthy": vthy,
                     "vthz": vthz,
                     "nbr_part_per_cell": 100},

            beam={"charge": 1,
                     "density": beam_density,
                     "vbulkx": vx_beam,
                     "vbulky": vy_beam,
                     "vbulkz": vz_beam,
                     "vthx": vthx_beam,
                     "vthy": vthy_beam,
                     "vthz": vthz_beam,
                     "nbr_part_per_cell": 500}
        )

    **Magnetic field parameters**:

    With an external field B0 (:class:`~pyphare.pharein.DipoleExternalField`,
    :class:`~pyphare.pharein.UserDefinedExternalField`), these functions give the part
    the run evolves, B1 = B - B0, not the total field: leave them out to start from B0
    alone. The ``B`` of an inflow boundary is the same part, B_wind - B0.

        * **bx** (*function*): magnetic field in x direction, default 1, or 0 with an
          external field
        * **by** (*function*): magnetic field in y direction
        * **bz** (*function*): magnetic field in z direction

    Each of `bx`, `by`, `bz` is a function of the spatial coordinates (one
    argument per dimension: `f(x)`, `f(x, y)` or `f(x, y, z)`), or a plain
    number for a spatially uniform component (default: `bx=1`, `by=bz=0`).

    **Ion populations**:

    Every other keyword argument names one ion population; its value is a
    dict of that population's parameters, all accepted by `add_population`:

        * **charge** (``float``), default=1, electric charge of one particle of this population.
        * **mass** (``float``), default=1, mass of one particle of this population.
        * **density** (*function or number*), default=1, particle density profile.
        * **vbulkx**, **vbulky**, **vbulkz** (*function or number*), default=0, bulk velocity profile, per direction.
        * **vthx**, **vthy**, **vthz** (*function or number*), default=1, thermal velocity profile, per direction.
        * **nbr_part_per_cell** (``int``), default=100, number of macro-particles loaded per cell for this population.
        * **density_cut_off** (``float``), default=1e-16, cells where `density` evaluates below this value are not populated with particles.
        * **init** (``dict``), optional ``{"seed": <int>}`` to fix the random seed used to draw this population's particle positions/velocities (default: unseeded, i.e. different particles on every run). Each cell draws from its own stream, keyed by the seed, the population name and the cell, so a seeded run gives the same particles whatever the patch layout or number of MPI ranks (for a given compiler and standard library). Two populations with the same seed still get different particles, and renaming a population changes its particles.
        * **source** (``dict``), optional, creates ions of this population in the plasma during the run, as the ionisation of neutrals does. See below.

    **Ion source** (``source`` of a population):

        * **rate** (*function or number*), number of ions created per unit volume and time at a position, >= 0: a density times the ion cyclotron frequency. It is called at the cell centres of the patches when they are made, not at each step: it cannot depend on the time.
        * **vth** (``float``), >= 0, thermal velocity of the new ions in each direction.
        * **weight** (``float``), > 0, density that one new macro-particle adds to its cell, on all levels. The expected density over ``weight`` is thus the number of macro-particles per cell; ``rate * time_step / weight`` are created per cell and step on average, it can be far below 1.
        * **velocity** (*3 floats*), default ``(0, 0, 0)``, bulk velocity of the new ions.

    The population needs a seed (``init``). Its ``density``, what it has at the start,
    can be 0. No ion is created in a :class:`~pyphare.pharein.Planet`. What was created is
    written by ``ph.InfoDiagnostics(quantity="created_ions")``. For instance, photo-ionised sodium:

    .. code-block:: python

        sodium={"charge": 1, "mass": 23, "density": 0.0, "init": {"seed": 12},
                "source": {"rate": lambda x, y: 0.016 * np.exp(-(x**2 + y**2)),
                           "vth": 0.036, "weight": 0.016}}

    A run without this population in its restart files cannot be continued with it.

    All profile functions (`density`, `vbulk*`, `vth*`, and `bx`/`by`/`bz` above)
    take the spatial coordinates as arguments and must return a value (or an
    array of values, when called with array coordinates) of the same shape.

    **Periodicity check**: when the domain is periodic (the default), every
    profile function above is checked for periodicity at construction time.
    A profile that isn't actually periodic prints a warning; if
    ``Simulation(strict=True)`` was set, it raises instead. This check is
    skipped for `dry_run` (see :class:`~pyphare.pharein.Simulation`)
    simulations and when restarting.
    """

    def defaulter(self, input, value):
        if input is not None:
            if isinstance(input, numbers.Real):
                value = input
            elif not callable(input):
                raise TypeError(
                    f"model profile must be a number or a function, got {type(input).__name__}"
                )
            else:
                import inspect

                params = list(inspect.signature(input).parameters.values())
                assert len(params)
                param_per_dim = len(params) == self.dim
                has_vargs = params[0].kind == inspect.Parameter.VAR_POSITIONAL
                assert param_per_dim or has_vargs
                return input
        if self.dim == 1:
            return lambda x: value + x * 0
        if self.dim == 2:
            return lambda x, y: value
        if self.dim == 3:
            return lambda x, y, z: value

    def __init__(self, bx=None, by=None, bz=None, **kwargs):
        if global_vars.sim is None:
            raise RuntimeError("A simulation must be declared before a model")

        if global_vars.sim.model is not None:
            raise RuntimeError("A model is already created")

        self.dim = global_vars.sim.ndim
        # with an external field these are the evolved part of B, 0 unless given
        default_bx = 1.0 if global_vars.sim.external_field is None else 0.0
        bx = self.defaulter(bx, default_bx)
        by = self.defaulter(by, 0.0)
        bz = self.defaulter(bz, 0.0)

        self.model_dict = {"model": "model", "model_name": "custom"}

        self.model_dict.update({"bx": bx, "by": by, "bz": bz})

        self.populations = list(kwargs.keys())
        for population in self.populations:
            self.add_population(population, **kwargs[population])

        # a hybrid inflow face: its B_n must be the initial B_n at the face, and its wind
        # populations must be populations of this model
        check_inflow_normal_b(global_vars.sim, [bx, by, bz])
        check_wind_populations_exist(global_vars.sim, self.populations)

        should_validate = not any(
            [global_vars.sim.dry_run, global_vars.sim.is_from_restart()]
        )
        self.validated = False
        if should_validate:
            # on every rank so a strict failure stops them all, rather than rank 0 alone
            self.validate(global_vars.sim)
            self.validated = True

        global_vars.sim.set_model(self)

    # ------------------------------------------------------------------------------

    def has_ion_source(self):
        return any("source" in self.model_dict[name] for name in self.populations)

    # ------------------------------------------------------------------------------

    def nbr_populations(self):
        """
        returns the number of species currently registered in the model
        """
        return len(self.populations)

    # ------------------------------------------------------------------------------

    def add_population(
        self,
        name,
        charge=1.0,
        mass=1.0,
        nbr_part_per_cell=100,
        density=None,
        vbulkx=None,
        vbulky=None,
        vbulkz=None,
        vthx=None,
        vthy=None,
        vthz=None,
        init=None,
        density_cut_off=1e-16,
        source=None,
    ):
        """
        Add an ion population, named `name`, to this model.

        This is what the population dicts passed to
        :class:`MaxwellianFluidModel`'s constructor (e.g. `protons={...}`) are
        forwarded to; see the class docstring for the full parameter list
        (`charge`, `mass`, `density`, `vbulkx/y/z`, `vthx/y/z`,
        `nbr_part_per_cell`, `density_cut_off`, `init`, `source`).
        """

        init = init if init is not None else {}

        init_keys = ["seed"]
        wrong_keys = phare_utilities.not_in_keywords_list(init_keys, **init)
        if len(wrong_keys) > 0:
            raise ValueError(
                "Model Error: invalid init arguments - " + " ".join(wrong_keys)
            )
        init["seed"] = init.get("seed", None)

        density = self.defaulter(density, 1.0)

        vbulkx = self.defaulter(vbulkx, 0.0)
        vbulky = self.defaulter(vbulky, 0.0)
        vbulkz = self.defaulter(vbulkz, 0.0)

        vthx = self.defaulter(vthx, 1.0)
        vthy = self.defaulter(vthy, 1.0)
        vthz = self.defaulter(vthz, 1.0)

        new_population = {
            name: {
                "charge": charge,
                "mass": mass,
                "density": density,
                "vx": vbulkx,
                "vy": vbulky,
                "vz": vbulkz,
                "vthx": vthx,
                "vthy": vthy,
                "vthz": vthz,
                "nbrParticlesPerCell": nbr_part_per_cell,
                "init": init,
                "density_cut_off": density_cut_off,
            }
        }

        if source is not None:
            checked = _check_source(name, source, init["seed"])
            checked["rate"] = self.defaulter(checked["rate"], 0.0)
            new_population[name]["source"] = checked

        keys = self.model_dict.keys()
        if name in keys:
            raise ValueError("population already registered")

        self.model_dict.update(new_population)

    # ------------------------------------------------------------------------------

    def to_dict(self):
        self.model_dict["nbr_ion_populations"] = self.nbr_populations()
        return self.model_dict

    # ------------------------------------------------------------------------------

    def validate(self, sim, atol=1e-15):
        phare_utilities.debug_print(f"validating dim={sim.ndim}")
        if sim.ndim == 1:
            self.validate1d(sim, atol)
        elif sim.ndim == 2:
            self.validate2d(sim, atol)
        elif sim.ndim == 3:
            self.validate3d(sim, atol)
        else:
            raise ValueError("Unknown dimension")

    def validate1d(self, sim, atol):
        domain_box = Box([0] * sim.ndim, sim.cells)
        layout = HybridGridLayoutFor(
            domain_box, domain_box.lower, sim.dl, sim.interp_order
        )
        nbrDualGhosts = layout.nbrGhostsPrimal(sim.interp_order)
        nbrPrimalGhosts = layout.nbrGhostsPrimal(sim.interp_order)
        directions = ["X"]
        domain = sim.simulation_domain()
        bx = self.model_dict["bx"]
        by = self.model_dict["by"]
        bz = self.model_dict["bz"]
        is_periodic = True

        dual_left = (np.arange(-nbrDualGhosts, nbrDualGhosts) + 0.5) * sim.dl[0]
        dual_right = dual_left + domain[0]
        primal_left = np.arange(-nbrPrimalGhosts, nbrPrimalGhosts) * sim.dl[0]
        primal_right = primal_left + domain[0]

        direction = directions[0]

        for b_i, b_name in zip((bx, by, bz), ("Bx", "By", "Bz")):
            if layout.qtyIsDual(b_name, direction):
                xL, xR = dual_left, dual_right
            else:
                xL, xR = primal_left, primal_right

            is_periodic &= np.allclose(b_i(xL), b_i(xR), atol=atol, rtol=0)

        for pop in self.populations:
            functions = ("density", "vx", "vy", "vz", "vthx", "vthy", "vthz")
            xL, xR = primal_left, primal_right

            for fn in functions:
                f = self.model_dict[pop][fn]
                is_periodic &= np.allclose(f(xL), f(xR), atol=atol, rtol=0)

        if not is_periodic:
            cpp.print_rank0(
                "Warning: Simulation is periodic but some functions are not"
            )
            if sim.strict:
                raise RuntimeError("Simulation is not periodic")

    def validate2d(self, sim, atol):
        domain_box = Box([0] * sim.ndim, sim.cells)
        layout = HybridGridLayoutFor(
            domain_box, domain_box.lower, sim.dl, sim.interp_order
        )
        nbrDualGhosts = layout.nbrGhostsPrimal(sim.interp_order)
        nbrPrimalGhosts = layout.nbrGhostsPrimal(sim.interp_order)
        directions = ["X", "Y"]
        domain = sim.simulation_domain()
        bx = self.model_dict["bx"]
        by = self.model_dict["by"]
        bz = self.model_dict["bz"]
        is_periodic = True
        not_periodic = []

        def getCoord(L, R, idir):
            if idir == 0:
                return (L, np.zeros_like(L)), (R, np.zeros_like(R))
            else:
                return (np.zeros_like(L), L), (np.zeros_like(R), R)

        phare_utilities.debug_print("2d periodic validation")
        for idir in np.arange(sim.ndim):
            phare_utilities.debug_print("validating direction ...", idir)
            if sim.periodicities[idir]:
                phare_utilities.debug_print(f"direction {idir} is periodic?")
                dual_left = (np.arange(-nbrDualGhosts, nbrDualGhosts) + 0.5) * sim.dl[
                    idir
                ]
                dual_right = dual_left + domain[idir]
                primal_left = (
                    np.arange(-nbrPrimalGhosts, nbrPrimalGhosts) * sim.dl[idir]
                )
                primal_right = primal_left + domain[idir]

                direction = directions[idir]

                for b_i, b_name in zip((bx, by, bz), ("Bx", "By", "Bz")):
                    if layout.qtyIsDual(b_name, direction):
                        L, R = dual_left, dual_right
                    else:
                        L, R = primal_left, primal_right
                    coordsL, coordsR = getCoord(L, R, idir)
                    check = np.allclose(b_i(*coordsL), b_i(*coordsR), atol=atol, rtol=0)

                    if not check:
                        not_periodic += [(b_name, idir)]
                    is_periodic &= check

                for pop in self.populations:
                    functions = ("density", "vx", "vy", "vz", "vthx", "vthy", "vthz")
                    L, R = primal_left, primal_right
                    coordsL, coordsR = getCoord(L, R, idir)

                    for fn in functions:
                        f = self.model_dict[pop][fn]
                        fL = f(*coordsL)
                        fR = f(*coordsR)
                        check = np.allclose(fL, fR, atol=atol, rtol=0)
                        phare_utilities.debug_print(
                            f"checked {fn} : fL = {fL} and fR = {fR} and check = {check}"
                        )
                        if not check:
                            not_periodic += [(fn, idir)]
                        is_periodic &= check

        if not is_periodic:
            phare_utilities.debug_print(
                "Warning: Simulation is periodic but some functions are not : ",
                not_periodic,
            )
            if sim.strict:
                raise RuntimeError("Simulation is not periodic")

    def validate3d(self, sim, atol):
        domain_box = Box([0] * sim.ndim, sim.cells)
        layout = HybridGridLayoutFor(
            domain_box, domain_box.lower, sim.dl, sim.interp_order
        )
        nbrDualGhosts = layout.nbrGhostsPrimal(sim.interp_order)
        nbrPrimalGhosts = layout.nbrGhostsPrimal(sim.interp_order)
        directions = ["X", "Y", "Z"]
        domain = sim.simulation_domain()
        bx = self.model_dict["bx"]
        by = self.model_dict["by"]
        bz = self.model_dict["bz"]
        is_periodic = True
        not_periodic = []

        def getCoord(L, R, idir):
            if idir == 0:
                return (L, np.zeros_like(L), np.zeros_like(L)), (
                    R,
                    np.zeros_like(R),
                    np.zeros_like(R),
                )
            elif idir == 1:
                return (np.zeros_like(L), L, np.zeros_like(L)), (
                    np.zeros_like(R),
                    R,
                    np.zeros_like(R),
                )
            else:
                return (np.zeros_like(L), np.zeros_like(L), L), (
                    np.zeros_like(R),
                    np.zeros_like(R),
                    R,
                )

        phare_utilities.debug_print("3d periodic validation")
        for idir in np.arange(sim.ndim):
            phare_utilities.debug_print("validating direction ...", idir)
            if sim.periodicities[idir]:
                phare_utilities.debug_print(f"direction {idir} is periodic?")
                dual_left = (np.arange(-nbrDualGhosts, nbrDualGhosts) + 0.5) * sim.dl[
                    idir
                ]
                dual_right = dual_left + domain[idir]
                primal_left = (
                    np.arange(-nbrPrimalGhosts, nbrPrimalGhosts) * sim.dl[idir]
                )
                primal_right = primal_left + domain[idir]

                direction = directions[idir]

                for b_i, b_name in zip((bx, by, bz), ("Bx", "By", "Bz")):
                    if layout.qtyIsDual(b_name, direction):
                        L, R = dual_left, dual_right
                    else:
                        L, R = primal_left, primal_right

                    coordsL, coordsR = getCoord(L, R, idir)
                    check = np.allclose(b_i(*coordsL), b_i(*coordsR), atol=atol, rtol=0)
                    if not check:
                        not_periodic += [(b_name, idir)]
                    is_periodic &= check

                for pop in self.populations:
                    functions = ("density", "vx", "vy", "vz", "vthx", "vthy", "vthz")
                    L, R = primal_left, primal_right
                    coordsL, coordsR = getCoord(L, R, idir)

                    for fn in functions:
                        f = self.model_dict[pop][fn]
                        fL = f(*coordsL)
                        fR = f(*coordsR)
                        check = np.allclose(fL, fR, atol=atol, rtol=0)
                        phare_utilities.debug_print(
                            f"checked {fn} : fL = {fL} and fR = {fR} and check = {check}"
                        )
                        if not check:
                            not_periodic += [(fn, idir)]
                        is_periodic &= check

        if not is_periodic:
            cpp.print_rank0(
                "Warning: Simulation is periodic but some functions are not : ",
                not_periodic,
            )
            if sim.strict:
                raise RuntimeError("Simulation is not periodic")
