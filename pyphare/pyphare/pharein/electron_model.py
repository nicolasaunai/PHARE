from . import global_vars
from .hybrid_time_step import hall_limiter_coefficient


class IsothermalClosure:
    closure_name = "isothermal"

    def __init__(self, **kwargs):
        self.Te = kwargs.get("Te", IsothermalClosure._defaultTe())

    @staticmethod
    def _defaultTe():
        return 0.1

    def dict_path(self):
        return {"name/": IsothermalClosure.closure_name, "Te": self.Te}

    @staticmethod
    def name():
        return IsothermalClosure.closure_name


# also the default of the C++ side (ElectronDensityFloor::defaultValue): keep the two in step
default_density_floor = 0.05


def check_density_floor(density_floor):
    if not 0.0 < density_floor < float("inf"):
        raise ValueError("Error: density_floor should be finite and > 0")
    return density_floor


def check_hall_limiter(hall_limiter):
    if not isinstance(hall_limiter, bool):
        raise ValueError("Error: hall_limiter should be True or False")
    return hall_limiter


class ElectronModel:
    """
    ElectronModel sets the closure used to compute the fluid electron
    pressure in a Hybrid simulation (kinetic ions, fluid electrons). This
    pressure enters the generalized Ohm's law used to advance the electric
    field. Required in every Hybrid simulation.

    **Usage example:**

    .. code-block:: python

        import pyphare.pharein as ph

        ph.ElectronModel(closure="isothermal", Te=0.2)

    **Parameters**:

        * **closure** (``str``), currently only "isothermal" is implemented.
        * **Te** (``float``), default=0.1, electron temperature. With the isothermal
          closure, this temperature is constant in both space and time, and the
          electron pressure is simply `Te` times the electron density.
        * **density_floor** (``float``), default=0.05, density (in units of the reference
          density) below which Ohm's law takes this value instead of the local density to
          compute the Hall current velocity J/n and the pressure term grad(Pe)/n. It keeps the
          electric field finite where there are few or no ions, down to a density of 0. A plasma
          that stays above the floor is not changed by it. Must be > 0: lower it if the run has
          a real plasma more tenuous than the floor.
        * **hall_limiter** (``bool``), default=False. The time step a hybrid run can take is
          limited by its fastest whistler waves, of frequency 4B/(n dx^2): the run blows up where
          n is too small. If True, the density that divides J x B in Ohm's law (and there only)
          is at least 4 dt B/dx^2, dx being the smallest cell size and B the local total magnetic
          field: these waves are then slow enough for the time step. Where the limiter acts, the
          force J x B on the ions is reduced by the ratio of the two densities.
    """

    def __init__(self, **kwargs):
        closure = kwargs["closure"]
        if closure != IsothermalClosure.name():
            raise ValueError(
                f"Error: electron closure '{closure}' is not supported, only"
                f" '{IsothermalClosure.name()}' is"
            )
        self.closure = IsothermalClosure(**kwargs)
        self.density_floor = check_density_floor(
            kwargs.get("density_floor", default_density_floor)
        )
        self.hall_limiter = check_hall_limiter(kwargs.get("hall_limiter", False))
        self.hall_limiter_coefficient = (
            hall_limiter_coefficient(global_vars.sim) if self.hall_limiter else 0.0
        )

        global_vars.sim.set_electrons(self)

    def dict_path(self):
        return [
            ("electrons/pressure_closure/" + k, v)
            for k, v in self.closure.dict_path().items()
        ] + [
            ("electrons/density_floor", self.density_floor),
            ("electrons/hall_limiter_coefficient", self.hall_limiter_coefficient),
        ]
