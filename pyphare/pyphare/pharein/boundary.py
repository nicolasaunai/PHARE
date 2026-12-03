"""
Boundary-condition resolution and validation for pharein.Simulation.

'domain_boundaries' (the public Simulation constructor option) is a per-location dict:
  {"xlower": {"type": "open"}, "xupper": {"type": "super-magnetofast-inflow", "density": ..., ...}}

Each type lists the models that support it (attribute 'models'): super-magnetofast-inflow is MHD
only, super-magnetofast-hybrid-inflow is hybrid only, open and reflective are both.

Each location dict holds the boundary type and, at the same level, the parameters of that type.

A direction is periodic unless one of its locations appears in 'domain_boundaries', in which case it is
physical and both of its locations must be given.

resolve_boundaries(ndim, **kwargs) is the single entry point used by Simulation's checker()
pipeline; it returns the per-direction periodicity flags, stored as Simulation.periodicities, and
a dict[location] -> Boundary stored as Simulation.domain_boundaries.
"""

import math
import numbers
from abc import ABC
from dataclasses import MISSING, InitVar, dataclass, fields
from inspect import signature

from ..core import phare_utilities


@dataclass
class Boundary(ABC):
    """Base class holding the serialisation entry point common to every BC type."""

    type = None
    models = frozenset({"MHDModel", "HybridModel"})

    def populate_dict(self, dp, bc_path, ndim):
        dp.add_enum_int(
            f"{bc_path}/type", "BoundaryType", boundary_type_enum_member(self.type)
        )


def boundary_type_enum_member(boundary_type):
    return boundary_type.replace("-", "_")


@dataclass
class NoneBoundary(Boundary):
    type = "none"


_DAMPING_LAYER_KEYS = ("thickness", "eta_max", "nu_max")


def normalize_damping_layer(location, layer):
    """The 'damping_layer' of a face (hybrid only), near which Ohm's law damps the waves:

        {"thickness": cells, "eta_max": resistivity, "nu_max": hyper-resistivity}

    'thickness' is a whole number of level-0 cells (>= 1). 'eta_max' and 'nu_max' are added to
    the resistivity and the hyper-resistivity at the face, with the ramp max * (1 - d/L)^2 (d the
    distance to the face, L the thickness): 0 at the inner edge, the max at the face. Each
    defaults to 0, at least one must be > 0. Returns a dict with the three keys."""
    if not isinstance(layer, dict):
        raise TypeError(
            f"'damping_layer' at '{location}' must be a dict with keys {_DAMPING_LAYER_KEYS}, "
            f"got {layer!r}"
        )
    unexpected = [key for key in layer if key not in _DAMPING_LAYER_KEYS]
    if unexpected:
        raise ValueError(
            f"'damping_layer' at '{location}' does not take {unexpected}; "
            f"expected keys: {_DAMPING_LAYER_KEYS}"
        )
    if "thickness" not in layer:
        raise KeyError(
            f"'damping_layer' at '{location}' requires 'thickness' (in cells)"
        )
    thickness = layer["thickness"]
    if (
        isinstance(thickness, bool)
        or not isinstance(thickness, numbers.Integral)
        or thickness < 1
    ):
        raise ValueError(
            f"'thickness' of the damping layer at '{location}' must be a whole number of "
            f"cells >= 1, got {thickness!r}"
        )
    out = {"thickness": int(thickness)}
    for key in ("eta_max", "nu_max"):
        val = layer.get(key, 0.0)
        if (
            isinstance(val, bool)
            or not isinstance(val, numbers.Real)
            or not math.isfinite(val)
            or val < 0
        ):
            raise ValueError(
                f"'{key}' of the damping layer at '{location}' must be a finite number >= 0, "
                f"got {val!r}"
            )
        out[key] = float(val)
    if out["eta_max"] == 0.0 and out["nu_max"] == 0.0:
        raise ValueError(
            f"the damping layer at '{location}' damps nothing: give 'eta_max' and/or 'nu_max' > 0"
        )
    return out


_MASK_LAYER_KEYS = ("thickness", "strength", "ions")


def normalize_mask_layer(location, layer):
    """The 'mask_layer' of a hybrid inflow face: B = B0 + B1, B0 the face's B. After each step,
    in the layer, the tangential components of B1 are multiplied by

        F = 1 - strength * (1 - d/L)^2        (d the distance to the face, L the thickness)

    so the waves going back toward the face are eaten and the wind (B1 = 0) is left alone
    (Li, Fu & Dorfman 2022, ApJ 924 33, doi 10.3847/1538-4357/ac32c0: strength 0.01, L 5 d_i).

        {"thickness": cells, "strength": 0.01, "ions": False}

    'thickness' is a whole number of level-0 cells (>= 1), 'strength' is in (0, 1], default 0.01.
    'ions' (default False): also mask the ions of the wind populations, with the
    same F, just before the final push of each step: each particle in the layer gets
        v <- v - (1 - F) (V - V0)          w <- w (n0 + F (n - n0)) / n
    (n, V the population's density and bulk velocity at the particle, n0, V0 those of the face):
    the bulk departure from the wind is damped, the thermal spread is kept.
    Returns a dict with the three keys."""
    if not isinstance(layer, dict):
        raise TypeError(
            f"'mask_layer' at '{location}' must be a dict with keys {_MASK_LAYER_KEYS}, "
            f"got {layer!r}"
        )
    unexpected = [key for key in layer if key not in _MASK_LAYER_KEYS]
    if unexpected:
        raise ValueError(
            f"'mask_layer' at '{location}' does not take {unexpected}; "
            f"expected keys: {_MASK_LAYER_KEYS}"
        )
    if "thickness" not in layer:
        raise KeyError(f"'mask_layer' at '{location}' requires 'thickness' (in cells)")
    thickness = layer["thickness"]
    if (
        isinstance(thickness, bool)
        or not isinstance(thickness, numbers.Integral)
        or thickness < 1
    ):
        raise ValueError(
            f"'thickness' of the mask layer at '{location}' must be a whole number of "
            f"cells >= 1, got {thickness!r}"
        )
    strength = layer.get("strength", 0.01)
    if (
        isinstance(strength, bool)
        or not isinstance(strength, numbers.Real)
        or not math.isfinite(strength)
        or not 0 < strength <= 1
    ):
        raise ValueError(
            f"'strength' of the mask layer at '{location}' must be a number in (0, 1], "
            f"got {strength!r}"
        )
    ions = layer.get("ions", False)
    if not isinstance(ions, bool):
        raise ValueError(
            f"'ions' of the mask layer at '{location}' must be True or False, got {ions!r}"
        )
    return {"thickness": int(thickness), "strength": float(strength), "ions": ions}


@dataclass
class OpenBoundary(Boundary):
    """Open face. MHD: zero-gradient. Hybrid: outflow (particles leave, nothing comes back),
    with an optional damping layer (see normalize_damping_layer). The layer is taken by hybrid
    open faces only (and later daughton-open); inflow and reflective faces refuse the key, and
    in a mixed hybrid/MHD run the MHD levels ignore it."""

    type = "open"
    damping_layer: object = None
    location: InitVar[str] = None
    ndim: InitVar[int] = None

    def __post_init__(self, location, ndim):
        if self.damping_layer is not None:
            self.damping_layer = normalize_damping_layer(location, self.damping_layer)


@dataclass
class ReflectiveBoundary(Boundary):
    type = "reflective"


_BOUNDARY_NORMAL_INDEX = {"x": 0, "y": 1, "z": 2}


def _normalize_inflow_scalar(location, key, val, ndim, positive=False):
    """A prescribable inflow scalar: a finite float."""
    if (
        not isinstance(val, numbers.Real)
        or not math.isfinite(val)
        or (positive and not val > 0)
    ):
        raise ValueError(
            f"'{key}' at inflow boundary '{location}' must be a finite "
            f"{'positive ' if positive else ''}scalar, got {val!r}"
        )
    return float(val)


def _normalize_inflow_vector(location, key, vec, ndim):
    """A prescribable inflow 3-vector of finite floats."""
    try:
        comps = list(vec)
    except TypeError:
        raise TypeError(
            f"'{key}' at inflow boundary '{location}' must be a 3-vector of floats, "
            f"got {vec!r}"
        )
    if len(comps) != 3:
        raise ValueError(
            f"'{key}' at inflow boundary '{location}' must be a 3-vector, "
            f"got a {len(comps)}-element sequence"
        )
    return tuple(
        _normalize_inflow_scalar(location, f"{key}[{i}]", c, ndim)
        for i, c in enumerate(comps)
    )


def _normalize_inflow_velocity(location, velocity, ndim, thermal_source=False):
    """Return velocity as a (vx, vy, vz) tuple of floats.

    A scalar constant is interpreted as the inward-normal speed: it is stored with a
    positive sign for lower boundaries (flow enters in the +direction) and a
    negative sign for upper boundaries (flow enters in the -direction).

    The normal component must point into the domain. With thermal_source
    (super-magnetofast-hybrid-inflow), a zero normal component is accepted too: only the
    thermal motion of the particles then carries them in. Only a velocity pointing out of the
    box is refused.
    """
    normal_idx = _BOUNDARY_NORMAL_INDEX[location[0]]
    side = location[1:]
    sign = 1.0 if side == "lower" else -1.0
    if isinstance(velocity, numbers.Real):
        v = [0.0, 0.0, 0.0]
        v[normal_idx] = sign * float(velocity)
        v = tuple(v)
    else:
        v = _normalize_inflow_vector(location, "velocity", velocity, ndim)
    inward = sign * v[normal_idx]
    if thermal_source:
        if inward < 0:
            raise ValueError(
                f"'velocity' at inflow boundary '{location}': the wind must not point out of "
                f"the box, i.e. its {location[0]} component must be "
                f"{'>= 0' if sign > 0 else '<= 0'} (0 is a thermal source), got {velocity!r}"
            )
    elif not inward > 0:
        raise ValueError(
            f"'velocity' at inflow boundary '{location}' must point into the domain, i.e. "
            f"have a {'positive' if sign > 0 else 'negative'} {location[0]} component "
            f"(or be a positive scalar), got {velocity!r}"
        )
    return v


def particle_ghost_width(interp_order):
    """Cells of the particle ghost layer (GridLayout::ghostWidthForParticles): 1 at order 1,
    2 at orders 2 and 3. It is the thickness of the stock beyond a hybrid inflow face."""
    return interp_order // 2 + 1 if interp_order % 2 == 0 else (interp_order + 1) // 2


def warn_if_particles_cross_the_ghost_layer(
    location,
    population,
    normal_speed,
    normal_vth,
    time_step,
    dl,
    interp_order,
    boundary_kind="inflow",
    nbr_vth=3.0,
):
    """Warn when a particle of the boundary's plasma may cross more than the particle ghost
    layer in one time step:

        (|V_n| + nbr_vth * vth_n) * dt  >  w * dx        w = particle_ghost_width(interp_order)

    Beyond a face the particles come from a layer w cells thick. A faster particle, which
    should come from further away, is missing: the flux through the face is too low.
    Returns True if it warned. Meant for any face that draws or keeps particles beyond it
    (hybrid inflow, open).
    """
    import warnings

    distance = (abs(normal_speed) + nbr_vth * normal_vth) * time_step
    layer = particle_ghost_width(interp_order) * dl
    if distance <= layer:
        return False
    warnings.warn(
        f"{boundary_kind} boundary '{location}', population '{population}': in one time step "
        f"a particle moves up to (|V_n| + {nbr_vth:g} vth_n) dt = {distance:.6g}, more than the "
        f"particle ghost layer ({particle_ghost_width(interp_order)} cell(s) = {layer:.6g}). "
        f"The faster particles are missing beyond the face: the flux through it will be too "
        f"low. Use a smaller time step, a larger cell, or a higher interpolation order.",
        UserWarning,
        stacklevel=3,
    )
    return True


def check_ghost_layer_crossing(boundaries, time_step, dl, interp_order):
    """warn_if_particles_cross_the_ghost_layer for every population of every hybrid inflow
    face. Nothing to check without a fixed time step (adaptive time stepping)."""
    if time_step is None:
        return
    for location, bc in boundaries.items():
        if not isinstance(bc, SuperMagnetofastHybridInflowBoundary):
            continue
        normal = _BOUNDARY_NORMAL_INDEX[location[0]]
        for name, pop in bc.populations.items():
            warn_if_particles_cross_the_ghost_layer(
                location,
                name,
                pop["velocity"][normal],
                pop["vth"][normal],
                time_step,
                dl[normal],
                interp_order,
            )


@dataclass
class SuperMagnetofastInflowBoundary(Boundary):
    type = "super-magnetofast-inflow"
    models = frozenset({"MHDModel"})
    density: object
    pressure: object
    velocity: object
    B: object
    location: InitVar[str]
    ndim: InitVar[int]

    def __post_init__(self, location, ndim):
        self.density = _normalize_inflow_scalar(
            location, "density", self.density, ndim, positive=True
        )
        self.pressure = _normalize_inflow_scalar(
            location, "pressure", self.pressure, ndim, positive=True
        )
        self.velocity = _normalize_inflow_velocity(location, self.velocity, ndim)
        self.B = _normalize_inflow_vector(location, "B", self.B, ndim)

    def populate_dict(self, dp, bc_path, ndim):
        super().populate_dict(dp, bc_path, ndim)
        dp.add_double(f"{bc_path}/density", self.density)
        dp.add_double(f"{bc_path}/pressure", self.pressure)
        _add_inflow_vector(dp, bc_path, "velocity", self.velocity)
        _add_inflow_vector(dp, bc_path, "B", self.B)


def _normalize_thermal_velocity(location, vth, ndim):
    """Return the thermal velocity as a (vthx, vthy, vthz) tuple of non-negative floats."""
    v = _normalize_inflow_vector(location, "vth", vth, ndim)
    if any(c < 0 for c in v):
        raise ValueError(
            f"'vth' at inflow boundary '{location}' must have non-negative components, "
            f"got {vth!r}"
        )
    return v


def _normalize_inflow_population(location, name, pop, face_velocity, ndim):
    """Return the wind of one population as a dict {density, velocity, vth}.

    'density' and 'vth' are required. 'velocity' is the population's own velocity; without it,
    the population moves with the face velocity (SuperMagnetofastHybridInflowBoundary checks
    that one of the two is given).
    """
    if not isinstance(name, str):
        raise TypeError(
            f"population names at inflow boundary '{location}' must be strings, got {name!r}"
        )
    if not isinstance(pop, dict):
        raise TypeError(
            f"population '{name}' at inflow boundary '{location}' must be a dict, got {pop!r}"
        )

    allowed = ("density", "vth", "velocity")
    unexpected = [key for key in pop if key not in allowed]
    if unexpected:
        raise ValueError(
            f"population '{name}' at inflow boundary '{location}' does not take "
            f"{unexpected}; expected keys: {list(allowed)}"
        )
    for key in ("density", "vth"):
        if key not in pop:
            raise KeyError(
                f"population '{name}' at inflow boundary '{location}' requires '{key}'"
            )

    velocity = pop.get("velocity")
    return {
        "density": _normalize_inflow_scalar(
            location, f"{name}/density", pop["density"], ndim, positive=True
        ),
        "velocity": face_velocity
        if velocity is None
        else _normalize_inflow_velocity(location, velocity, ndim, thermal_source=True),
        "vth": _normalize_thermal_velocity(location, pop["vth"], ndim),
    }


@dataclass
class SuperMagnetofastHybridInflowBoundary(Boundary):
    """Inflow of a drifting Maxwellian plasma into a hybrid simulation.

    'populations' gives the wind of each population that enters through the face, for
    example {"protons": {"density": 1.0, "vth": [...]}, "alpha": {...}}. Each one takes a
    'density' and a 'vth'. Particles of these populations are drawn beyond the face and
    enter the domain.

    The velocity of the wind is given in ONE of two ways, never both, never a mix:
      - the face 'velocity': every population moves at it;
      - a 'velocity' for every population, and no face 'velocity'.

    B is imposed, and E = -V_q x B, with V_q = sum q n V / sum q n the charge-weighted velocity
    of the wind populations (computed in C++, where the charges are known): the electron
    velocity of Ohm's law in a uniform wind. With the face velocity, V_q is that velocity.

    Super-magnetofast: these are the field conditions of super-magnetofast-inflow (MHD). They
    are right only while the wind is faster than the fast wave. A slower wind piles B up
    against the fixed ghost B and the run blows up. Only the field conditions depend on that;
    the particle inflow does not.

    Populations that are not listed do not enter: for them the face is open, their
    particles leave freely.

    'mask_layer' (optional): a layer where the tangential part of B - B0 is damped, so the waves
    going back toward the face fade out (see normalize_mask_layer).
    """

    type = "super-magnetofast-hybrid-inflow"
    models = frozenset({"HybridModel"})
    B: object
    populations: object
    location: InitVar[str]
    ndim: InitVar[int]
    velocity: object = None  # optional: see the class docstring
    mask_layer: object = None  # optional: see normalize_mask_layer

    def __post_init__(self, location, ndim):
        if self.mask_layer is not None:
            self.mask_layer = normalize_mask_layer(location, self.mask_layer)
        if self.velocity is not None:
            self.velocity = _normalize_inflow_velocity(
                location, self.velocity, ndim, thermal_source=True
            )
        self.B = _normalize_inflow_vector(location, "B", self.B, ndim)

        if not isinstance(self.populations, dict) or not self.populations:
            raise ValueError(
                f"'populations' at inflow boundary '{location}' must be a non-empty dict "
                f"{{population name: {{density, vth[, velocity]}}}}, got {self.populations!r}"
            )
        with_velocity = [
            name
            for name, pop in self.populations.items()
            if isinstance(pop, dict) and "velocity" in pop
        ]
        if self.velocity is not None and with_velocity:
            raise ValueError(
                f"inflow boundary '{location}': give the face 'velocity' or a 'velocity' for "
                f"every population, not both (populations with one: {with_velocity})"
            )
        if self.velocity is None and len(with_velocity) != len(self.populations):
            missing = [name for name in self.populations if name not in with_velocity]
            raise ValueError(
                f"inflow boundary '{location}': without a face 'velocity', every population "
                f"needs its own 'velocity'; missing for {missing}"
            )
        self.populations = {
            name: _normalize_inflow_population(location, name, pop, self.velocity, ndim)
            for name, pop in self.populations.items()
        }

    def populate_dict(self, dp, bc_path, ndim):
        super().populate_dict(dp, bc_path, ndim)
        _add_inflow_vector(dp, bc_path, "B", self.B)
        # one velocity per population: C++ computes the velocity of E from them
        for name, pop in self.populations.items():
            pop_path = f"{bc_path}/populations/{name}"
            dp.add_double(f"{pop_path}/density", pop["density"])
            _add_inflow_vector(dp, pop_path, "velocity", pop["velocity"])
            _add_inflow_vector(dp, pop_path, "vth", pop["vth"])


# ------------------------------------------------------------------------------

# this dict fills itself automatically once a Boundary's subclass
# has been declared with it type attribute
_type_to_class = {
    el.type: el
    for el in globals().values()
    if isinstance(el, type) and issubclass(el, Boundary) and el is not Boundary
}


def resolve_boundaries(ndim, **kwargs):
    all_directions = ["x", "y", "z"][:ndim]
    sides = ("lower", "upper")

    all_boundary_locations = [
        f"{direction}{side}" for side in sides for direction in all_directions
    ]
    raw = kwargs.get("domain_boundaries", {})
    if not isinstance(raw, dict):
        raise TypeError("A dict should be passed to argument 'domain_boundaries'")

    for location in raw:
        if location not in all_boundary_locations:
            raise ValueError(
                f"Wrong boundary name {location}: should belong to {all_boundary_locations}"
            )

    periodicities = []
    for direction in all_directions:
        given = [f"{direction}{side}" in raw for side in sides]
        if any(given) and not all(given):
            missing = [f"{direction}{side}" for side, g in zip(sides, given) if not g]
            raise ValueError(
                f"Direction '{direction}' is physical since one of its boundaries is given in "
                f"'domain_boundaries', but {missing[0]} is missing"
            )
        periodicities.append(not all(given))

    model_options = phare_utilities.listify(kwargs.get("model_options", "HybridModel"))

    user_types = tuple(t for t in _type_to_class if t != "none")
    resolved = {}
    for location in all_boundary_locations:
        if location not in raw:
            resolved[location] = NoneBoundary()
            continue

        bc = raw[location]
        if not isinstance(bc, dict):
            raise TypeError(
                f"A dict should be passed to the boundary {location} for specifying a "
                f"boundary condition"
            )
        if "type" not in bc:
            raise KeyError(
                f"No key 'type' found in the domain_boundaries dict passed to {location}"
            )
        boundary_type = bc["type"]
        if boundary_type not in user_types:
            raise ValueError(
                f"Boundary type {boundary_type} is not valid: it should belong to {user_types}"
            )

        ctor = _type_to_class[boundary_type]
        if not ctor.models.intersection(model_options):
            raise ValueError(
                f"Boundary type '{boundary_type}' at '{location}' is only supported by "
                f"{sorted(ctor.models)}; got model_options={model_options}"
            )
        params = {key: val for key, val in bc.items() if key != "type"}
        expected = [field.name for field in fields(ctor)]

        unexpected = [key for key in params if key not in expected]
        if unexpected:
            raise ValueError(
                f"Boundary type '{boundary_type}' at '{location}' does not take "
                f"{unexpected}; expected keys: {expected}"
            )
        required = [field.name for field in fields(ctor) if field.default is MISSING]
        for key in required:
            if key not in params:
                raise KeyError(
                    f"Boundary type '{boundary_type}' at '{location}' requires '{key}'"
                )

        # some Boundary subclass needs to be passed location and ndim at construct, see
        # SuperMagnetofastInflowBoundary for instance
        if "location" in signature(ctor).parameters:
            resolved[location] = ctor(**params, location=location, ndim=ndim)
        else:
            resolved[location] = ctor(**params)

        # the damping layer acts in the hybrid Ohm's law only
        if getattr(resolved[location], "damping_layer", None) is not None:
            if "HybridModel" not in model_options:
                raise ValueError(
                    f"'damping_layer' at '{location}' is only supported by the HybridModel; "
                    f"got model_options={model_options}"
                )

    return periodicities, resolved


def check_inflow_normal_b(sim, b_functions, rtol=1e-6):
    """On every inflow face (super-magnetofast-inflow, super-magnetofast-hybrid-inflow), the
    initial normal magnetic field must equal the normal component of the boundary B, at every
    cell centre of the face. The face keeps the normal B of the initial state (its ghosts are filled
    divergence-free): a different B_n in the inflow would be a jump of B_n, so div B != 0.

    b_functions: the initial (bx, by, bz) functions of the model. Raises ValueError.
    """
    import numpy as np

    domain = sim.simulation_domain()
    for location, bc in sim.domain_boundaries.items():
        if not isinstance(
            bc, (SuperMagnetofastInflowBoundary, SuperMagnetofastHybridInflowBoundary)
        ):
            continue

        normal = "xyz".index(location[0])
        face = 0.0 if location[1:] == "lower" else domain[normal]
        axes = [
            (
                np.array([face])
                if idir == normal
                else (np.arange(sim.cells[idir]) + 0.5) * sim.dl[idir]
            )
            for idir in range(sim.ndim)
        ]
        coords = [c.ravel() for c in np.meshgrid(*axes, indexing="ij")]
        bn = np.broadcast_to(
            np.asarray(b_functions[normal](*coords), dtype=float), coords[0].shape
        )

        expected = bc.B[normal]
        scale = np.linalg.norm(bc.B) or 1.0
        deviation = np.abs(bn - expected)
        if not np.all(deviation <= rtol * scale):
            raise ValueError(
                f"the initial {'xyz'[normal]} magnetic field on the inflow boundary "
                f"'{location}' must equal the boundary value B[{normal}]={expected}, since "
                f"the normal magnetic field stays at its initial value on an inflow face; "
                f"max deviation {np.max(deviation)}"
            )


def check_wind_populations_exist(sim, model_populations):
    """Every population listed in the 'populations' of a super-magnetofast-hybrid-inflow face
    must be a population of the model. Called when the model is declared (the boundaries are
    read before the model exists). A typo would otherwise reach C++, which refuses it too
    (safety net for dicts written by hand). Raises ValueError naming the face, the name and the
    model's populations."""
    for location, bc in sim.domain_boundaries.items():
        if not isinstance(bc, SuperMagnetofastHybridInflowBoundary):
            continue
        for name in bc.populations:
            if name not in model_populations:
                raise ValueError(
                    f"{location} super-magnetofast-hybrid-inflow lists population '{name}', "
                    f"which the model does not have "
                    f"(model populations: {', '.join(model_populations)})."
                )


def _add_inflow_vector(dp, bc_path, key, vec):
    """Serialise a prescribed inflow 3-vector, one double per component."""
    for axis, c in zip("xyz", list(vec), strict=True):
        dp.add_double(f"{bc_path}/{key}/{axis}", c)


def check_damping_layers(boundaries, cells):
    """Refuse a damping layer thicker than the domain, and the layers of two opposite faces that
    overlap (together thicker than the domain along their direction): no undamped region would be
    left, almost surely a typo."""
    thickness = {}
    for location, bc in (boundaries or {}).items():
        layer = getattr(bc, "damping_layer", None)
        if layer is None:
            continue
        d = _BOUNDARY_NORMAL_INDEX[location[0]]
        if layer["thickness"] > cells[d]:
            raise ValueError(
                f"the damping layer at '{location}' is {layer['thickness']} cells thick, but "
                f"the domain has only {cells[d]} cells along {location[0]}"
            )
        thickness[location] = layer["thickness"]
    for axis in "xyz":
        lower, upper = thickness.get(f"{axis}lower"), thickness.get(f"{axis}upper")
        d = _BOUNDARY_NORMAL_INDEX[axis]
        if lower is not None and upper is not None and lower + upper > cells[d]:
            raise ValueError(
                f"the damping layers at '{axis}lower' ({lower} cells) and '{axis}upper' "
                f"({upper} cells) overlap: the domain has only {cells[d]} cells along {axis}"
            )


def warn_if_outflow_with_refinement(boundaries, model_options, max_nbr_levels):
    """Warn when a hybrid run has open (outflow) faces and more than one level: the outflow
    completes the face nodes of the moments on level 0 only, so refined patches on the face keep
    half-empty face nodes. Returns True if it warned."""
    import warnings

    if max_nbr_levels <= 1 or "HybridModel" not in model_options:
        return False
    faces = [loc for loc, bc in (boundaries or {}).items() if bc.type == OpenBoundary.type]
    if not faces:
        return False
    warnings.warn(
        f"open (outflow) faces {faces} with max_nbr_levels = {max_nbr_levels}: the hybrid "
        f"outflow completes the moments at the face nodes on level 0 only; refined patches on "
        f"these faces keep half-empty face nodes (n and the flux about halved at the face)",
        stacklevel=2,
    )
    return True


def damping_layers(sim):
    """The damping layers of the faces, as Ohm reads them: per layer the direction (0, 1, 2),
    the side, the position of the face, the thickness (lengths: the AMR index 0 of the domain is
    at 0, as in GridLayout::fieldNodeCoordinates), eta_max, nu_max."""
    check_damping_layers(sim.domain_boundaries, sim.cells)
    layers = []
    for location, bc in (sim.domain_boundaries or {}).items():
        layer = getattr(bc, "damping_layer", None)
        if layer is None:
            continue
        d = _BOUNDARY_NORMAL_INDEX[location[0]]
        lower = location.endswith("lower")
        layers.append(
            {
                "direction": d,
                "lower": lower,
                "face": 0.0 if lower else sim.cells[d] * sim.dl[d],
                "thickness": layer["thickness"] * sim.dl[d],
                "eta_max": layer["eta_max"],
                "nu_max": layer["nu_max"],
            }
        )
    return layers


def mask_layers(sim):
    """The mask layers of the hybrid inflow faces, as the hybrid solver reads them: per layer the
    direction (0, 1, 2), the side, the position of the face, the thickness (lengths, from the
    AMR index 0 of the domain), the strength and B0 (the face's B)."""
    layers = []
    for location, bc in (sim.domain_boundaries or {}).items():
        layer = getattr(bc, "mask_layer", None)
        if layer is None:
            continue
        d = _BOUNDARY_NORMAL_INDEX[location[0]]
        if layer["thickness"] > sim.cells[d]:
            raise ValueError(
                f"the mask layer at '{location}' is {layer['thickness']} cells thick, but "
                f"the domain has only {sim.cells[d]} cells along {location[0]}"
            )
        lower = location.endswith("lower")
        layers.append(
            {
                "direction": d,
                "lower": lower,
                "face": 0.0 if lower else sim.cells[d] * sim.dl[d],
                "thickness": layer["thickness"] * sim.dl[d],
                "strength": layer["strength"],
                "B0": tuple(bc.B),
                # wind of each population, when the ions are masked too
                "winds": (
                    {
                        name: {"density": pop["density"], "velocity": tuple(pop["velocity"])}
                        for name, pop in bc.populations.items()
                    }
                    if layer.get("ions", False)
                    else {}
                ),
            }
        )
    return layers


def warn_if_damping_layer_unstable(
    boundaries, time_step, dl, eta, nu, eta_limit=0.003, nu_limit=2.0
):
    """Warn when η or ν at a face with a damping layer (background + layer maximum) may make the
    run unstable on level 0.

    η: measured limit, not the diffusion estimate. A uniform η blew up a 2D periodic box (dx 0.2,
    flow along B, ppc 100) at η dt/dx² = 0.0063 and was stable at 0.0031 (kaa, 2026-11-30), 40
    times below the explicit diffusion limit: warn above

        η dt / min(dx)²  >  0.003       (one 2D data set: a rough bound)

    ν: explicit hyper-diffusion estimate for a forward-Euler-like step, only a necessary
    condition (PHARE's predictor-corrector is not forward Euler; stable at 1.6 and 2 on kaa):

        ν dt (Σ 4/dx²)²  >  2

    Each finer level halves dx and dt: η gets 2 times closer to its limit, ν 8 times (4 times less
    in hyper_mode "spatial", which divides ν by 4 per level). Returns True if it warned."""
    import warnings

    if time_step is None:
        return False
    k2 = sum(4.0 / d**2 for d in dl)
    warned = False
    for location, bc in (boundaries or {}).items():
        layer = getattr(bc, "damping_layer", None)
        if layer is None:
            continue
        eta_face = eta + layer["eta_max"]
        nu_face = nu + layer["nu_max"]
        for name, value, number, limit, what in (
            (
                "η",
                eta_face,
                eta_face * time_step / min(dl) ** 2,
                eta_limit,
                "η dt/dx² above the measured limit",
            ),
            (
                "ν",
                nu_face,
                nu_face * time_step * k2 * k2,
                nu_limit,
                "ν dt (Σ4/dx²)² above the explicit hyper-diffusion estimate",
            ),
        ):
            if number > limit:
                warnings.warn(
                    f"damping layer at '{location}': {name} = {value:g} at the face gives "
                    f"{what}: {number:.2g} > {limit:g} (dt = {time_step:g}, dl = {list(dl)}). "
                    f"The run may blow up: lower the maximum, or dt",
                    stacklevel=2,
                )
                warned = True
    return warned
