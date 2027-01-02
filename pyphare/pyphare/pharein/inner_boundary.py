import math
import numbers
from dataclasses import dataclass

from pyphare.core import phare_utilities

_condition_types = ("fixed-state", "fixed-density", "field-aligned")
_shapes = ("sphere",)
_electric_fields = ("zero", "antisymmetric")
_parallel_velocities = ("zero-gradient", "flux-tube", "zero-normal")
_keys = {
    "name",
    "shape",
    "center",
    "radius",
    "condition_type",
    "density",
    "pressure",
    "electric_field",
    "parallel_velocity",
    "max_level",
    "hall_cutoff",
}
_safe_state_keys = {"density", "pressure", "velocity", "B1"}
_hall_cutoff_keys = {"radius", "taper"}


def _positive(name, value):
    value = float(value)
    if not math.isfinite(value) or value <= 0:
        raise ValueError(
            f"Error: inner_boundary '{name}' must be finite and > 0, got {value}"
        )
    return value


def _non_negative_int(name, value):
    if isinstance(value, bool) or not isinstance(value, numbers.Integral) or value < 0:
        raise ValueError(
            f"Error: inner_boundary {name} must be a non-negative integer, got {value!r}"
        )
    return int(value)


def _vec3(name, value):
    values = [float(v) for v in phare_utilities.listify(value)]
    if len(values) == 1:
        values = values * 3
    if len(values) != 3:
        raise ValueError(
            f"Error: inner_boundary inactive_safe_state '{name}' must be a scalar or a 3-list"
        )
    return tuple(values)


@dataclass(frozen=True)
class InactiveSafeState:
    density: float = 1.0
    pressure: float = 1.0
    velocity: tuple = (0.0, 0.0, 0.0)
    B1: tuple = (0.0, 0.0, 0.0)


@dataclass(frozen=True)
class HallCutoff:
    radius: float
    taper: float = 0.0


@dataclass(frozen=True)
class InnerBoundary:
    name: str
    center: tuple
    radius: float
    density: float
    pressure: float | None
    safe_state: InactiveSafeState
    shape: str = "sphere"
    condition_type: str = "fixed-state"
    electric_field: str = "zero"
    parallel_velocity: str = "zero-gradient"
    max_level: int | None = None
    hall_cutoff: HallCutoff | None = None

    def populate_dict(self, dp):
        base = "simulation/inner_boundary"
        dp.add_string(f"{base}/name", self.name)
        dp.add_string(f"{base}/shape", self.shape)
        dp.add_string(f"{base}/condition_type", self.condition_type)
        dp.add_string(f"{base}/electric_field", self.electric_field)
        dp.add_string(f"{base}/parallel_velocity", self.parallel_velocity)
        dp.add_array_as_vector(f"{base}/center", list(self.center))
        dp.add_double(f"{base}/radius", self.radius)
        dp.add_double(f"{base}/density", self.density)
        if self.pressure is not None:
            dp.add_double(f"{base}/pressure", self.pressure)
        if self.max_level is not None:
            dp.add_int(f"{base}/max_level", self.max_level)
        if self.hall_cutoff is not None:
            dp.add_double(f"{base}/hall_cutoff/radius", self.hall_cutoff.radius)
            dp.add_double(f"{base}/hall_cutoff/taper", self.hall_cutoff.taper)

        safe = f"{base}/inactive_safe_state"
        dp.add_double(f"{safe}/density", self.safe_state.density)
        dp.add_double(f"{safe}/pressure", self.safe_state.pressure)
        for c, v in zip("xyz", self.safe_state.velocity):
            dp.add_double(f"{safe}/velocity/{c}", v)
        for c, v in zip("xyz", self.safe_state.B1):
            dp.add_double(f"{safe}/B1/{c}", v)


def _resolve_safe_state(safe):
    if not isinstance(safe, dict):
        raise TypeError("Error: inner_boundary 'inactive_safe_state' must be a dict")
    unknown = set(safe) - _safe_state_keys
    if unknown:
        raise ValueError(
            f"Error: invalid inner_boundary inactive_safe_state keys {sorted(unknown)}, "
            f"valid keys are {sorted(_safe_state_keys)}"
        )
    return InactiveSafeState(
        density=_positive("inactive_safe_state density", safe.get("density", 1.0)),
        pressure=_positive("inactive_safe_state pressure", safe.get("pressure", 1.0)),
        velocity=_vec3("velocity", safe.get("velocity", 0.0)),
        B1=_vec3("B1", safe.get("B1", 0.0)),
    )


def _resolve_hall_cutoff(cutoff):
    if not isinstance(cutoff, dict):
        raise TypeError("Error: inner_boundary 'hall_cutoff' must be a dict")
    unknown = set(cutoff) - _hall_cutoff_keys
    if unknown:
        raise ValueError(
            f"Error: invalid inner_boundary hall_cutoff keys {sorted(unknown)}, "
            f"valid keys are {sorted(_hall_cutoff_keys)}"
        )
    if "radius" not in cutoff:
        raise ValueError("Error: inner_boundary hall_cutoff requires 'radius'")
    taper = float(cutoff.get("taper", 0.0))
    if not math.isfinite(taper) or taper < 0:
        raise ValueError(
            f"Error: inner_boundary hall_cutoff taper must be finite and >= 0, got {taper}"
        )
    return HallCutoff(
        radius=_positive("hall_cutoff radius", cutoff["radius"]), taper=taper
    )


def _is_outside_domain(center, radius, domain_size):
    nearest_in_domain = [min(max(c, 0.0), size) for c, size in zip(center, domain_size)]
    return math.dist(center, nearest_in_domain) >= radius


def resolve_inner_boundary(ndim, **kwargs):
    ib = kwargs.get("inner_boundary")
    if ib is None:
        return None
    if not isinstance(ib, dict):
        raise TypeError("Error: inner_boundary must be a dict")

    model_options = phare_utilities.listify(kwargs.get("model_options", "HybridModel"))
    if "MHDModel" not in model_options:
        raise ValueError(
            "Error: inner_boundary is only supported by the MHDModel; "
            f"got model_options={model_options}"
        )

    unknown = set(ib) - _keys - {"inactive_safe_state"}
    if unknown:
        raise ValueError(f"Error: invalid inner_boundary keys {sorted(unknown)}")

    condition_type = ib.get("condition_type", "fixed-state")
    required = ["name", "shape", "center", "radius", "density"]
    if condition_type != "fixed-density":
        required.append("pressure")
    for key in required:
        if key not in ib:
            raise ValueError(f"Error: inner_boundary requires '{key}'")
    if condition_type == "fixed-density" and "pressure" in ib:
        raise ValueError(
            "Error: inner_boundary condition_type 'fixed-density' does not take 'pressure'"
        )

    if ib["shape"] not in _shapes:
        raise ValueError(
            f"Error: inner_boundary shape '{ib['shape']}' is invalid, valid shapes are {_shapes}"
        )

    if condition_type not in _condition_types:
        raise ValueError(
            f"Error: inner_boundary condition_type '{condition_type}' is invalid, "
            f"valid types are {_condition_types}"
        )

    electric_field = ib.get("electric_field", "zero")
    if electric_field not in _electric_fields:
        raise ValueError(
            f"Error: inner_boundary electric_field '{electric_field}' is invalid, "
            f"valid values are {_electric_fields}"
        )

    parallel_velocity = ib.get("parallel_velocity", "zero-gradient")
    if parallel_velocity not in _parallel_velocities:
        raise ValueError(
            f"Error: inner_boundary parallel_velocity '{parallel_velocity}' is invalid, "
            f"valid values are {_parallel_velocities}"
        )
    if "parallel_velocity" in ib and condition_type != "field-aligned":
        raise ValueError(
            "Error: inner_boundary parallel_velocity requires condition_type 'field-aligned'"
        )
    if parallel_velocity == "zero-normal" and electric_field != "zero":
        raise ValueError(
            "Error: inner_boundary parallel_velocity 'zero-normal' requires electric_field 'zero'"
        )

    center = tuple(float(v) for v in phare_utilities.listify(ib["center"]))
    if len(center) != ndim:
        raise ValueError(
            f"Error: inner_boundary center must have {ndim} coordinates, got {len(center)}"
        )
    radius = _positive("radius", ib["radius"])
    domain_size = [n * dl for n, dl in zip(kwargs["cells"], kwargs["dl"])]
    if _is_outside_domain(center, radius, domain_size):
        raise ValueError(
            f"Error: inner_boundary is outside the domain: center {center}, radius {radius}, "
            f"domain size {domain_size}"
        )

    return InnerBoundary(
        name=str(ib["name"]),
        center=center,
        radius=radius,
        density=_positive("density", ib["density"]),
        pressure=_positive("pressure", ib["pressure"]) if "pressure" in ib else None,
        safe_state=_resolve_safe_state(ib.get("inactive_safe_state", {})),
        condition_type=condition_type,
        electric_field=electric_field,
        parallel_velocity=parallel_velocity,
        max_level=(
            _non_negative_int("max_level", ib["max_level"])
            if "max_level" in ib
            else None
        ),
        hall_cutoff=(
            _resolve_hall_cutoff(ib["hall_cutoff"]) if "hall_cutoff" in ib else None
        ),
    )
