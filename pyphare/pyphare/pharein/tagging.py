import math
import numbers
from dataclasses import dataclass, field
from typing import ClassVar

import numpy as np

_TAGGING_PATH = "simulation/AMR/refinement/tagging/"

# denoise default on hybrid levels: a tag is kept if at least this many cells of its 3^ndim block
# are tagged, the thinnest footprint still told apart from noise (1D a pair, 2D a band's tip and
# the row behind it, 3D a sheet one cell thick). Off on MHD levels, whose thin fronts it could erase
_HYBRID_DENOISE = {1: 2, 2: 4, 3: 7}


def _is_count(value):
    """An integer >= 0; a bool is an int to Python but not a count."""
    return (
        isinstance(value, numbers.Integral)
        and not isinstance(value, bool)
        and value >= 0
    )


_NOT_AVAILABLE = {
    "J",
    "Jx",
    "Jy",
    "Jz",
    "E",
    "Ex",
    "Ey",
    "Ez",
    "V",
    "Vx",
    "Vy",
    "Vz",
    "P",
    "velocity",
    "pressure",
    "bulkVel",
    "massDensity",
    "chargeDensity",
}


# where a quantity may tag, whatever the method
_LIMIT_KEYS = ("region", "finest_level")


@dataclass
class Region:
    """Where a quantity may tag: a box in physical coordinates, corners included."""

    lower: tuple[float, ...]
    upper: tuple[float, ...]

    @classmethod
    def read(cls, name, corners):
        if not isinstance(corners, (list, tuple)) or len(corners) != 2:
            raise TypeError(
                f"Error: tagging quantity '{name}': region must be (lower, upper), two points,"
                f" got {corners!r}"
            )
        lower, upper = (cls._coordinates(name, corner) for corner in corners)
        lower_is_below_upper = len(lower) == len(upper) and all(
            low < high for low, high in zip(lower, upper)
        )
        if not lower_is_below_upper:
            raise ValueError(
                f"Error: tagging quantity '{name}': the lower corner of its region must be"
                f" below the upper one in every direction, got {lower} and {upper}"
            )
        return cls(lower, upper)

    @staticmethod
    def _coordinates(name, corner):
        """In 1D a corner may be a number alone."""
        if not isinstance(corner, (list, tuple, np.ndarray)):
            corner = (corner,)
        return tuple(_as_float(name, "region", coordinate) for coordinate in corner)

    def populate_dict(self, dp, path):
        for corner in ("lower", "upper"):
            for axis, coordinate in zip("xyz", getattr(self, corner)):
                dp.add_double(f"{path}/{corner}/{axis}", coordinate)


@dataclass
class Tagging:
    method = None
    quantity_parameters: ClassVar[dict[str, float | None]] = {}

    quantities: list[tuple[str, dict[str, float]]]
    denoise: int | None = None  # None: the model's default
    # the limits of the quantities that have some
    regions: dict[str, Region] = field(default_factory=dict)
    finest_levels: dict[str, int] = field(default_factory=dict)

    @classmethod
    def check_parameters(cls, name, parameters):
        pass

    # the type is checked when the spec is read; the upper bound needs ndim
    def check_denoise(self, ndim):
        cells_in_block = 3**ndim
        if self.denoise is not None and self.denoise > cells_in_block:
            raise ValueError(
                f"Error: tagging 'denoise' must be <= {cells_in_block} (3^ndim) in {ndim}D,"
                f" got {self.denoise}"
            )

    def check_regions(self, ndim):
        for name, region in self.regions.items():
            if len(region.lower) != ndim:
                raise ValueError(
                    f"Error: tagging quantity '{name}': the corners of its region have"
                    f" {len(region.lower)} coordinates in a {ndim}D simulation"
                )

    def denoise_for(self, model, ndim):
        if self.denoise is not None:
            return self.denoise
        return _HYBRID_DENOISE[ndim] if model == "hybrid" else 0

    def populate_dict(self, dp):
        dp.add_int(_TAGGING_PATH + "nbr_quantities", len(self.quantities))
        for i, (name, parameters) in enumerate(self.quantities):
            dp.add_string(f"{_TAGGING_PATH}Q{i}/name", name)
            for key, value in parameters.items():
                dp.add_double(f"{_TAGGING_PATH}Q{i}/{key}", value)
            if name in self.regions:
                self.regions[name].populate_dict(dp, f"{_TAGGING_PATH}Q{i}/region")
            if name in self.finest_levels:
                dp.add_int(f"{_TAGGING_PATH}Q{i}/finest_level", self.finest_levels[name])


@dataclass
class DefaultTagging(Tagging):
    method = "default"


@dataclass
class LohnerTagging(Tagging):
    quantity_parameters: ClassVar[dict[str, float | None]] = {
        "reltol": 0.01,
        "ref_magnitude": 1e-8,
    }

    @classmethod
    def check_parameters(cls, name, parameters):
        for key in ("reltol", "ref_magnitude"):
            if not parameters[key] >= 0:
                raise ValueError(
                    f"Error: tagging quantity '{name}': {key} must be >= 0,"
                    f" got {parameters[key]}"
                )


@dataclass
class LohnerPerDirectionTagging(LohnerTagging):
    method = "lohner-per-direction"


@dataclass
class LohnerCrossDerivativesTagging(LohnerTagging):
    method = "lohner-cross-derivatives"


@dataclass
class GradientScaleTagging(Tagging):
    method = "gradient-scale"
    quantity_parameters: ClassVar[dict[str, float | None]] = {"ref_magnitude": None}

    @classmethod
    def check_parameters(cls, name, parameters):
        if not parameters["ref_magnitude"] > 0:
            raise ValueError(
                f"Error: tagging quantity '{name}': ref_magnitude must be > 0,"
                f" got {parameters['ref_magnitude']}"
            )


_TAGGERS = {
    "default": DefaultTagging,
    "lohner-per-direction": LohnerPerDirectionTagging,
    "lohner-cross-derivatives": LohnerCrossDerivativesTagging,
    "gradient-scale": GradientScaleTagging,
}


def _as_float(name, key, value):
    if isinstance(value, bool) or not isinstance(value, numbers.Real):
        raise TypeError(
            f"Error: tagging quantity '{name}': {key} must be a number, got {value!r}"
        )
    if not math.isfinite(value):
        raise ValueError(
            f"Error: tagging quantity '{name}': {key} must be finite, got {value!r}"
        )
    return float(value)


def _quantity_parameters(cls, name, spec):
    # the limits are accepted too, but were taken out by _split_limits: only the message names them
    allowed = {"threshold", *cls.quantity_parameters}
    if not isinstance(spec, dict):
        spec = {"threshold": spec}
    unknown = set(spec) - allowed
    if unknown:
        raise ValueError(
            f"Error: invalid keys {sorted(unknown)} for tagging quantity '{name}'"
            f" with method '{cls.method}', expected keys among {sorted(allowed | set(_LIMIT_KEYS))}"
        )
    required = {"threshold"} | {
        key for key, default in cls.quantity_parameters.items() if default is None
    }
    missing = sorted(required - set(spec))
    if missing:
        raise ValueError(
            f"Error: tagging quantity '{name}' needs {missing} with method '{cls.method}'"
        )
    parameters = {**cls.quantity_parameters, **spec}
    parameters = {
        key: _as_float(name, key, parameters[key])
        for key in ("threshold", *cls.quantity_parameters)
    }
    cls.check_parameters(name, parameters)
    return parameters


def _split_limits(quantity_spec):
    """What the criterion reads, and the limits of the quantity: they belong to every method, not to
    the parameters of one."""
    if not isinstance(quantity_spec, dict):
        return quantity_spec, {}
    limits = {key: quantity_spec[key] for key in _LIMIT_KEYS if key in quantity_spec}
    criterion_spec = {
        key: value for key, value in quantity_spec.items() if key not in _LIMIT_KEYS
    }
    return criterion_spec, limits


def _as_finest_level(name, value):
    if not _is_count(value) or value < 1:
        raise ValueError(
            f"Error: tagging quantity '{name}': finest_level must be an integer >= 1,"
            f" got {value!r}"
        )
    return int(value)


def _list_entry(entry):
    if (
        isinstance(entry, (str, bytes))
        or not isinstance(entry, (list, tuple))
        or len(entry) != 2
        or not isinstance(entry[0], str)
    ):
        raise TypeError(
            "Error: tagging 'quantities' list entries must be"
            f" (name, threshold or dict) pairs, got {entry!r}"
        )
    return entry[0], entry[1]


def resolve_tagging(**kwargs):
    if kwargs.get("refinement", "boxes") != "tagging":
        if kwargs.get("tagging", None) is not None:
            raise ValueError(
                "Error: a 'tagging' configuration was provided but refinement is not"
                " 'tagging'; set refinement='tagging' to enable it (or drop the 'tagging' kwarg)"
            )
        return None

    threshold = kwargs.get("tagging_threshold", 0.1)
    if threshold is None:
        threshold = 0.1
    if isinstance(threshold, bool) or not isinstance(threshold, numbers.Real):
        raise TypeError(f"Error: tagging_threshold must be a number, got {threshold!r}")

    spec = kwargs.get("tagging", None)
    if spec is None:
        spec = {}
    if not isinstance(spec, dict):
        raise TypeError(
            "Error: 'tagging' must be a dict {'method':..., 'quantities':...}"
        )

    valid_spec_keys = {"method", "quantities", "denoise"}
    unknown_keys = set(spec) - valid_spec_keys
    if unknown_keys:
        raise ValueError(
            f"Error: unknown tagging keys {sorted(unknown_keys)},"
            f" expected among {sorted(valid_spec_keys)}"
        )

    method = spec.get("method", "default")
    if method not in _TAGGERS:
        raise ValueError(
            f"Error: invalid tagging method '{method}', expected one of {tuple(_TAGGERS)}"
        )
    cls = _TAGGERS[method]

    quantities = spec.get("quantities", None)
    if quantities:
        if isinstance(quantities, dict):
            quantities = [(str(name), value) for name, value in quantities.items()]
        else:
            quantities = [_list_entry(entry) for entry in quantities]
        names = [name for name, _ in quantities]
        duplicates = sorted({name for name in names if names.count(name) > 1})
        if duplicates:
            raise ValueError(
                f"Error: tagging quantities {duplicates} given more than once"
            )
    else:
        required = sorted(k for k, v in cls.quantity_parameters.items() if v is None)
        if required:
            raise ValueError(
                f"Error: tagging method '{method}' needs explicit 'quantities',"
                f" each with its {required}"
            )
        quantities = [("B", threshold)]

    not_available = [name for name, _ in quantities if name in _NOT_AVAILABLE]
    if not_available:
        raise ValueError(
            f"Error: tagging quantities {not_available} are not available for tagging yet"
        )

    denoise = spec.get("denoise")
    if denoise is not None and not _is_count(denoise):
        raise ValueError(
            f"Error: tagging 'denoise' must be an integer >= 0 (0 = off), got {denoise!r}"
        )

    quantity_parameters, regions, finest_levels = [], {}, {}
    for name, quantity_spec in quantities:
        criterion_spec, limits = _split_limits(quantity_spec)
        parameters = _quantity_parameters(cls, name, criterion_spec)
        quantity_parameters.append((name, parameters))
        if limits.get("region") is not None:
            regions[name] = Region.read(name, limits["region"])
        if limits.get("finest_level") is not None:
            finest_levels[name] = _as_finest_level(name, limits["finest_level"])

    return cls(
        quantities=quantity_parameters,
        denoise=denoise,
        regions=regions,
        finest_levels=finest_levels,
    )
