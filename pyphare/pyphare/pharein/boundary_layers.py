"""
The layers next to the faces of a hybrid simulation: 'damping_layer' of an open face,
'mask_layer' of an inflow face.

They are read with their face (read_damping_layer, read_mask_layer), checked against the mesh when
the Simulation is declared (check_layers), and given to C++ by damping_layers and mask_layers.
"""

import numbers

from ..core.phare_utilities import is_finite_number
from .face import Face


def _checked_thickness(location, layer_kind, layer, keys):
    """Check the keys of the `layer_kind` dict ('damping_layer', 'mask_layer') of a face and
    return its 'thickness': a whole number of level-0 cells >= 1."""
    if not isinstance(layer, dict):
        raise TypeError(
            f"'{layer_kind}' at '{location}' must be a dict with keys {keys}, got {layer!r}"
        )
    unexpected = [key for key in layer if key not in keys]
    if unexpected:
        raise ValueError(
            f"'{layer_kind}' at '{location}' does not take {unexpected}; expected keys: {keys}"
        )
    if "thickness" not in layer:
        raise KeyError(f"'{layer_kind}' at '{location}' requires 'thickness' (in cells)")
    thickness = layer["thickness"]
    if isinstance(thickness, bool) or not isinstance(thickness, numbers.Integral) or thickness < 1:
        raise ValueError(
            f"'thickness' of the {_in_words(layer_kind)} at '{location}' must be a whole "
            f"number of cells >= 1, got {thickness!r}"
        )
    return int(thickness)


def _in_words(layer_kind):
    return layer_kind.replace("_", " ")


def read_damping_layer(location, layer):
    """The 'damping_layer' of a face (hybrid only), near which Ohm's law damps the waves:

        {"thickness": cells, "eta_max": resistivity, "nu_max": hyper-resistivity}

    'thickness' is a whole number of level-0 cells (>= 1). 'eta_max' and 'nu_max' are added to
    the resistivity and the hyper-resistivity at the face, with the ramp max * (1 - d/L)^2 (d the
    distance to the face, L the thickness): 0 at the inner edge, the max at the face. Each
    defaults to 0, at least one must be > 0. Returns a dict with the three keys."""
    keys = ("thickness", "eta_max", "nu_max")
    checked = {"thickness": _checked_thickness(location, "damping_layer", layer, keys)}
    for key in ("eta_max", "nu_max"):
        value = layer.get(key, 0.0)
        if not is_finite_number(value) or value < 0:
            raise ValueError(
                f"'{key}' of the damping layer at '{location}' must be a finite number >= 0, "
                f"got {value!r}"
            )
        checked[key] = float(value)
    if checked["eta_max"] == 0.0 and checked["nu_max"] == 0.0:
        raise ValueError(
            f"the damping layer at '{location}' damps nothing: give 'eta_max' and/or 'nu_max' > 0"
        )
    return checked


def read_mask_layer(location, layer):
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
    keys = ("thickness", "strength", "ions")
    thickness = _checked_thickness(location, "mask_layer", layer, keys)
    strength = layer.get("strength", 0.01)
    if not is_finite_number(strength) or not 0 < strength <= 1:
        raise ValueError(
            f"'strength' of the mask layer at '{location}' must be a number in (0, 1], "
            f"got {strength!r}"
        )
    ions = layer.get("ions", False)
    if not isinstance(ions, bool):
        raise ValueError(
            f"'ions' of the mask layer at '{location}' must be True or False, got {ions!r}"
        )
    return {"thickness": thickness, "strength": float(strength), "ions": ions}


def faces_with(layer_kind, boundaries):
    """(face, boundary, layer) of every face that has a layer of this kind."""
    return [
        (Face(location), boundary, getattr(boundary, layer_kind))
        for location, boundary in boundaries.items()
        if getattr(boundary, layer_kind, None) is not None
    ]


def check_layers(boundaries, cells):
    """Refuse a layer thicker than the domain, and the damping layers of two opposite faces that
    overlap: no undamped region would be left, almost surely a typo."""
    for layer_kind in ("damping_layer", "mask_layer"):
        for face, _, layer in faces_with(layer_kind, boundaries):
            nbr_cells = cells[face.normal]
            if layer["thickness"] > nbr_cells:
                raise ValueError(
                    f"the {_in_words(layer_kind)} at '{face.location}' is {layer['thickness']} "
                    f"cells thick, but the domain has only {nbr_cells} cells along {face.axis}"
                )
    _check_damping_layers_do_not_overlap(boundaries, cells)


def _check_damping_layers_do_not_overlap(boundaries, cells):
    thickness = {
        face.location: layer["thickness"]
        for face, _, layer in faces_with("damping_layer", boundaries)
    }
    for axis, nbr_cells in zip("xyz", cells):
        lower, upper = (thickness.get(f"{axis}{side}", 0) for side in ("lower", "upper"))
        if lower + upper > nbr_cells:
            raise ValueError(
                f"the damping layers at '{axis}lower' ({lower} cells) and '{axis}upper' "
                f"({upper} cells) overlap: the domain has only {nbr_cells} cells along {axis}"
            )


def _geometry(sim, face, layer):
    """Where a layer is, as C++ reads it: the direction (0, 1, 2), the side, the position of the
    face and the thickness, lengths from the AMR index 0 of the domain (as in
    GridLayout::fieldNodeCoordinates)."""
    return {
        "direction": face.normal,
        "lower": face.is_lower,
        "face": face.position(sim.cells, sim.dl),
        "thickness": layer["thickness"] * sim.dl[face.normal],
    }


def damping_layers(sim):
    """The damping layers of the faces, as Ohm reads them: _geometry, eta_max, nu_max."""
    return [
        {**_geometry(sim, face, layer), "eta_max": layer["eta_max"], "nu_max": layer["nu_max"]}
        for face, _, layer in faces_with("damping_layer", sim.domain_boundaries)
    ]


def mask_layers(sim):
    """The mask layers of the hybrid inflow faces, as the hybrid solver reads them: _geometry, the
    strength, B0 (the face's B) and, when the ions are masked too, the wind of each population."""
    return [
        {
            **_geometry(sim, face, layer),
            "strength": layer["strength"],
            "B0": inflow.B,
            "winds": inflow.populations if layer["ions"] else {},
        }
        for face, inflow, layer in faces_with("mask_layer", sim.domain_boundaries)
    ]
