"""
The limits the time step sets on the explicit terms of the hybrid Ohm's law.

A term that makes a wave of the mesh oscillate or decay at the rate r is stable if r dt < 2: it is
the boundary of the predictor-corrector, G(z) = 1 + z + z^2/2 + z^3/4 for z = +-i r dt and
z = -r dt. The budget is half of it, r dt <= 1.

Fastest rates on a mesh of sizes dx_i, S = sum_i 4 / dx_i^2:

    whistler (Hall term)    4 |B| / (n min(dx_i)^2)     in 1D, 2D and 3D: the averages between
                                                        edges and nodes remove the diagonal waves
    resistivity             eta S
    hyper-resistivity       nu S^2                      nu (|B|/(n + 0.1) + 1) / 4^level S^2 if
                                                        hyper_mode is "spatial"

The damping layer of a face adds eta_max and nu_max to them at the face, and less further in. A
uniform plasma with these values would blow up above r dt = 2; the top of the ramp is thinner than the
waves of the mesh, and alone it holds up to r dt = 3 (2D, 10 cells, dx 0.2, dt 0.005), but not on a
plasma that is itself near its limit: eta_max = 0.5 (0.5 of r dt) blew up in 55 steps with a nu that
gives 2, and held 2000 steps with half of it or none. Hence a warning, never a refusal.

The mantle of a planet has its own resistivity and no other term. A point has the terms of the plasma
or that of the mantle; next to the surface both may act, and two rates within the budget still add
up to a stable one.

A finer level has dx / 2 and dt / 4: r dt is the same on all levels, but for the constant
hyper-resistivity, 4 times larger on each finer level.
"""

import warnings

import numpy as np

from .boundary_layers import faces_with

stability_boundary = 2.0
stability_budget = 1.0


def hall_limiter_coefficient(sim):
    """C such that a density n >= C |B| under the Hall current keeps the whistlers in the budget,
    on every level. 0, no limiter, if the run makes no step."""
    if sim.time_stepper.mode != "constant":
        raise ValueError("Error: hall_limiter needs a constant time step")
    if sim.time_stepper.fixed_time_step is None:
        return 0.0
    return 4.0 * sim.time_stepper.fixed_time_step / (stability_budget * min(sim.dl) ** 2)


def _cell_centers_by_plane(sim):
    """The positions of the cells of level 0, one array per direction, one plane x = constant at
    a time: a 3D domain does not fit in memory."""
    centers = [
        (np.arange(nbr_cells) + 0.5) * dl for nbr_cells, dl in zip(sim.cells, sim.dl)
    ]
    in_plane = [c.ravel() for c in np.meshgrid(*centers[1:], indexing="ij")]
    nbr_points = in_plane[0].size if in_plane else 1
    for x in centers[0]:
        yield (np.full(nbr_points, x), *in_plane)


def _hyper_resistivity_factor(sim, *positions):
    """|B|/(n + 0.1) + 1, of the 'spatial' mode, in the initial state. B is the total field."""
    initial_state = sim.model.model_dict
    B = [initial_state[component](*positions) for component in ("bx", "by", "bz")]
    if sim.external_field is not None:
        B0 = sim.external_field.field(*positions)
        B = [evolved + external for evolved, external in zip(B, B0)]
    populations = [initial_state[name] for name in sim.model.populations]
    n = sum(pop["charge"] * pop["density"](*positions) for pop in populations)
    return np.sqrt(sum(component**2 for component in B)) / (n + 0.1) + 1


def _hyper_resistivity_factor_range(sim):
    """Out of the planet if it has an interior: the term does not act there."""
    centers = _cell_centers_by_plane(sim)
    if sim.planet is not None and sim.planet.has_interior():
        centers = (sim.planet.positions_outside(*plane) for plane in centers)
    planes = (_hyper_resistivity_factor(sim, *plane) for plane in centers)
    smallest, largest = zip(*((np.min(plane), np.max(plane)) for plane in planes))
    return min(smallest), max(largest)


def _hyper_resistivity_factor_at(sim, face):
    """The largest at the cell centres of a face."""
    if sim.hyper_mode == "spatial":
        return np.max(_hyper_resistivity_factor(sim, *face.cell_centres(sim.cells, sim.dl)))
    return _constant_mode_factor(sim)


def _constant_mode_factor(sim):
    return 4.0 ** (sim.max_nbr_levels - 1)


def _dissipation_number(sim, *, eta, nu, factor=1.0):
    """r dt of a resistivity and a hyper-resistivity together."""
    S = sum(4.0 / dl**2 for dl in sim.dl)
    return sim.time_stepper.fixed_time_step * (eta * S + factor * nu * S**2)


def _mantle_dissipation_number(sim):
    """0 without a mantle. The same on every level: dt S is."""
    if sim.planet is None or sim.planet.mantle_resistivity is None:
        return 0.0
    return _dissipation_number(sim, eta=sim.planet.mantle_resistivity, nu=0.0)


def damping_layers_dissipation_number(sim):
    """At the face, where a damping layer is the strongest: the largest of all the layers, 0 without
    one."""
    return max(
        (
            _dissipation_number(
                sim,
                eta=sim.resistivity + layer["eta_max"],
                nu=sim.hyper_resistivity + layer["nu_max"],
                factor=_hyper_resistivity_factor_at(sim, face),
            )
            for face, _, layer in faces_with("damping_layer", sim.domain_boundaries)
        ),
        default=0.0,
    )


def dissipation_number_range(sim):
    """r dt of the resistivity and hyper-resistivity together, on the finest level the run may
    have: the smallest and the largest over the domain in its initial state. Neither is below r dt
    of the mantle of the planet, which makes the run blow up whatever the plasma does."""
    if sim.hyper_mode == "spatial" and sim.hyper_resistivity > 0:
        factors = _hyper_resistivity_factor_range(sim)
    else:
        factors = (_constant_mode_factor(sim),) * 2
    return tuple(
        max(
            _mantle_dissipation_number(sim),
            _dissipation_number(sim, eta=sim.resistivity, nu=sim.hyper_resistivity, factor=factor),
        )
        for factor in factors
    )


_dissipation_number_in_words = "dt (resistivity S + hyper_resistivity f S^2)"
_dissipation_advice = (
    "with S = sum 4/dx^2, dt and dx those of level 0, and f the local factor of hyper_mode"
    " 'spatial' (else 4 per finer level); at a face with a damping layer, eta_max and nu_max are added;"
    " in the mantle of a planet, dt mantle_resistivity S. Lower the time step or the largest of"
    " resistivity, hyper_resistivity, mantle_resistivity, eta_max and nu_max"
)


def check_dissipation(sim):
    """Refuse a run that would blow up for sure. Not for its damping layers, which may hold above the
    boundary. Nothing to check with an adaptive time step, which the solver refuses."""
    if sim.time_stepper.fixed_time_step is None:
        return
    smallest, _ = dissipation_number_range(sim)
    # a run exactly on the boundary holds: round-off must not refuse it
    on_the_boundary = np.isclose(smallest, stability_boundary)
    if smallest > stability_boundary and not on_the_boundary:
        raise ValueError(
            f"Error: the run would blow up: {_dissipation_number_in_words} = {smallest:.3g} is above"
            f" {stability_boundary:g}, {_dissipation_advice}"
        )


def warn_if_dissipation_may_blow_up(sim):
    if sim.time_stepper.fixed_time_step is None:
        return
    _, largest = dissipation_number_range(sim)
    largest = max(largest, damping_layers_dissipation_number(sim))
    if largest > stability_budget:
        warnings.warn(
            f"{_dissipation_number_in_words} reaches {largest:.3g}, above {stability_budget:g} (a"
            f" uniform plasma blows up above {stability_boundary:g}), {_dissipation_advice}",
            stacklevel=2,
        )
