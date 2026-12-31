"""
What the mesh, the time step and the model say of the faces of the domain: checks that a face
cannot do alone when it is read (boundary.py).
"""

import warnings

import numpy as np

from .boundary import (
    OpenBoundary,
    SuperMagnetofastHybridInflowBoundary,
    SuperMagnetofastInflowBoundary,
    hybrid_inflow_faces,
)
from .boundary_layers import check_layers, faces_with
from .face import Face


def check_faces(boundaries, *, cells, dl, time_step, interp_order, model_options):
    """All the checks that do not need the model, when the Simulation is declared. 'time_step' is
    None without a fixed one."""
    if time_step is not None:
        warn_if_particles_cross_the_ghost_layer(boundaries, time_step, cells, dl, interp_order)
    check_layers(boundaries, cells)
    if "HybridModel" in model_options:
        warn_hybrid_open_faces_need_super_fast_outflow(boundaries)
    check_function_winds_enter(boundaries, cells, dl)


# ------------------------------------------------------------------------------ inflow faces


# of GridLayout::ghostWidthForParticles, for each interpolation order: the thickness of the stock
# of particles beyond a hybrid inflow face
_PARTICLE_GHOST_CELLS = {1: 1, 2: 2, 3: 2}
_FASTEST_PARTICLE_IN_VTH = 3.0


def warn_if_particles_cross_the_ghost_layer(boundaries, time_step, cells, dl, interp_order):
    """Warn when a particle of the wind of a hybrid inflow face may cross more than the particle
    ghost layer in one time step:

        (|V_n| + 3 vth_n) * dt  >  w * dx        w = _PARTICLE_GHOST_CELLS[interp_order]

    Beyond a face the particles come from a layer w cells thick. A faster particle, which
    should come from further away, is missing: the flux through the face is too low.
    A velocity or a thermal velocity given as a function is taken where it is largest on the
    face at t = 0."""
    for face, inflow in hybrid_inflow_faces(boundaries):
        centres = face.cell_centres(cells, dl)
        ghost_cells = _PARTICLE_GHOST_CELLS[interp_order]
        ghost_layer = ghost_cells * dl[face.normal]
        for population, wind in inflow.populations.items():
            normal_speed = np.max(np.abs(_values_at_start(wind["velocity"][face.normal], centres)))
            normal_vth = np.max(_values_at_start(wind["vth"][face.normal], centres))
            distance = (normal_speed + _FASTEST_PARTICLE_IN_VTH * normal_vth) * time_step
            if distance > ghost_layer:
                warnings.warn(
                    f"inflow boundary '{face.location}', population '{population}': in one time "
                    f"step a particle moves up to (|V_n| + {_FASTEST_PARTICLE_IN_VTH:g} vth_n) dt "
                    f"= {distance:.6g}, more than the particle ghost layer ({ghost_cells} cell(s) "
                    f"= {ghost_layer:.6g}). The faster particles are missing beyond the face: the "
                    f"flux through it will be too low. Use a smaller time step, a larger cell, or "
                    f"a higher interpolation order.",
                    stacklevel=2,
                )


def check_function_winds_enter(boundaries, cells, dl):
    """The normal velocities given as functions must not point out of the box (0 is a thermal
    source), as those given as numbers, checked when the face is read. They are read at the cell
    centres of the face at t = 0. Later times are the user's to keep right."""
    for face, inflow in hybrid_inflow_faces(boundaries):
        centres = face.cell_centres(cells, dl)
        for population, wind in inflow.populations.items():
            normal_velocity = wind["velocity"][face.normal]
            if not callable(normal_velocity):
                continue
            inward_speed = face.inward_sign * _values_at_start(normal_velocity, centres)
            if np.any(inward_speed < 0):
                raise ValueError(
                    f"'velocity' of population '{population}' at inflow boundary "
                    f"'{face.location}': the wind must not point out of the box, and its "
                    f"{face.axis} component, a function, does at t = 0 "
                    f"(as low as {face.inward_sign * np.min(inward_speed):g})"
                )


def check_inflow_normal_b(sim, b_functions, rtol=1e-6):
    """On every inflow face (super-magnetofast-inflow, super-magnetofast-hybrid-inflow), the
    initial normal magnetic field must equal the normal component of the boundary B, at every
    cell centre of the face. The face keeps the normal B of the initial state (its ghosts are filled
    divergence-free): a different B_n in the inflow would be a jump of B_n, so div B != 0.

    b_functions: the initial (bx, by, bz) functions of the model."""
    for location, inflow in sim.domain_boundaries.items():
        if not isinstance(
            inflow, (SuperMagnetofastInflowBoundary, SuperMagnetofastHybridInflowBoundary)
        ):
            continue

        face = Face(location)
        centres = face.cell_centres(sim.cells, sim.dl)
        initial_Bn = np.broadcast_to(
            np.asarray(b_functions[face.normal](*centres), dtype=float), centres[0].shape
        )
        # b_functions are the initial state, also on a restart
        face_B = [_values_at_start(component, centres) for component in inflow.B]
        face_Bn = face_B[face.normal]
        scale = np.max(np.linalg.norm(face_B, axis=0)) or 1.0
        deviation = np.abs(initial_Bn - face_Bn)
        if not np.all(deviation <= rtol * scale):
            worst = np.argmax(deviation)
            raise ValueError(
                f"the initial {face.axis} magnetic field on the inflow boundary "
                f"'{location}' must equal the boundary value B[{face.normal}]={face_Bn[worst]}, "
                f"since the normal magnetic field stays at its initial value on an inflow "
                f"face; max deviation {deviation[worst]}"
            )


def check_wind_populations_exist(sim, model_populations):
    """Every population listed in the 'populations' of a super-magnetofast-hybrid-inflow face
    must be a population of the model. Called when the model is declared (the boundaries are
    read before the model exists). A typo would otherwise reach C++, which refuses it too
    (safety net for dicts written by hand)."""
    for face, inflow in hybrid_inflow_faces(sim.domain_boundaries):
        for name in inflow.populations:
            if name not in model_populations:
                raise ValueError(
                    f"{face.location} super-magnetofast-hybrid-inflow lists population '{name}', "
                    f"which the model does not have "
                    f"(model populations: {', '.join(model_populations)})."
                )


def _values_at_start(quantity, coordinates):
    """The values at t = 0 of a face quantity: a number, or a function of the coordinates and the
    time."""
    if callable(quantity):
        return quantity(*coordinates, 0.0)
    return np.full(coordinates[0].shape, float(quantity))


# -------------------------------------------------------------------------------- open faces


def warn_hybrid_open_faces_need_super_fast_outflow(boundaries):
    """Warn once when a hybrid run has open faces: outflow sends no ion back, which is only right
    where the plasma leaves faster than its fast speed, V_n > sqrt(vA² + cs²).

    Where it leaves slower (plasma at rest, hot plasma behind a shock), the ions that should come
    back from outside are missing: the plasma drains through the face, its density near the face
    drops and the drop runs into the box as a rarefaction at the sound or fast speed. Measured
    (kaa, 2026-12-16, 2D, dx 0.2): plasma at rest, B along the normal: n 0.6 at the face (-40 %),
    the drop moving in at 0.63 (sound speed 0.58); hot plasma behind a M3 shock leaving at 0.82 of
    its fast speed: n -19 to -23 % near the face. A damping layer does not cure it (it acts on
    the fields, the particles are missing)."""
    open_faces = [
        location for location, face in boundaries.items() if isinstance(face, OpenBoundary)
    ]
    if open_faces:
        warnings.warn(
            f"hybrid open faces {open_faces}: ions leave and none come back, which is only valid "
            f"where the plasma leaves faster than its fast speed, V_n > sqrt(vA² + cs²). Where it "
            f"is slower (plasma at rest, plasma behind a shock), the face drains it: the density "
            f"near the face drops (20-40 % measured) and a thinning wave runs into the box",
            stacklevel=2,
        )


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
    if time_step is None:
        return False
    k2 = sum(4.0 / d**2 for d in dl)
    warned = False
    for face, _, layer in faces_with("damping_layer", boundaries):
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
                    f"damping layer at '{face.location}': {name} = {value:g} at the face gives "
                    f"{what}: {number:.2g} > {limit:g} (dt = {time_step:g}, dl = {list(dl)}). "
                    f"The run may blow up: lower the maximum, or dt",
                    stacklevel=2,
                )
                warned = True
    return warned
