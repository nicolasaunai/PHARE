"""
Helpers shared by the functional tests of the hybrid inflow and outflow faces (2D, level 0 unless said otherwise).

    finite(values, name)                the values, once checked: all that is measured goes through it
    profile_along(hier, name, normal)   mean over the face direction, at each node along the normal
    max_div_b(run, t)                   max |div B| over the domain cells of every patch
    total_particles(run, t, pop)        number of physical particles in the domain: sum w dx dy
    field_extrema(run, t)               max |E|, max |B|, max n
    wind_face(velocity, B, ...)         an inflow face that lets protons in
    run_and_restart(declare, ...)       a run and its restart, compared at the end
"""

import numpy as np

import pyphare.pharein as ph
from pyphare import cpp
from pyphare.simulator.simulator import Simulator

FIELD_TOLERANCE = 1e-12
PARTICLE_TOLERANCE = 1e-10


def finite(values, name):
    """max(0.0, nan) is 0.0 and nan > bound is False: a NaN would pass the checks made on the values."""
    assert np.all(np.isfinite(values)), f"{name}: {np.count_nonzero(~np.isfinite(values))} values are not finite"
    return values


def wind_face(velocity, B, thermal, density=1.0):
    """The components of the velocity and of B, the thermal speed and the density: numbers or functions."""
    return {
        "type": "super-magnetofast-hybrid-inflow",
        "velocity": list(velocity),
        "B": list(B),
        "populations": {"protons": {"density": density, "vth": [thermal] * 3}},
    }


def profile_along(hier, name, normal=0, level=0):
    """Mean over the face direction of a primal quantity, at each node along the normal.

    The last node along the face is the first of the next patch (or the periodic image): it is
    left out so that each node counts once."""
    sums, counts = {}, {}
    for patch in hier.level(level).patches:
        values = finite(np.asarray(patch.patch_datas[name][patch.box]), name)  # domain nodes, +1 per direction
        if normal == 1:
            values = values.T
        i0 = patch.box.lower[normal]
        for k in range(values.shape[0]):
            i = i0 + k
            sums[i] = sums.get(i, 0.0) + float(np.sum(values[k, :-1]))
            counts[i] = counts.get(i, 0) + values.shape[1] - 1
    nodes = np.array(sorted(sums))
    return nodes, np.array([sums[i] / counts[i] for i in nodes])


def max_div_b(run, t, level=0):
    """max |dBx/dx + dBy/dy| over the domain cells (2D Yee: Bx primal-dual, By dual-primal).
    Only domain nodes are used: the face nodes are domain nodes, the ghosts are not read."""
    hier = run.GetB(t, all_primal=False)
    worst = 0.0
    for patch in hier.level(level).patches:
        bx, by = patch.patch_datas["Bx"], patch.patch_datas["By"]
        assert tuple(bx.centerings[:2]) == ("primal", "dual"), bx.centerings
        assert tuple(by.centerings[:2]) == ("dual", "primal"), by.centerings
        nx, ny = patch.box.shape
        gxb, gyb = bx.ghosts_nbr[:2]
        gxy, gyy = by.ghosts_nbr[:2]
        Bx = np.asarray(bx.dataset[:])
        By = np.asarray(by.dataset[:])
        dx, dy = bx.dl[0], bx.dl[1]
        dbx = (Bx[gxb + 1 : gxb + nx + 1, gyb : gyb + ny] - Bx[gxb : gxb + nx, gyb : gyb + ny]) / dx
        dby = (By[gxy : gxy + nx, gyy + 1 : gyy + ny + 1] - By[gxy : gxy + nx, gyy : gyy + ny]) / dy
        worst = max(worst, float(np.max(np.abs(finite(dbx + dby, "div B")))))
    return worst


def total_particles(run, t, pop="protons", level=0):
    """sum of the weights times the cell area: a number of physical particles"""
    hier = run.GetParticles(t, pop)
    total = 0.0
    for patch in hier.level(level).patches:
        for pd in patch.patch_datas.values():
            particles = pd.dataset
            # weights come as a column (N, 1): flatten, or the product broadcasts to (N, N)
            weights = finite(np.asarray(particles.weights).ravel(), f"weights of the {pop}")
            total += float(np.sum(weights * np.prod(particles.dl, axis=1)))
    return total


def field_extrema(run, t, level=0):
    """max |E|, max |B| (over components and domain nodes), max n"""
    out = {}
    for key, hier, names in (
        ("E", run.GetE(t), ("x", "y", "z")),  # all primal: the components are x, y, z
        ("B", run.GetB(t), ("x", "y", "z")),
        ("n", run.GetNi(t), ("value",)),
    ):
        worst = 0.0
        for patch in hier.level(level).patches:
            for name in names:
                values = finite(np.asarray(patch.patch_datas[name][patch.box]), key)
                worst = max(worst, float(np.max(np.abs(values))))
        out[key] = worst
    return out


def sorted_particles(particles):
    """one row per particle (cell, delta, v, weight), rows sorted: a restart stores them in another order"""
    rows = np.column_stack(
        [particles.iCells, particles.deltas, particles.v, particles.weights]
    ).astype(float)
    return rows[np.lexsort(rows.T[::-1])]


def largest_difference(values, others, name):
    """Ghost nodes included: PHARE leaves no NaN in the files of these runs"""
    assert values.shape == others.shape, f"{name}: {len(values)} against {len(others)}"
    return float(np.max(np.abs(finite(values, name) - finite(others, name)), initial=0.0))


def check_restarted_run(uninterrupted_dir, restarted_dir, time, label):
    """At this time: the same patches, as many particles, every value equal to round-off."""
    from pyphare.pharesee.hierarchy.fromh5 import get_all_available_quantities_from_h5
    from pyphare.pharesee.hierarchy.patchdata import ParticleData

    uninterrupted, restarted = (
        get_all_available_quantities_from_h5(directory, time)
        for directory in (uninterrupted_dir, restarted_dir)
    )
    assert set(uninterrupted.quantities()) == set(restarted.quantities())

    fields, particles = {}, {}
    for patch, other in zip(uninterrupted.level(0).patches, restarted.level(0).patches, strict=True):
        assert patch.box == other.box, f"patches differ: {patch.box} {other.box}"
        for key, data in patch.patch_datas.items():
            name, datasets = f"{key} {patch.box}", (data.dataset, other.patch_datas[key].dataset)
            if isinstance(data, ParticleData):
                particles[name] = largest_difference(*map(sorted_particles, datasets), name)
            else:
                fields[name] = largest_difference(*(dataset[:] for dataset in datasets), name)

    differences = [*fields.values(), *particles.values()]
    print(
        f"[measured] restart ({label}): {len(differences)} patch datas at t = {time}, "
        f"{differences.count(0.0)} bit for bit; max difference fields {max(fields.values()):.2e} "
        f"(<= {FIELD_TOLERANCE}), particles {max(particles.values()):.2e} (<= {PARTICLE_TOLERANCE})"
    )
    failures = [
        f"{name}: max difference {difference}"
        for found, tolerance in ((fields, FIELD_TOLERANCE), (particles, PARTICLE_TOLERANCE))
        for name, difference in found.items()
        if difference > tolerance
    ]
    assert not failures, "the restarted run differs:\n" + "\n".join(failures)


def declare_all_dumps(time):
    """E, B, n, V and the ions."""
    for quantity in ("E", "B"):
        ph.ElectromagDiagnostics(quantity=quantity, write_timestamps=[time])
    for quantity in ("charge_density", "bulkVelocity"):
        ph.FluidDiagnostics(quantity=quantity, write_timestamps=[time])
    ph.ParticleDiagnostics(quantity="domain", population_name="protons", write_timestamps=[time])


def run_and_restart(declare, out, restart_time, final_time, label):
    """declare(diag_dir, restart_options) gives the simulation. The second run starts from the files that the first one
    wrote at restart_time."""
    checkpoints = {"dir": f"{out}/restarts", "mode": "overwrite"}
    for name, options in (("run0", {"timestamps": [restart_time]}), ("run1", {"restart_time": restart_time})):
        ph.global_vars.sim = None
        Simulator(declare(f"{out}/{name}", {**checkpoints, **options})).run().reset()
    if cpp.mpi_rank() == 0:
        check_restarted_run(f"{out}/run0", f"{out}/run1", final_time, label)
