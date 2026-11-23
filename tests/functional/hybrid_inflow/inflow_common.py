"""
Helpers shared by the hybrid inflow functional tests (2D, level 0 unless said otherwise).

    profile_along(hier, name, normal)   mean over the face direction, at each node along the normal
    max_div_b(run, t)                   max |div B| over the domain cells of every patch
    total_particles(run, t, pop)        number of physical particles in the domain: sum w dx dy
    field_extrema(run, t)               max |E|, max |B|, max n, all finite or not
"""

import numpy as np


def profile_along(hier, name, normal=0, level=0):
    """Mean over the face direction of a primal quantity, at each node along the normal.

    The last node along the face is the first of the next patch (or the periodic image): it is
    left out so that each node counts once."""
    sums, counts = {}, {}
    for patch in hier.level(level).patches:
        values = np.asarray(patch.patch_datas[name][patch.box])  # domain nodes, +1 per direction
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
        worst = max(worst, float(np.max(np.abs(dbx + dby))))
    return worst


def total_particles(run, t, pop="protons", level=0):
    """sum of the weights times the cell area: a number of physical particles"""
    hier = run.GetParticles(t, pop)
    total = 0.0
    for patch in hier.level(level).patches:
        for pd in patch.patch_datas.values():
            particles = pd.dataset
            # weights come as a column (N, 1): flatten, or the product broadcasts to (N, N)
            weights = np.asarray(particles.weights).ravel()
            total += float(np.sum(weights * np.prod(particles.dl, axis=1)))
    return total


def field_extrema(run, t, level=0):
    """max |E|, max |B| (over components and domain nodes), max n, and whether all are finite"""
    out = {"finite": True}
    for key, hier, names in (
        ("E", run.GetE(t), ("x", "y", "z")),  # all primal: the components are x, y, z
        ("B", run.GetB(t), ("x", "y", "z")),
        ("n", run.GetNi(t), ("value",)),
    ):
        worst = 0.0
        for patch in hier.level(level).patches:
            for name in names:
                values = np.asarray(patch.patch_datas[name][patch.box])
                if not np.all(np.isfinite(values)):
                    out["finite"] = False
                worst = max(worst, float(np.nanmax(np.abs(values))))
        out[key] = worst
    return out
