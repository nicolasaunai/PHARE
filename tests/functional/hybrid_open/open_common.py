"""
Helpers shared by the open-boundary functional scripts (wind.py, pulse.py, harris_open.py).
2D runs, level 0. Nothing here starts a simulation.

    fast_speed(...)                 fast speed along x of a uniform plasma (gamma_i = 3, isothermal electrons)
    yee_profile(hier, name, ...)    mean over y of one field at its own nodes along x (no recentring)
    collect_profiles(run, times)    the time series of every profile the reports need
    effective_samples(series)       number of independent samples of a time series (autocorrelation)
    trend(t, y, period)             relative change of y per `period`, from a straight-line fit
    odd_even(values)                amplitude of the 2 dx (sawtooth) mode in a short window
    level0_map(hier, name, cells)   one field of level 0 as a 2D array at its own nodes (no recentring)
    structure_along_face(map)       rms over y of a 2D map [.., x, y], at each x (the y mean removed)
    add_wave_memory_argument(parser)  --reference-inside (default 8) and --wave-memory: the setting of the open faces
    stiffness_of(args), wave_memory_of(args, length, fast)  the keys of the settings of before (--reference-inside 0)
    reference_options(args), reference_suffix(args)  the key reference_inside, and its part of a run name
    face_wave_speed(n, vth, Te, B)  the c_f of the open face, (3 P_i + P_e + B_t^2) / rho
    alfven_characteristics(profiles)  the transverse Alfven invariants moving toward +x and toward -x

Why no recentring: pharesee's default (all_primal=True) averages B_y, B_z across the face, with a ghost
value. Here every field is read where the code holds it:

    primal along x (index i   -> x = i dx)        n, V, B_x, E_y, E_z     face node = last index
    dual   along x (index i   -> x = (i + 1/2) dx) B_y, B_z, E_x          last inside = last index
"""

import numpy as np

PRIMAL_X = ("n", "Vx", "Vy", "Vz", "Bx", "Ey", "Ez")
DUAL_X = ("By", "Bz", "Ex")


def fast_speed(n, vth, Te, B, normal=0):
    """Fast speed along `normal`: c_s^2 = Te + 3 vth^2 (ions gamma 3, electrons isothermal), v_A^2 = B^2 / n."""
    cs2 = Te + 3.0 * vth**2
    va2 = float(np.dot(B, B)) / n
    van2 = B[normal] ** 2 / n
    return np.sqrt(0.5 * (cs2 + va2 + np.sqrt(max((cs2 + va2) ** 2 - 4.0 * cs2 * van2, 0.0))))


def _patch_data(patch, name):
    """The patch data called `name`, or the only one whose key ends with it (E and B component keys
    differ between the recentred and the raw hierarchies)."""
    if name in patch.patch_datas:
        return patch.patch_datas[name]
    matches = [key for key in patch.patch_datas if key.endswith(name)]
    if len(matches) != 1:
        raise KeyError(f"no single patch data for '{name}' among {list(patch.patch_datas)}")
    return patch.patch_datas[matches[0]]


def yee_profile(hier, name, level=0, ghosts_beyond=0, cells_x=None):
    """Mean over y of field `name`, at each of its own nodes along x.

    Returns (index, values): index is the AMR node index along x (add 1/2 for a dual field).
    `ghosts_beyond` extra nodes are read beyond the x ends of the domain (ghost values, as written
    in the file), to look at what the face conditions put there: only on the patches that touch an
    end, which needs `cells_x`, the number of level-0 cells along x. Ghosts of inner patch borders
    are never read.

    Along y the last primal node of a patch is the first of the next one (or the periodic image):
    it is left out, so every node counts once."""
    sums, counts = {}, {}
    for patch in hier.level(level).patches:
        pd = _patch_data(patch, name)
        data = np.asarray(pd.dataset[:])
        ghosts = np.asarray(pd.ghosts_nbr)
        nx = patch.box.shape[0]
        primal_x = pd.centerings[0] == "primal"
        size_x = nx + (1 if primal_x else 0)
        if ghosts_beyond and cells_x is None:
            raise ValueError("ghosts_beyond needs cells_x")
        below = ghosts_beyond if ghosts_beyond and patch.box.lower[0] == 0 else 0
        above = ghosts_beyond if ghosts_beyond and patch.box.upper[0] == cells_x - 1 else 0
        first = ghosts[0] - below
        last = ghosts[0] + size_x + above
        if first < 0 or last > data.shape[0]:
            raise ValueError(f"'{name}' has only {ghosts[0]} ghost nodes along x")
        if data.ndim == 1:
            rows = data[first:last, None]
        else:
            ny = patch.box.shape[1]
            rows = data[first:last, ghosts[1] : ghosts[1] + ny]
        i0 = patch.box.lower[0] - below
        for k in range(rows.shape[0]):
            i = i0 + k
            sums[i] = sums.get(i, 0.0) + float(np.sum(rows[k]))
            counts[i] = counts.get(i, 0) + rows.shape[1]
    index = np.array(sorted(sums))
    return index, np.array([sums[i] / counts[i] for i in index])


def _keep_domain(index, values, first, last):
    """The values whose node index is in [first, last]."""
    keep = (index >= first) & (index <= last)
    return index[keep], values[keep]


def collect_profiles(run, times, cells_x, ghosts_beyond=1, charge_flux=False):
    """Time series of the profiles along x (mean over y), each field at its own nodes.

    Returns a dict of arrays [time, node]:
        n, Vx, Vy, Vz, Bx, Ey, Ez       cells_x + 1 primal nodes (0 .. cells_x)
        Fx, Fy, Fz                      with charge_flux: the ion charge flux Ohm divides by n
        By, Bz, Ex                      cells_x dual nodes (i + 1/2, i = 0 .. cells_x - 1)
        By_ghost, Bz_ghost, Ex_ghost    [time, 2]: the first ghost value beyond x-lower and x-upper
    """
    fluxes = ("Fx", "Fy", "Fz") if charge_flux else ()
    out = {name: [] for name in PRIMAL_X + fluxes + DUAL_X}
    ghost = {name + "_ghost": [] for name in DUAL_X}
    for t in times:
        fluid = {"n": (run.GetNi(t), "value")}
        velocity = run.GetVi(t)
        for c in "xyz":
            fluid["V" + c] = (velocity, c)
        if charge_flux:
            flux = run.GetChargeFlux(t)
            for c in "xyz":
                fluid["F" + c] = (flux, c)
        for name, (hier, key) in fluid.items():
            index, values = yee_profile(hier, key)
            out[name].append(_keep_domain(index, values, 0, cells_x)[1])

        fields = {"B": run.GetB(t, all_primal=False), "E": run.GetE(t, all_primal=False)}
        for name in ("Bx", "Ey", "Ez"):
            index, values = yee_profile(fields[name[0]], name)
            out[name].append(_keep_domain(index, values, 0, cells_x)[1])
        for name in DUAL_X:
            index, values = yee_profile(
                fields[name[0]], name, ghosts_beyond=ghosts_beyond, cells_x=cells_x
            )
            out[name].append(_keep_domain(index, values, 0, cells_x - 1)[1])
            lower = values[index == -1]
            upper = values[index == cells_x]
            ghost[name + "_ghost"].append([lower[0] if lower.size else np.nan, upper[0] if upper.size else np.nan])
    return {name: np.array(series) for name, series in {**out, **ghost}.items()}


def effective_samples(series):
    """Number of independent samples in a time series [time] or [time, node].

    N_eff = N / (2 tau), tau = 1/2 + sum of the autocorrelation over the lags until it first turns
    negative (averaged over the nodes). Dumps closer than a correlation time are not independent:
    a 3 sigma gate computed with N instead of N_eff is too strict by sqrt(2 tau)."""
    data = np.asarray(series, dtype=float)
    if data.ndim == 1:
        data = data[:, None]
    nbr = data.shape[0]
    if nbr < 4:
        return float(nbr)
    centred = data - data.mean(axis=0)
    variance = np.mean(centred**2)
    if variance == 0.0:
        return float(nbr)
    tau = 0.5
    for lag in range(1, nbr // 2):
        correlation = np.mean(centred[:-lag] * centred[lag:]) / variance
        if correlation <= 0.0:
            break
        tau += correlation
    return max(1.0, nbr / (2.0 * tau))


def trend(t, y, period):
    """Relative change of y over one `period`, from a least-squares line: slope * period / mean."""
    t, y = np.asarray(t, dtype=float), np.asarray(y, dtype=float)
    if t.size < 3 or np.mean(y) == 0.0:
        return np.nan
    slope = np.polyfit(t, y, 1)[0]
    return slope * period / np.mean(y)


def odd_even(values):
    """Amplitude of the 2 dx mode in a short window: |sum (-1)^k r_k| / len, r = values minus their
    straight-line fit. A smooth profile gives ~0; a sawtooth of amplitude A gives A."""
    values = np.asarray(values, dtype=float)
    k = np.arange(values.size)
    residual = values - np.polyval(np.polyfit(k, values, 1), k)
    return abs(np.sum((-1.0) ** k * residual)) / values.size


def odd_even_in_sigma(profile, window=6, skipped_ends=10):
    """The 2 dx amplitude of the last `window` values of `profile`, in units of the rms of the same
    number computed on every window of the interior (`skipped_ends` values left out at both ends)."""
    profile = np.asarray(profile, dtype=float)
    at_face = odd_even(profile[-window:])
    interior = profile[skipped_ends : profile.size - skipped_ends]
    inside = [odd_even(interior[i : i + window]) for i in range(0, interior.size - window + 1)]
    rms = np.sqrt(np.mean(np.square(inside))) if inside else np.nan
    return at_face, (at_face / rms if rms and rms > 0 else np.nan)


def level0_nodes(hier, name, cells):
    """A primal quantity of level 0 as one array [cells_x + 1, cells_y + 1], patches put together.

    Only for fields that sit on the nodes in the plane without recentring (n, V, E_z): a recentred
    B_x or B_y on a face node would hold an average with a ghost value."""
    values = np.full((cells[0] + 1, cells[1] + 1), np.nan)
    for patch in hier.level(0).patches:
        block = np.asarray(_patch_data(patch, name)[patch.box])
        lower = patch.box.lower
        values[lower[0] : lower[0] + block.shape[0], lower[1] : lower[1] + block.shape[1]] = block
    return values


def level0_map(hier, name, cells):
    """Field `name` of level 0 as one array [x node, y node] at its own nodes, patches put together.

    Along each direction a primal field has cells + 1 nodes (index i -> i d), a dual one cells nodes
    (index i -> (i + 1/2) d). Unlike level0_nodes, it reads B_x, B_z, E_x... where the code holds them:
    pass a hierarchy read with all_primal=False."""
    shape, filled = None, None
    for patch in hier.level(0).patches:
        pd = _patch_data(patch, name)
        primal = [centering == "primal" for centering in pd.centerings]
        if shape is None:
            shape = tuple(c + (1 if p else 0) for c, p in zip(cells, primal))
            filled = np.full(shape, np.nan)
        data = np.asarray(pd.dataset[:])
        ghosts = np.asarray(pd.ghosts_nbr)
        sizes = [n + (1 if p else 0) for n, p in zip(patch.box.shape, primal)]
        inside = tuple(slice(g, g + size) for g, size in zip(ghosts, sizes))
        where = tuple(slice(lower, lower + size) for lower, size in zip(patch.box.lower, sizes))
        filled[where] = data[inside]
    return filled


def structure_along_face(maps):
    """Rms over y (the last axis) of maps [..., x, y] once the mean over y is removed: a pattern along
    the face shows up here and vanishes from every y-averaged profile."""
    maps = np.asarray(maps, dtype=float)
    return np.sqrt(np.nanmean((maps - np.nanmean(maps, axis=-1, keepdims=True)) ** 2, axis=-1))


INSIDE_REFERENCE_CELLS = 8  # default of the open face key reference_inside (pyphare's own default)
WAVE_MEMORY_CROSSINGS = 4  # wave_memory of a face that remembers its reference, in fast crossings of the box
REMEMBERING_STIFFNESS = 0.5  # stiffness of a face that remembers its reference


def add_wave_memory_argument(parser):
    """The setting of the open faces. Default: the reference of the incoming waves is read
    INSIDE_REFERENCE_CELLS cells inside the box (--reference-inside), no other key. With
    --reference-inside 0, the two settings of before: --stiffness and --wave-memory then default to
    REMEMBERING_STIFFNESS and WAVE_MEMORY_CROSSINGS fast crossings of the box (stiffness_of,
    wave_memory_of), and --stiffness 0 --wave-memory 0 is the plain copy."""
    parser.add_argument("--reference-inside", type=int, default=INSIDE_REFERENCE_CELLS,
                        help="open face key reference_inside: the reference of the incoming waves is read "
                             "this many cells inside the box, as the plasma now at the face left it "
                             "(0: remembered at the face, or none: see --stiffness and --wave-memory)")
    parser.add_argument("--wave-memory", type=float, default=None,
                        help="open face key wave_memory, with --reference-inside 0 only (default "
                             f"{WAVE_MEMORY_CROSSINGS} L / c_f of the script's box and plasma; 0: no memory)")


def reference_options(args):
    """The open-face key of --reference-inside, to merge into the face's dict."""
    return {"reference_inside": args.reference_inside}


def reference_suffix(args):
    """The run-name part of --reference-inside: none for 0, so that the runs of before keep their names."""
    return f"_in{args.reference_inside}" if args.reference_inside > 0 else ""


def face_wave_speed(n, vth, Te, B, normal=0):
    """The speed the open face gives its incoming wave: c^2 = (3 P_i + P_e + B_t^2) / rho, P_i = n vth^2,
    B_t the part of B along the face. Not the fast speed when B has a normal part: there the wave that
    carries normal stress is the sound wave."""
    tangential2 = float(np.dot(B, B)) - B[normal] ** 2
    return np.sqrt((3.0 * n * vth**2 + n * Te + tangential2) / n)


def stiffness_of(args):
    """The stiffness the open faces take: --stiffness if given, else 0 for a face that reads its reference
    inside the box and REMEMBERING_STIFFNESS for one that remembers it."""
    if args.stiffness is not None:
        return args.stiffness
    return 0.0 if args.reference_inside > 0 else REMEMBERING_STIFFNESS


def wave_memory_of(args, length, fast):
    """The wave_memory the open faces take: --wave-memory if given; else none for a face that reads its
    reference inside the box, WAVE_MEMORY_CROSSINGS L / c_f for one that remembers it."""
    if args.wave_memory is not None:
        if args.wave_memory < 0:
            raise ValueError("--wave-memory must be >= 0")
        return args.wave_memory
    return 0.0 if args.reference_inside > 0 else WAVE_MEMORY_CROSSINGS * length / fast


def wave_memory_suffix(wave_memory):
    """The run-name part of a wave memory: none for 0, so that the runs of before keep their names."""
    return f"_wm{wave_memory:.3g}" if wave_memory > 0 else ""


def alfven_characteristics(profiles):
    """The two Alfven invariants of a profiles dict (collect_profiles), on the primal nodes, (y, z) last:

        toward +x:  W_right = (V_t - s B_t / sqrt(n)) / 2        s = sign of B_x
        toward -x:  W_left  = (V_t + s B_t / sqrt(n)) / 2

    A wave moving along +x has V_t = -s B_t / sqrt(n), so W_left = 0 and W_right = its V_t (the same
    for -x). Long-wave MHD: at k d_i ~ 1 the Hall term splits the branch (y turns into z as it travels).
    B_t is on the dual nodes: averaged onto the primal ones, the face node takes the cell and its ghost.

    Returns {"right": [time, node, 2], "left": [time, node, 2]}."""
    sign = np.sign(np.mean(profiles["Bx"])) or 1.0
    root_n = np.sqrt(profiles["n"])
    V_t = np.stack([profiles["Vy"], profiles["Vz"]], axis=-1)
    B_t = np.stack([_dual_on_primal(profiles, name) for name in ("By", "Bz")], axis=-1)
    b_t = sign * B_t / root_n[..., None]
    return {"right": 0.5 * (V_t - b_t), "left": 0.5 * (V_t + b_t)}


def _dual_on_primal(profiles, name):
    """A dual-along-x profile [time, cells] on the cells + 1 primal nodes: the mean of the two cells
    around each node; at a face the ghost beyond it when the file has it, else the inside cell."""
    dual = profiles[name]
    ghosts = profiles.get(name + "_ghost")
    if ghosts is None or not np.all(np.isfinite(ghosts)):
        ghosts = dual[:, [0, -1]]
    with_ghosts = np.concatenate([ghosts[:, :1], dual, ghosts[:, 1:]], axis=1)
    return 0.5 * (with_ghosts[:, :-1] + with_ghosts[:, 1:])
