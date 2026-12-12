"""
Movies of the open-boundary functional runs (Nicolas: one artifact with movies and each test explained).

    render_frames(frames_dir, count, draw)   one PNG per frame, draw(fig, k) fills a fresh figure
    assemble(frames_dir, mp4)                ffmpeg if installed (H.264, yuv420p, even sizes); else the PNGs stay
    wind_movie(run_dir, reference_dir, wind) space-time picture + animated profiles (n, V_x, B_t, E_t)
    face_movie(run_dir, wind)                the last 30 cells in 2D (B_z, B_x, n) + rms over y versus x and t
    pulse_movie(run_dir, reference_dir)      the pulse leaving the short box, next to the long periodic box
    map_frame(...)                           2D maps with the faces drawn and optional patch boxes (Harris, AMR)

Matplotlib only, backend Agg: nothing opens a window, it runs on rank 0 after the simulation.
"""

import shutil
import subprocess
from pathlib import Path

import numpy as np

FPS = 12
FACE_COLOURS = {"open": "tab:orange", "driven": "tab:blue", "s1": "tab:green", "inflow": "tab:blue"}


def _pyplot():
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    return plt


def render_frames(frames_dir, count, draw, figsize=(12, 7), dpi=100):
    """Frames frame_00000.png ... in frames_dir (emptied first)."""
    plt = _pyplot()
    frames_dir = Path(frames_dir)
    if frames_dir.exists():
        for old in frames_dir.glob("frame_*.png"):
            old.unlink()
    frames_dir.mkdir(parents=True, exist_ok=True)
    for k in range(count):
        fig = plt.figure(figsize=figsize, dpi=dpi)
        draw(fig, k)
        fig.savefig(frames_dir / f"frame_{k:05d}.png")
        plt.close(fig)
    return frames_dir


def assemble(frames_dir, mp4, fps=FPS):
    """frames_dir/frame_%05d.png -> mp4 with ffmpeg. Returns the mp4 path, or None (frames kept)."""
    ffmpeg = shutil.which("ffmpeg")
    if ffmpeg is None:
        print(f"[movies] no ffmpeg: frames kept in {frames_dir}")
        return None
    command = [ffmpeg, "-y", "-loglevel", "error", "-framerate", str(fps), "-i", str(Path(frames_dir) / "frame_%05d.png"),
               "-vf", "pad=ceil(iw/2)*2:ceil(ih/2)*2", "-c:v", "libx264", "-pix_fmt", "yuv420p", str(mp4)]
    if subprocess.run(command).returncode != 0:
        print(f"[movies] ffmpeg failed: frames kept in {frames_dir}")
        return None
    print(f"[movies] {mp4}")
    return Path(mp4)


def _load(directory):
    path = Path(directory) / "profiles.npz"
    return dict(np.load(path)) if path.exists() else None


def _rolling_std(series, half_window=5):
    """Std over +-half_window dumps at each dump and node: the noise band of a reference."""
    out = np.empty_like(series)
    for k in range(series.shape[0]):
        lo, hi = max(0, k - half_window), min(series.shape[0], k + half_window + 1)
        out[k] = series[lo:hi].std(axis=0)
    return out


# --------------------------------------------------------------------------------------------
# uniform wind
# --------------------------------------------------------------------------------------------


def _wind_fields(wind):
    """(name, label, nominal value) of what the wind movie shows: n, V_x, the B_t and E_t the wind carries."""
    fields = [("n", "n", 1.0), ("Vx", "V_x", float(wind.V[0]))]
    tangential = [("By", 1), ("Bz", 2)]
    name, c = max(tangential, key=lambda item: abs(wind.B[item[1]]))
    fields.append((name, f"B_{'yz'[c - 1]}", float(wind.B[c])))
    E_name = "Ey" if abs(wind.E[1]) >= abs(wind.E[2]) else "Ez"
    fields.append((E_name, f"E_{E_name[1]}", float(wind.E[1 if E_name == "Ey" else 2])))
    return fields


def _relative(values, nominal):
    return 100 * (values / nominal - 1) if nominal != 0 else values


def wind_movie(run_dir, reference_dir, wind, title=""):
    """spacetime.png and profiles.mp4 (or frames) in run_dir."""
    plt = _pyplot()
    run_dir = Path(run_dir)
    data = _load(run_dir)
    reference = _load(reference_dir) if reference_dir else None
    if data is None:
        return
    t, dx = data["t"], float(data["dx"])
    fields = _wind_fields(wind)
    nbr = t.size if reference is None else min(t.size, reference["t"].size)

    # space-time: the run in % of the wind (top), the run minus the reference (bottom)
    rows = 1 if reference is None else 2
    fig, axes = plt.subplots(rows, len(fields), figsize=(4 * len(fields), 3.6 * rows), squeeze=False,
                             constrained_layout=True)
    for column, (name, label, nominal) in enumerate(fields):
        values = data[name][:nbr]
        x = (np.arange(values.shape[1]) + (0.5 if values.shape[1] == data["n"].shape[1] - 1 else 0.0)) * dx
        panels = [(_relative(values, nominal), f"{label}: run" + (" (% of the wind)" if nominal else ""))]
        if reference is not None:
            panels.append((_relative(values, nominal) - _relative(reference[name][:nbr], nominal),
                           f"{label}: run - reference" + (" (% of the wind)" if nominal else "")))
        for row, (image, panel_title) in enumerate(panels):
            limit = max(np.percentile(np.abs(image), 99), 1e-6)
            mesh = axes[row][column].pcolormesh(x, t[:nbr], image, cmap="RdBu_r", vmin=-limit, vmax=limit,
                                                shading="auto")
            axes[row][column].set_title(panel_title, fontsize=10)
            axes[row][column].set_xlabel("x")
            axes[row][column].set_ylabel("t")
            fig.colorbar(mesh, ax=axes[row][column])
    fig.suptitle(title or run_dir.name, fontsize=11)
    fig.savefig(run_dir / "spacetime.png", dpi=110)
    plt.close(fig)

    # animated profiles, with the reference and its noise band
    band = {name: _rolling_std(reference[name][:nbr]) for name, _, _ in fields} if reference is not None else {}
    # one y range per field for the whole movie: what the run reaches, at least +-2 % of the wind
    spread = {name: max(1.1 * np.percentile(np.abs(data[name][:nbr] - nominal), 99.8),
                        0.02 * abs(nominal) if nominal else 0.01) for name, _, nominal in fields}

    def draw(fig, k):
        axes = fig.subplots(len(fields), 1, sharex=True)
        for ax, (name, label, nominal) in zip(axes, fields):
            values = data[name][k]
            x = (np.arange(values.size) + (0.5 if values.size == data["n"].shape[1] - 1 else 0.0)) * dx
            if reference is not None:
                ref = reference[name][k]
                ax.fill_between(x, ref - 2 * band[name][k], ref + 2 * band[name][k], color="0.85",
                                label="reference +- 2 sigma")
                ax.plot(x, ref, color="0.4", lw=1, label="reference")
            ax.plot(x, values, color="tab:red", lw=1.2, label="run")
            ax.axhline(nominal, color="k", ls=":", lw=0.8)
            ax.axvline(x[-1] if values.size == data["n"].shape[1] else x[-1] + 0.5 * dx, color=FACE_COLOURS["open"],
                       lw=2)
            ax.set_ylabel(label)
            ax.set_ylim(nominal - spread[name], nominal + spread[name])
        axes[0].legend(loc="upper left", fontsize=8, ncol=3)
        axes[-1].set_xlabel("x (the open face is the orange line)")
        fig.suptitle(f"{title or run_dir.name}   t = {t[k]:.1f}", fontsize=11)

    frames = render_frames(run_dir / "frames", nbr, draw, figsize=(10, 8))
    assemble(frames, run_dir / "profiles.mp4")


def face_movie(run_dir, wind, title="", cells_shown=30):
    """face.mp4 (or frames in face_frames/) from face_maps.npz: the last `cells_shown` cells of the box in 2D,
    B_z, B_x, n minus the wind, one fixed colour scale per field for the whole movie (a growing pattern
    shows as a growing pattern), and the rms over y versus x at this time with its history at the face."""
    plt = _pyplot()
    run_dir = Path(run_dir)
    path = run_dir / "face_maps.npz"
    if not path.exists():
        return
    maps = dict(np.load(path))
    t, dx = maps["t"], float(maps["dx"])
    nominal = {"Bz": float(wind.B[2]), "Bx": float(wind.B[0]), "n": 1.0}
    labels = {"Bz": "B_z - wind", "Bx": "B_x - wind", "n": "n - wind"}
    shown = {}
    for name in nominal:
        offset_x, offset_y = maps[f"{name}_offset"]
        window = maps[name][:, -(cells_shown + (1 if offset_x == 0.0 else 0)):, :] - nominal[name]
        x = (np.arange(maps[name].shape[1]) + offset_x)[-window.shape[1]:] * dx
        y = (np.arange(window.shape[2]) + offset_y) * dx
        limit = max(float(np.nanpercentile(np.abs(window), 99.8)), 1e-6)
        shown[name] = (window, x, y, limit)
    rms = {name: np.sqrt(np.nanmean((maps[name] - np.nanmean(maps[name], axis=-1, keepdims=True)) ** 2, axis=-1))
           for name in nominal}
    x_all = {name: (np.arange(maps[name].shape[1]) + maps[f"{name}_offset"][0]) * dx for name in nominal}
    face_x = x_all["n"][-1]
    near = {name: values[:, -5:].max(axis=1) for name, values in rms.items()}
    rms_top = 1.1 * max(float(np.nanmax(values)) for values in rms.values())
    colours = {"Bz": "tab:red", "Bx": "tab:blue", "n": "k"}

    def draw(fig, k):
        axes = fig.subplots(2, 3, gridspec_kw={"height_ratios": [3, 2]})
        for ax, (name, (window, x, y, limit)) in zip(axes[0], shown.items()):
            mesh = ax.pcolormesh(x, y, window[k].T, cmap="RdBu_r", vmin=-limit, vmax=limit, shading="nearest")
            ax.axvline(face_x, color=FACE_COLOURS["open"], lw=4)
            ax.set_title(labels[name], fontsize=10)
            ax.set_xlabel("x")
            fig.colorbar(mesh, ax=ax)
        axes[0][0].set_ylabel("y (periodic)")
        for name, values in rms.items():
            axes[1][0].plot(x_all[name], values[k], color=colours[name], lw=1, label=name)
        axes[1][0].axvline(face_x, color=FACE_COLOURS["open"], lw=2)
        axes[1][0].set_ylim(0, rms_top)
        axes[1][0].set_title("rms over y, whole box", fontsize=10)
        axes[1][0].legend(fontsize=8)
        for name, values in near.items():
            axes[1][1].semilogy(t, np.maximum(values, 1e-6), color=colours[name], lw=1, label=name)
        axes[1][1].axvline(t[k], color="0.5", lw=0.8)
        axes[1][1].set_title("rms over y, worst of the last 5 cells", fontsize=10)
        axes[1][1].set_xlabel("t")
        axes[1][2].axis("off")
        axes[1][2].text(0.0, 0.9, f"t = {t[k]:.1f}\nB = {tuple(round(float(b), 3) for b in wind.B)}\n"
                        f"V = {tuple(round(float(v), 3) for v in wind.V[:2])}\n"
                        "orange line: the face under test", va="top", fontsize=10)
        fig.suptitle(title or run_dir.name, fontsize=11)

    frames = render_frames(run_dir / "face_frames", t.size, draw, figsize=(13, 7))
    assemble(frames, run_dir / "face.mp4")


# --------------------------------------------------------------------------------------------
# pulses
# --------------------------------------------------------------------------------------------


def pulse_movie(run_dir, reference_dir, background, title="", shown=None):
    """pulse.mp4: n - n0 and B_z - B0 (or V_x) along x, the short box above, the long periodic box below with
    the window of the short box marked. `shown`: other panels, as (name, label, background value)."""
    plt = _pyplot()
    run_dir = Path(run_dir)
    data = _load(run_dir)
    reference = _load(reference_dir) if reference_dir else None
    if data is None:
        return
    t, dx = data["t"], float(data["dx"])
    nbr = t.size if reference is None else min(t.size, reference["t"].size)
    if shown is None:
        shown = [("n", "n - n0", background["n"])]
        if "Bz" in background:  # fast pulse: B_z is compressed with n
            shown.append(("Bz", "B_z - B0", background["Bz"]))
        shown.append(("Vx", "V_x", 0.0))
    cells = int(data["cells"])
    offset = 0.0
    if reference is not None:
        offset = 0.5 * (int(reference["cells"]) - cells) * dx
    # over the whole run: an alfven pulse starts with V_y = 0
    limits = {name: 1.2 * max(np.abs(data[name][:nbr] - value).max(), 1e-6) for name, _, value in shown}

    def draw(fig, k):
        rows = 2 if reference is not None else 1
        axes = fig.subplots(rows, len(shown), squeeze=False)
        for column, (name, label, value) in enumerate(shown):
            values = data[name][k] - value
            x = (np.arange(values.size) + (0.5 if values.size == cells else 0.0)) * dx + offset
            ax = axes[0][column]
            ax.plot(x, values, color="tab:red")
            for face in (offset, offset + cells * dx):
                ax.axvline(face, color=FACE_COLOURS["open"], lw=2)
            ax.set_ylim(-limits[name], limits[name])
            if reference is not None:  # same x axis as the long box below, so the pulse is followed out
                ax.set_xlim(0.0, int(reference["cells"]) * dx)
            ax.set_title(f"{label}: box with two open faces", fontsize=9)
            if reference is not None:
                ref = reference[name][k] - value
                xr = (np.arange(ref.size) + (0.5 if ref.size == int(reference["cells"]) else 0.0)) * dx
                ax = axes[1][column]
                ax.plot(xr, ref, color="0.3")
                ax.axvspan(offset, offset + cells * dx, color="tab:orange", alpha=0.12)
                ax.set_ylim(-limits[name], limits[name])
                ax.set_title(f"{label}: long periodic box (shaded: the short box)", fontsize=9)
                ax.set_xlabel("x")
        fig.suptitle(f"{title or run_dir.name}   t = {t[k]:.1f}", fontsize=11)

    frames = render_frames(run_dir / "frames", nbr, draw, figsize=(14, 6))
    assemble(frames, run_dir / "pulse.mp4")


# --------------------------------------------------------------------------------------------
# 2D maps (Harris, AMR)
# --------------------------------------------------------------------------------------------


def _frame_scale(image):
    """(vmin, vmax) of one frame: +-99.5th percentile of |image| if it changes sign, else its range."""
    limit = max(float(np.nanpercentile(np.abs(image), 99.5)), 1e-9)
    if np.nanmin(image) < 0 < np.nanmax(image):
        return -limit, limit
    return float(np.nanmin(image)), float(np.nanmax(image))


def map_frame(fig, maps, extent, faces, title, boxes=(), contours=None, side_plot=None, scales=None,
              contour_levels=None):
    """One frame: one panel per map (name -> 2D array [x, y] on nodes), the domain faces drawn in colour
    (faces: {'xlower': kind, ...}, kind in FACE_COLOURS), optional rectangles (patch boxes, in x, y units),
    optional contour lines (a flux function, same shape; contour_levels, else 24 levels of this frame), optional
    side plots: fn(ax) or a list of them. scales: {name: (vmin, vmax)} fixed by the caller (else per frame); a
    scale that changes sign is drawn red-blue."""
    from matplotlib.patches import Rectangle

    side_plots = [] if side_plot is None else (list(side_plot) if isinstance(side_plot, (list, tuple)) else [side_plot])
    panels = len(maps) + len(side_plots)
    columns = 2
    rows = (panels + 1) // 2
    axes = fig.subplots(rows, columns, squeeze=False).ravel()
    x0, x1, y0, y1 = extent
    for panel, (ax, (label, image)) in enumerate(zip(axes, maps.items())):
        vmin, vmax = (scales or {}).get(label) or _frame_scale(image)
        mesh = ax.imshow(image.T, origin="lower", extent=extent, aspect="auto",
                         cmap="RdBu_r" if vmin < 0 < vmax else "viridis", vmin=vmin, vmax=vmax)
        fig.colorbar(mesh, ax=ax)
        if contours is not None and panel == 0:  # the field lines on the first map only
            xs = np.linspace(x0, x1, contours.shape[0])
            ys = np.linspace(y0, y1, contours.shape[1])
            ax.contour(xs, ys, contours.T, levels=24 if contour_levels is None else contour_levels, colors="k",
                       linewidths=0.4)
        for location, kind in faces.items():
            colour = FACE_COLOURS.get(kind, "k")
            if location.startswith("x"):
                xf = x0 if location == "xlower" else x1
                ax.plot([xf, xf], [y0, y1], color=colour, lw=4, clip_on=False)
            else:
                yf = y0 if location == "ylower" else y1
                ax.plot([x0, x1], [yf, yf], color=colour, lw=4, clip_on=False)
        for (bx0, by0, bx1, by1) in boxes:
            ax.add_patch(Rectangle((bx0, by0), bx1 - bx0, by1 - by0, fill=False, edgecolor="magenta", lw=1.2))
        ax.set_title(label, fontsize=10)
    for offset, plot in enumerate(side_plots):
        plot(axes[len(maps) + offset])
    for ax in axes[panels:]:
        ax.axis("off")
    fig.suptitle(title, fontsize=11)


def flux_function(Bx, By, dx, dy):
    """A_z with B_x = dA/dy, B_y = -dA/dx, on the node arrays [x, y] (A = 0 at the lower-left node)."""
    along_bottom = -np.concatenate([[0.0], np.cumsum(0.5 * (By[1:, 0] + By[:-1, 0]) * dx)])
    up_columns = np.concatenate([np.zeros((Bx.shape[0], 1)), np.cumsum(0.5 * (Bx[:, 1:] + Bx[:, :-1]) * dy, axis=1)],
                                axis=1)
    return along_bottom[:, None] + up_columns
