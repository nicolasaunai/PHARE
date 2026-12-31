#!/usr/bin/env python3
"""
Hybrid inflow whose plasma is a function of the position along the face and of the time.
2D, 40 x 32 cells of 0.2, x-lower inflow, x-upper open, y periodic, run with MPI.

--case yprofile   a wind that varies along the face, in pressure balance across it:
                      n(y) = 1 + 0.3 cos(2 pi y / Ly),  B = (0, 0, Bz(y)),  V = (2, 0, 0)
                      n(y) (vth^2 + Te) + Bz(y)^2 / 2 = constant
                  The box starts with the same plasma: it is an exact steady state, and
                  E = -V x B = (0, 2 Bz(y), 0) varies along the face too. Checked: n and Bz in
                  bands of 4 rows x 10 cells next to the face stay on n(y), Bz(y) (<= 8 %).
--case pulse      a uniform wind (V = 2 along B = (1, 0, 0), E = 0) with a density pulse in time
                      n(x, t) = 1 + 0.5 exp(-((t - x / V - 1) / 0.25)^2)
                      vth(x, t) = sqrt(0.19 / n - Te): n (vth^2 + Te) = 0.19, no pressure pulse
                  At a fixed temperature the pulse would be a pressure pulse and split into two
                  sound waves (V +- c_s); at a fixed pressure it is a contact wave, carried at V.
                  (The functions are read beyond the face, x < 0: the pulse is written as
                  carried by the wind.) Checked: the pulse peak passes x = 2 at t = 2 (+- 0.1),
                  its centre moves at V (+- 5 %), and brings Ly V 0.5 0.25 sqrt(pi) = 2.84 particles (+- 15 %).
--case amr        yprofile with a level 1 box against the face: level 1 holds the profile too.
--case mask       yprofile with a 12-cell mask layer (ions masked): the mask reads B0 and the
                  wind from the same functions, so it keeps the profile (<= 8 %).
--case mask_amr   mask and level 1 together.

Usage:  mpirun -n 4 python3 inflow_profile_2d.py --case yprofile [--order 1|2|3]
"""

import argparse

import numpy as np
from inflow_common import finite, profile_along, total_particles

import pyphare.pharein as ph
from pyphare import cpp
from pyphare.simulator.simulator import Simulator, startMPI

ph.NO_GUI()

CELLS, DL, DT, VTH, TE, PPC = (40, 32), 0.2, 0.005, 0.3, 0.1, 100
LY = CELLS[1] * DL
V0 = 2.0
T_TOTAL = VTH**2 + TE  # ion + electron temperature (m = 1)


def n_of_y(y):
    return 1.0 + 0.3 * np.cos(2 * np.pi * y / LY)


def bz_of_y(y):  # n T + Bz^2 / 2 = 1.3 T + 1 / 2: Bz = 1 where n is largest
    return np.sqrt(2 * (1.3 * T_TOTAL + 0.5 - T_TOTAL * n_of_y(y)))


def pulse(x, y, t):
    return 1.0 + 0.5 * np.exp(-(((t - x / V0 - 1.0) / 0.25) ** 2)) + 0.0 * y


def pulse_vth(x, y, t):  # n (vth^2 + Te) = T_TOTAL: the pulse carries no pressure
    return np.sqrt(T_TOTAL / pulse(x, y, t) - TE)


def setup(case, order):
    profile = case != "pulse"
    density = (lambda x, y: n_of_y(y) + 0.0 * x) if profile else pulse
    B = [0.0, 0.0, lambda x, y: bz_of_y(y) + 0.0 * x] if profile else [1.0, 0.0, 0.0]
    inflow = {
        "type": "super-magnetofast-hybrid-inflow",
        "velocity": [V0, 0.0, 0.0],
        "B": B,
        "populations": {
            "protons": {
                "density": density,
                "vth": [VTH] * 3 if profile else [pulse_vth] * 3,
            }
        },
    }
    if case.startswith("mask"):
        inflow["mask_layer"] = {"thickness": 12, "strength": 0.01, "ions": True}
    amr = {}
    if case in ("amr", "mask_amr"):
        amr = {
            "refinement_boxes": {"L0": {"B0": [(0, 4), (9, 27)]}}
        }  # as in inflow_amr_2d
    final_time = 3.0 if case == "pulse" else 2.0
    diag = f"phare_outputs/inflow_profile_{case}_o{order}"
    sim = ph.Simulation(
        smallest_patch_size=8,
        largest_patch_size=16,
        time_step=DT,
        final_time=final_time,
        cells=CELLS,
        dl=(DL, DL),
        interp_order=order,
        hyper_resistivity=0.001,
        domain_boundaries={"xlower": inflow, "xupper": {"type": "open"}},
        diag_options={
            "format": "phareh5",
            "options": {"dir": diag, "mode": "overwrite"},
        },
        **amr,
    )

    def const(c):
        return lambda x, y: c + 0.0 * x

    ph.MaxwellianFluidModel(
        bx=const(0.0) if profile else const(1.0),
        by=const(0.0),
        bz=(lambda x, y: bz_of_y(y) + 0.0 * x) if profile else const(0.0),
        protons={
            "charge": 1,
            "density": (lambda x, y: n_of_y(y) + 0.0 * x)
            if profile
            else (lambda x, y: pulse(x, y, 0.0)),
            "vbulkx": const(V0),
            "vbulky": const(0.0),
            "vbulkz": const(0.0),
            **{
                f"vth{c}": const(VTH)
                if profile
                else (lambda x, y: pulse_vth(x, y, 0.0))
                for c in "xyz"
            },
            "nbr_part_per_cell": PPC,
            "init": {"seed": 5},
        },
    )
    ph.ElectronModel(closure="isothermal", Te=TE)
    dump = 0.05 if case == "pulse" else 0.25
    ts = dump * np.arange(0, round(final_time / dump) + 1)
    ph.FluidDiagnostics(quantity="charge_density", write_timestamps=ts)
    ph.ElectromagDiagnostics(quantity="B", write_timestamps=ts)
    if case == "pulse":
        ph.ParticleDiagnostics(
            quantity="domain", population_name="protons", write_timestamps=[0.0, 2.6]
        )
    return sim, ts, diag


def bands(hier, name, level, ratio):
    """Mean of a primal quantity over bands of 4 coarse rows x the 10 coarse cells next to the
    face (each node once), and the y of each band's centre."""
    sums, counts = np.zeros(CELLS[1] // 4), np.zeros(CELLS[1] // 4)
    for patch in hier.level(level).patches:
        values = finite(np.asarray(patch.patch_datas[name][patch.box]), name)[:-1, :-1]
        x0, y0 = patch.box.lower
        for i in range(values.shape[0]):
            if (x0 + i) >= 10 * ratio:
                continue
            for j in range(values.shape[1]):
                band = ((y0 + j) // ratio) // 4
                sums[band] += values[i, j]
                counts[band] += 1
    y = (np.arange(CELLS[1] // 4) * 4 + 1.5) * DL  # node rows 4k .. 4k+3
    return sums / np.maximum(counts, 1), y, counts


def check_profile(run, ts, levels):
    worst_n = worst_b = 0.0
    for t in ts[1:]:
        hn, hb = run.GetNi(t), run.GetB(t)
        for level in levels:
            ratio = 2**level
            n, _, cn = bands(hn, "value", level, ratio)
            bz, _, _ = bands(hb, "z", level, ratio)
            # each band averages the nodes at its 4 rows: compare with the mean of n(y) there
            rows = (np.arange(CELLS[1] // 4)[:, None] * 4 + np.arange(4)[None, :]) * DL
            n_expected, b_expected = (
                n_of_y(rows).mean(axis=1),
                bz_of_y(rows).mean(axis=1),
            )
            ok = cn > 0
            worst_n = max(worst_n, float(np.max(np.abs(n[ok] / n_expected[ok] - 1))))
            worst_b = max(worst_b, float(np.max(np.abs(bz[ok] / b_expected[ok] - 1))))
    print(
        f"[measured] levels {levels}: worst |n / n(y) - 1| {worst_n:.4f}, "
        f"worst |Bz / Bz(y) - 1| {worst_b:.4f} (bands of 4 rows x 10 cells next to the face), "
        f"target <= 0.08",
        flush=True,
    )
    assert worst_n <= 0.08 and worst_b <= 0.08


def check_pulse(run, ts):
    # near the face the pulse keeps its shape: its peak passes x = 2 at t = 2. Further on the
    # thermal spread skews it (fast particles lead), so its speed is measured on its centre
    # (the mean x of n - 1 within 2 of where the wind carries it), which moves at about V
    series = [
        profile_along(run.GetNi(t), "value", 0)[1][10] for t in ts
    ]  # node 10: x = 2
    peak_time = float(ts[int(np.argmax(series))])
    centres = {}
    for t in (2.0, 2.5):
        x, n = profile_along(run.GetNi(t), "value", 0)
        x = x * DL
        window = np.abs(x - V0 * (t - 1.0)) < 2.0
        excess = n[window] - 1.0
        centres[t] = float(np.sum(x[window] * excess) / np.sum(excess))
    speed = (centres[2.5] - centres[2.0]) / 0.5
    n0 = total_particles(run, 0.0)
    t_in = 2.6  # the pulse is inside (centre x = 3.2), far from the open face
    gained = total_particles(run, t_in) - n0
    expected = LY * V0 * 0.5 * 0.25 * np.sqrt(np.pi)
    print(
        f"[measured] pulse peak at x = 2 at t = {peak_time:.2f} (expected 2.00 +- 0.1); "
        f"centre speed {speed:.3f} (expected {V0} +- 5 %); particles gained at t = {t_in}: "
        f"{gained:.3f} (expected {expected:.3f} +- 15 %)",
        flush=True,
    )
    assert abs(peak_time - 2.0) <= 0.1
    assert abs(speed / V0 - 1) <= 0.05
    assert abs(gained / expected - 1) <= 0.15


def main():
    p = argparse.ArgumentParser()
    p.add_argument(
        "--case",
        choices=("yprofile", "pulse", "amr", "mask", "mask_amr"),
        required=True,
    )
    p.add_argument("--order", type=int, default=1)
    a = p.parse_args()
    sim, ts, diag = setup(a.case, a.order)
    Simulator(sim).run()
    if cpp.mpi_rank() != 0:
        return
    from pyphare.pharesee.run import Run

    run = Run(diag)
    if a.case == "pulse":
        check_pulse(run, ts)
    else:
        check_profile(run, ts, [0, 1] if a.case.endswith("amr") else [0])


if __name__ == "__main__":
    startMPI()
    main()
