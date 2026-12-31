#!/usr/bin/env python3
"""
A uniform super-fast wind crosses an external field B0 that is not uniform, from an inflow face.

    B0 = b exp(-k x) (-sin(k y), cos(k y), 0)   curl and divergence free, periodic along y
    B1 = B_wind - B0                            initially, and on the inflow face

The total field is the wind's everywhere, a steady state: E = -V x B_wind. With cold ions and
electrons only the truncation of the mesh moves it:

* B0 has no current, but its discrete curl is not 0: J = b k (k dx)^2 / 6 at most, whose Hall
  term J x B / n is an electric field;
* on a refined level, B0 is that of the finer mesh and B1 still B_wind - (level-0 B0): the total
  field is off by (3/4) (k dx)^2 / 24 b, carried by V in E.

  --case cold      the departure from the wind is at most the first of them
  --case refined   same with a refined level on the face, at most the sum of both
  --case mask      the first, with a mask layer: it pulls B1 to B_wind - B0, nothing to do here
  --case restart   warm ions: a restarted run gives the files of the uninterrupted one, bit for bit
"""

import argparse
from pathlib import Path

import numpy as np

import pyphare.pharein as ph
from pyphare import cpp
from pyphare.pharesee.run import Run
from pyphare.simulator.simulator import Simulator, startMPI
from tests.functional.hybrid_inflow.inflow_common import finite

ph.NO_GUI()

cells, dl = (40, 32), (0.25, 0.25)
time_step, nbr_steps = 0.002, 300
restart_time, final_time = 0.5 * nbr_steps * time_step, nbr_steps * time_step
k = 2 * np.pi / (cells[1] * dl[1])
b = 0.5
V_wind = np.array([5.0, 0.0, 0.0])
B_wind = np.array([0.3, 0.5, 0.8])
outputs = Path("phare_outputs/hybrid_external_field")


def potential(x, y):
    return b / k * np.exp(-k * x) * np.cos(k * y)


def B0(x, y):
    dx, dy = dl
    return (
        (potential(x, y + dy / 2) - potential(x, y - dy / 2)) / dy,
        -(potential(x + dx / 2, y) - potential(x - dx / 2, y)) / dx,
        0.0 * x,
    )


def evolved_wind(component):
    return lambda x, y: B_wind[component] - B0(x, y)[component]


def uniform(value):
    return lambda x, y: value + 0.0 * x


def run(name, thermal, Te, refined, mask_layer=None, restart_options=None):
    ph.global_vars.sim = None
    diag_dir = str(outputs / name)
    B1 = [evolved_wind(component) for component in range(3)]
    masked = {} if mask_layer is None else {"mask_layer": mask_layer}
    boxes = {"L0": {"B0": [(0, 8), (19, 23)]}} if refined else {}
    sim = ph.Simulation(
        time_step=time_step,
        time_step_nbr=nbr_steps,
        cells=cells,
        dl=dl,
        refinement_boxes=boxes,
        domain_boundaries={
            "xlower": {
                "type": "super-magnetofast-hybrid-inflow",
                "B": tuple(B1),
                "velocity": tuple(V_wind),
                "populations": {"protons": {"density": 1.0, "vth": (thermal,) * 3}},
                **masked,
            },
            "xupper": {"type": "open"},
        },
        diag_options={
            "format": "phareh5",
            "options": {"dir": diag_dir, "mode": "overwrite"},
        },
        restart_options=restart_options,
    )
    ph.UserDefinedExternalField(a0z=potential)
    ph.MaxwellianFluidModel(
        **dict(zip(("bx", "by", "bz"), B1)),
        protons={
            "charge": 1,
            "density": uniform(1.0),
            **{f"vbulk{c}": uniform(v) for c, v in zip("xyz", V_wind)},
            **{f"vth{c}": uniform(thermal) for c in "xyz"},
            "nbr_part_per_cell": 20,
            "init": {"seed": 777},
        },
    )
    ph.ElectronModel(closure="isothermal", Te=Te)
    times = [final_time]
    for quantity in ("E", "B", "B1"):
        ph.ElectromagDiagnostics(quantity=quantity, write_timestamps=times)
    for quantity in ("charge_density", "bulkVelocity"):
        ph.FluidDiagnostics(quantity=quantity, write_timestamps=times)
    ph.ParticleDiagnostics(
        quantity="domain", population_name="protons", write_timestamps=times
    )
    Simulator(sim).run().reset()
    return diag_dir


def departure_from_the_wind(diag_dir):
    """Largest |B - B_wind| and |E + V x B_wind| over all the nodes of the domain."""
    run = Run(diag_dir)
    fields = (
        ("B", B_wind, run.GetB(final_time, all_primal=False)),
        ("E", -np.cross(V_wind, B_wind), run.GetE(final_time, all_primal=False)),
    )
    largest = 0.0
    for prefix, wind, hierarchy in fields:
        for level in hierarchy.levels(final_time).values():
            for patch in level.patches:
                for c, expected in zip("xyz", wind):
                    name = f"{prefix}{c}"
                    pd = patch.patch_datas[name]
                    inside = tuple(slice(g, -g) for g in pd.ghosts_nbr)
                    difference = np.abs(finite(pd.dataset[:][inside], name) - expected)
                    largest = max(largest, np.max(difference))
    return largest


def check_steady_wind(refined=False, mask_layer=None):
    diag_dir = run("wind", 0.0, 0.0, refined, mask_layer)
    if cpp.mpi_rank() != 0:
        return
    departure = departure_from_the_wind(diag_dir)
    hall = b * k * (k * dl[0]) ** 2 / 6 * np.linalg.norm(B_wind)
    level_jump = 0.75 * (k * dl[0]) ** 2 / 24 * b * V_wind[0]
    tolerance = hall + level_jump if refined else hall
    print(
        f"refined {refined}: departure from the wind {departure:.2e}, at most {tolerance:.2e}"
    )
    assert departure < tolerance


def datasets_at_final_time(path):
    import h5py

    found = {}

    def keep(name, item):
        if isinstance(item, h5py.Dataset) and name.startswith("t/"):
            found[name] = item[()]

    with h5py.File(path) as file:
        file.visititems(keep)
    return found


def check_restart():
    write = {"dir": str(outputs / "checkpoints"), "mode": "overwrite"}
    straight = run(
        "wind_straight",
        0.3,
        0.1,
        True,
        restart_options={**write, "timestamps": [restart_time]},
    )
    restarted = run(
        "wind_restarted",
        0.3,
        0.1,
        True,
        restart_options={**write, "restart_time": restart_time},
    )
    if cpp.mpi_rank() != 0:
        return
    files = sorted(Path(straight).glob("*.h5"))
    assert len(files) >= 6
    for path in files:
        expected = datasets_at_final_time(path)
        got = datasets_at_final_time(Path(restarted) / path.name)
        assert expected.keys() == got.keys() and expected
        for name, values in expected.items():
            np.testing.assert_array_equal(
                got[name], values, err_msg=f"{path.name} {name}"
            )
    print(f"{len(files)} files identical after the restart")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--case", choices=("cold", "refined", "mask", "restart"), default="cold"
    )
    case = parser.parse_args().case
    startMPI()
    if case == "restart":
        check_restart()
    elif case == "mask":
        check_steady_wind(mask_layer={"thickness": 12, "strength": 0.01, "ions": True})
    else:
        check_steady_wind(refined=case == "refined")
