#!/usr/bin/env python3
"""
2D Mercury in a hybrid PIC + AMR run: a southward line dipole, an absorbing planet with a resistive
mantle over a conducting core, a super-fast wind.

                     prescribed wind (By = 0)
            +----------------------------------------+
     wind   |            .  bow shock                |
     n = 1  |  -->     .     +----------+            |
     V = 5  |  -->    .      | L1  ( )  |        :   | outflow, behind
     B = z  |  -->     .     +----------+        :   | a damping layer
            |            .                           |
            +----------------------------------------+
                     prescribed wind (By = 0)

The case 'southward' turns a part of the wind's field into the plane, against the planet's. By is then -b on the side
faces, uniform: it stays. Its body has no conducting core, see README.md.

    python3 mercury_2d.py --case scan --budget                   the numbers, no run
    mpirun -n 4 python3 -u mercury_2d.py --case smoke            the first run
    mpirun -n 16 python3 -u mercury_2d.py --case scan --dipole-strength-factor 1.4

Every number comes from mercury_parameters.py, which says where it comes from. The run refuses to
start if a budget of mercury_budget.py is broken.

* The model's bx, by, bz are B1 = B - B0, B0 being the dipole. So is the B of a prescribed face.
* Side faces: the wind, tangent to them. They impose Ez = -V By with the By of the start, so By has
  to be uniform on them or it grows for ever: the start ends its magnetosphere before them. A shock that
  reaches them has no way out (they hold the magnetic flux and let the ions go), hence the wide
  box. '--side-faces open' replaces them by outflow faces, which drain a plasma that does not
  leave fast enough.
"""

import argparse
import dataclasses
import json
from pathlib import Path

from mercury_budget import Budget
from mercury_parameters import (
    CASES,
    DENSITY_FLOOR,
    OUTFLOW_LAYER_RESISTIVITY,
    WIND,
    Mercury2D,
    variant,
)

import pyphare.pharein as ph
from pyphare.pharein.restarts import find_latest_time_from_restarts

OUTPUTS = Path("phare_outputs/mercury_2d")
PARAMETERS_FILE = "parameters.json"  # next to the diagnostics, read by mercury_2d_look.py

# The ghost cells are half as many again as the cells of a patch of this side
SMALLEST_PATCH = 10
SEED = 1973  # any number: two runs of the same deck on as many ranks draw the same ions


def output_directory(parameters):
    return OUTPUTS / parameters.name


def declare_simulation(parameters, outputs, checkpoints, restart_time=None):
    """The ph.Simulation and all that is declared on it. 'outputs' gets the diagnostics."""
    sim = ph.Simulation(
        cells=parameters.cells,
        dl=(parameters.mesh_size,) * 2,
        time_step=parameters.time_step,
        final_time=parameters.final_time,
        **parameters.refinement,
        smallest_patch_size=SMALLEST_PATCH,
        largest_patch_size=parameters.largest_patch,
        interp_order=1,
        hyper_resistivity=parameters.hyper_resistivity,
        hyper_mode="spatial",
        domain_boundaries=domain_boundaries(parameters),
        diag_options={
            "format": "phareh5",
            "options": {"dir": str(outputs), "mode": "overwrite"},
        },
        restart_options=restart_options(parameters, checkpoints, restart_time),
    )
    declare_planet(parameters)
    ph.DipoleExternalField(**parameters.dipole.external_field_arguments())
    declare_plasma(parameters)
    declare_diagnostics(parameters)
    return sim


def domain_boundaries(parameters):
    def wind(location):
        return {
            "type": "super-magnetofast-hybrid-inflow",
            "B": parameters.start.inflow_face_functions(location),
            "velocity": (WIND.V, 0.0, 0.0),
            "populations": {"protons": {"density": 1.0, "vth": (WIND.ion_vth,) * 3}},
        }

    def side(location):
        return wind(location) if parameters.side_faces == "wind" else {"type": "open"}

    outflow_layer = {
        "thickness": parameters.outflow_layer_cells,
        "eta_max": OUTFLOW_LAYER_RESISTIVITY,
    }
    return {
        "xlower": wind("xlower"),
        "xupper": {"type": "open", "damping_layer": outflow_layer},
        "ylower": side("ylower"),
        "yupper": side("yupper"),
    }


def restart_options(parameters, checkpoints, restart_time):
    options = {"dir": str(checkpoints), "mode": "overwrite"}
    if restart_time is None:
        return {**options, "timestamps": parameters.restart_times}
    # pharein refuses the times before the restart
    still_to_write = [time for time in parameters.restart_times if time > restart_time]
    return {**options, "restart_time": restart_time, "timestamps": still_to_write}


def declare_planet(parameters):
    core = {"core_radius": parameters.planet.core_radius} if parameters.has_core else {}
    ph.Planet(
        center=parameters.centre,
        radius=parameters.planet.radius,
        mantle_resistivity=parameters.mantle_resistivity,
        **core,
    )


def declare_plasma(parameters):
    start = parameters.start

    def ion_vth(x, y):
        return WIND.ion_vth + 0.0 * x

    ph.MaxwellianFluidModel(
        **dict(zip(("bx", "by", "bz"), start.magnetic_functions(), strict=True)),
        protons={
            "charge": 1,
            "mass": 1,
            "density": start.density_function(),
            **dict(zip(("vbulkx", "vbulky", "vbulkz"), start.velocity_functions(), strict=True)),
            **dict.fromkeys(("vthx", "vthy", "vthz"), ion_vth),
            "nbr_part_per_cell": parameters.particles_per_cell,
            "init": {"seed": SEED},
        },
    )
    ph.ElectronModel(
        closure="isothermal", Te=WIND.Te, density_floor=DENSITY_FLOOR, hall_limiter=True
    )


def declare_diagnostics(parameters):
    """A frame per dump_period. GetJ needs B1; the limiter map needs the total B."""
    times = parameters.dump_times
    for quantity in ("E", "B", "B1"):
        ph.ElectromagDiagnostics(quantity=quantity, write_timestamps=times)
    for quantity in ("charge_density", "bulkVelocity"):
        ph.FluidDiagnostics(quantity=quantity, write_timestamps=times)
    ph.InfoDiagnostics(quantity="absorbed_ions", write_timestamps=times)
    if parameters.dump_particles:
        ph.ParticleDiagnostics(
            quantity="domain", population_name="protons", write_timestamps=times[-1:]
        )


# ---------------------------------------------------------------------------------- command line


def save_parameters(parameters, outputs):
    outputs.mkdir(parents=True, exist_ok=True)
    text = json.dumps(dataclasses.asdict(parameters), indent=2)
    (outputs / PARAMETERS_FILE).write_text(text)


def load_parameters(run_directory):
    values = json.loads((Path(run_directory) / PARAMETERS_FILE).read_text())
    return Mercury2D(**{**values, "refined_regions": tuple(values["refined_regions"])})


# command-line options that replace a field of Mercury2D, with its type
NUMBERS = {
    "southward_IMF": float,
    "dipole_strength_factor": float,
    "mantle_resistivity_factor": float,
    "hyper_resistivity_factor": float,
    "time_step_factor": float,
    "half_width_factor": float,
    "particles_per_cell": int,
    "largest_patch": int,
    "run_length": float,
    "max_core_hours": float,
}


def parse_arguments(arguments=None):
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--case", choices=CASES, required=True)
    parser.add_argument("--budget", action="store_true", help="print the numbers and stop")
    parser.add_argument("--restart", action="store_true", help="from the latest checkpoint")
    parser.add_argument("--no-core", action="store_true", help="a body resistive to its centre")
    parser.add_argument("--no-fine-level", action="store_true", help="drop the finest level")
    parser.add_argument(
        "--no-steady-shock",
        action="store_true",
        help="accept a run too short, too small or too coarse to measure the bow shock",
    )
    parser.add_argument("--dump-particles", action="store_true", help="at the end of the run")
    parser.add_argument("--side-faces", choices=("wind", "open"))
    for name, number in NUMBERS.items():
        parser.add_argument("--" + name.replace("_", "-"), type=number)
    return parser.parse_args(arguments)


def parameters_from(options):
    case = CASES[options.case]
    changes = {
        name: value
        for name in (*NUMBERS, "side_faces")
        if (value := getattr(options, name)) is not None
    }
    if options.no_core:
        changes["has_core"] = False
    if options.no_fine_level:
        changes["refined_regions"] = case.refined_regions[:-1]
    if options.no_steady_shock:
        changes["measures_bow_shock"] = False
    if options.dump_particles:
        changes["dump_particles"] = True
    return variant(case, **changes)


def main():
    options = parse_arguments()
    parameters = parameters_from(options)
    budget = Budget(parameters)
    if options.budget:
        print(budget.table())
        budget.check()
        return
    budget.check()
    if not options.restart:
        refuse_to_mix_runs(output_directory(parameters))
    run(parameters, options.restart)


def refuse_to_mix_runs(outputs):
    """The checkpoints of an older run would be taken for those of the new one by '--restart'."""
    if (outputs / PARAMETERS_FILE).exists():
        raise FileExistsError(f"{outputs} holds a run: move it away, or go on with --restart")


def run(parameters, restart):
    from pyphare import cpp
    from pyphare.simulator.simulator import Simulator, startMPI

    startMPI()
    cpp.mpi_barrier()  # rank 0 writes in the directory once all ranks have looked at it
    outputs = output_directory(parameters)
    checkpoints = outputs / "checkpoints"
    restart_time = latest_checkpoint(checkpoints) if restart else None
    if restart:
        # opening the diagnostics of the first part again would erase them
        outputs = outputs / f"from_{restart_time:g}"
    if cpp.mpi_rank() == 0:
        print(Budget(parameters).table(), flush=True)
        save_parameters(parameters, outputs)
    sim = declare_simulation(parameters, outputs, checkpoints, restart_time)
    Simulator(sim).run().reset()


def latest_checkpoint(checkpoints):
    time = find_latest_time_from_restarts({"dir": str(checkpoints)})
    if time is None:
        raise FileNotFoundError(f"no checkpoint in {checkpoints}")
    return time


if __name__ == "__main__":
    main()
