"""
What the 2D and the 3D decks have in common: the declaration of the simulation, the command line, the directories.

    Deck    the cases of a deck, their class, their budget, their options
    main    its command line

mercury_2d.py and mercury_3d.py are the scripts to run.
"""

import argparse
import dataclasses
import json
from dataclasses import dataclass, field
from pathlib import Path

from mercury_exosphere import EXOSPHERES
from mercury_run import DENSITY_FLOOR, WIND, variant

import pyphare.pharein as ph
from pyphare.pharein.restarts import find_latest_time_from_restarts

PARAMETERS_FILE = "parameters.json"  # next to the diagnostics, read by the scripts that look at a run

# The ghost cells are half as many again as the cells of a patch of this side
SMALLEST_PATCH = 10
SEED = 1973  # any number: two runs of the same deck on as many ranks draw the same ions

# {field of MercuryRun: what argparse needs for the option that replaces it}
FIELD_OPTIONS = {
    "mantle_resistivity_factor": {"type": float},
    "hyper_resistivity_factor": {"type": float},
    "time_step_factor": {"type": float},
    "half_width_factor": {"type": float},
    "start_front_factor": {"type": float},
    "particles_per_cell": {"type": int},
    "largest_patch": {"type": int},
    "run_length": {"type": float},
    "max_core_hours": {"type": float},
    "side_faces": {"choices": ("wind", "open")},
    "exosphere": {"choices": tuple(EXOSPHERES)},
    "exosphere_at_start": {"type": float},
}
# {option: (field, value, help)}
SWITCHES = {
    "no_core": ("has_core", False, "a body resistive to its centre"),
    "dump_particles": ("dump_particles", True, "at the end of the run"),
}


@dataclass(frozen=True)
class Deck:
    cases: dict
    run_class: type  # Mercury2D, Mercury3D
    budget_class: type
    outputs: Path
    description: str
    field_options: dict = field(default_factory=dict)  # more of FIELD_OPTIONS
    switches: dict = field(default_factory=dict)  # more of SWITCHES

    @property
    def all_field_options(self):
        return {**FIELD_OPTIONS, **self.field_options}

    @property
    def all_switches(self):
        return {**SWITCHES, **self.switches}

    def output_directory(self, parameters):
        return self.outputs / parameters.name

    def load_parameters(self, run_directory):
        values = json.loads((Path(run_directory) / PARAMETERS_FILE).read_text())
        tuples = {key: tuple(value) for key, value in values.items() if isinstance(value, list)}
        return self.run_class(**{**values, **tuples})


# ------------------------------------------------------------------------------- the simulation


def declare_simulation(parameters, outputs, checkpoints, restart_time=None):
    """The ph.Simulation and all that is declared on it. 'outputs' gets the diagnostics."""
    sim = ph.Simulation(
        cells=parameters.cells,
        dl=(parameters.mesh_size,) * parameters.ndim,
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
    outflow_layer = {
        "thickness": parameters.outflow_layer_cells,
        "eta_max": parameters.OUTFLOW_LAYER_RESISTIVITY,
    }
    return {
        "xlower": wind_face(parameters, "xlower"),
        "xupper": {"type": "open", "damping_layer": outflow_layer},
        **{location: side_face(parameters, location) for location in side_locations(parameters)},
    }


def side_locations(parameters):
    directions = "yz"[: parameters.ndim - 1]
    return [direction + side for direction in directions for side in ("lower", "upper")]


def side_face(parameters, location):
    return wind_face(parameters, location) if parameters.side_faces == "wind" else {"type": "open"}


def wind_face(parameters, location):
    return {
        "type": "super-magnetofast-hybrid-inflow",
        "B": parameters.start.inflow_face_functions(location),
        "velocity": (WIND.V, 0.0, 0.0),
        "populations": {"protons": {"density": 1.0, "vth": (WIND.ion_vth,) * 3}},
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
    # pharein wants functions of the coordinates
    ion_vth = {
        2: lambda x, y: WIND.ion_vth + 0.0 * x,
        3: lambda x, y, z: WIND.ion_vth + 0.0 * x,
    }[parameters.ndim]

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
        **exospheric_ions(parameters),
    )
    ph.ElectronModel(
        closure="isothermal", Te=WIND.Te, density_floor=DENSITY_FLOOR, hall_limiter=True
    )


def exospheric_ions(parameters):
    """{population: its arguments}, empty without an exosphere."""
    if parameters.exosphere is None:
        return {}
    exosphere = EXOSPHERES[parameters.exosphere]
    arguments = exosphere.population_arguments(
        parameters.planet, parameters.standoff, parameters.exosphere_at_start, SEED
    )
    return {exosphere.population: arguments}


def declare_diagnostics(parameters):
    """A frame per dump_period."""
    times = parameters.dump_times
    for quantity in parameters.DUMPED_FIELDS:
        ph.ElectromagDiagnostics(quantity=quantity, write_timestamps=times)
    for quantity in ("charge_density", "bulkVelocity"):
        ph.FluidDiagnostics(quantity=quantity, write_timestamps=times)
    ph.InfoDiagnostics(quantity="absorbed_ions", write_timestamps=times)
    if parameters.exosphere is not None:
        ph.InfoDiagnostics(quantity="created_ions", write_timestamps=times)
        ph.FluidDiagnostics(
            quantity="density",
            population_name=EXOSPHERES[parameters.exosphere].population,
            write_timestamps=times,
        )
    if parameters.dump_particles:
        ph.ParticleDiagnostics(
            quantity="domain", population_name="protons", write_timestamps=times[-1:]
        )


# ---------------------------------------------------------------------------------- command line


def save_parameters(parameters, outputs):
    outputs.mkdir(parents=True, exist_ok=True)
    text = json.dumps(dataclasses.asdict(parameters), indent=2)
    (outputs / PARAMETERS_FILE).write_text(text)


def option(name):
    return "--" + name.replace("_", "-")


def parse_arguments(deck, arguments=None):
    parser = argparse.ArgumentParser(
        description=deck.description, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--case", choices=deck.cases, required=True)
    parser.add_argument("--budget", action="store_true", help="print the numbers and stop")
    parser.add_argument("--restart", action="store_true", help="from the latest checkpoint")
    parser.add_argument("--no-fine-level", action="store_true", help="drop the finest level")
    for name, (_, _, explanation) in deck.all_switches.items():
        parser.add_argument(option(name), action="store_true", help=explanation)
    for name, for_argparse in deck.all_field_options.items():
        parser.add_argument(option(name), **for_argparse)
    return parser.parse_args(arguments)


def parameters_from(deck, options):
    case = deck.cases[options.case]
    changes = {
        name: value
        for name in deck.all_field_options
        if (value := getattr(options, name)) is not None
    }
    for name, (changed, value, _) in deck.all_switches.items():
        if getattr(options, name):
            changes[changed] = value
    if options.no_fine_level:
        changes |= variant(case, **changes).without_finest_level()
    return variant(case, **changes)


def main(deck):
    options = parse_arguments(deck)
    parameters = parameters_from(deck, options)
    budget = deck.budget_class(parameters)
    if options.budget:
        print(budget.table())
        budget.check()
        return
    budget.check()
    if not options.restart:
        refuse_to_mix_runs(deck.output_directory(parameters))
    run(deck, parameters, options.restart)


def refuse_to_mix_runs(outputs):
    """The checkpoints of an older run would be taken for those of the new one by '--restart'."""
    if (outputs / PARAMETERS_FILE).exists():
        raise FileExistsError(f"{outputs} holds a run: move it away, or go on with --restart")


def run(deck, parameters, restart):
    from pyphare import cpp
    from pyphare.simulator.simulator import Simulator, startMPI

    startMPI()
    cpp.mpi_barrier()  # rank 0 writes in the directory once all ranks have looked at it
    outputs = deck.output_directory(parameters)
    checkpoints = outputs / "checkpoints"
    restart_time = latest_checkpoint(checkpoints) if restart else None
    if restart:
        # opening the diagnostics of the first part again would erase them
        outputs = outputs / f"from_{restart_time:g}"
    if cpp.mpi_rank() == 0:
        print(deck.budget_class(parameters).table(), flush=True)
        save_parameters(parameters, outputs)
    sim = declare_simulation(parameters, outputs, checkpoints, restart_time)
    Simulator(sim).run().reset()


def latest_checkpoint(checkpoints):
    time = find_latest_time_from_restarts({"dir": str(checkpoints)})
    if time is None:
        raise FileNotFoundError(f"no checkpoint in {checkpoints}")
    return time
