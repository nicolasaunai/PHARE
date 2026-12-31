from ...core.phare_utilities import remembered
from ..boundary import add_face_quantity, add_face_vector, hybrid_inflow_faces
from ..boundary_layers import damping_layers, mask_layers
from .dict_populator import DictPopulator


def populateDict(sim):
    dp = DictPopulator()

    if sim.refinement == "tagging":
        dp.add_string(
            "simulation/AMR/refinement/tagging/hybrid_method", sim.tagging.method
        )
        dp.add_int(
            "simulation/AMR/refinement/tagging/hybrid_denoise",
            sim.tagging.denoise_for("hybrid", sim.ndim),
        )

    dp.add_string("simulation/algo/ion_updater/pusher/name", sim.particle_pusher)

    dp.add_double("simulation/algo/ohm/resistivity", sim.resistivity)
    dp.add_double("simulation/algo/ohm/hyper_resistivity", sim.hyper_resistivity)
    dp.add_enum_int("simulation/algo/ohm/hyper_mode", "HyperMode", sim.hyper_mode)
    _populate_damping_layers(dp, sim)
    _populate_mask_layers(dp, sim)
    _populate_external_field_at_inflow_faces(dp, sim)

    _populate_populations(dp, sim)
    _populate_electromagnetic(dp, sim)
    _populate_electrons(dp, sim)
    if sim.planet is not None:
        sim.planet.populate_dict(dp)


def _populate_external_field_at_inflow_faces(dp, sim):
    """The external field B0 as functions of the position, for the inflow faces: their B is the
    evolved part of the wind's field, and their E = -V x B takes the total one."""
    if sim.external_field is None:
        return

    # C++ asks for a component at a time, and each evaluation gives the three
    field = remembered(sim.external_field.field)

    def B0_component(i):
        # a face function also takes the time: B0 is static
        return lambda *coords_and_time: field(*coords_and_time[:-1])[i]

    B0 = [B0_component(i) for i in range(3)]
    for face, _ in hybrid_inflow_faces(sim.domain_boundaries):
        path = f"simulation/grid/domain_boundaries/{face.location}"
        add_face_vector(dp, path, "external_B", B0, sim.ndim)


def _populate_damping_layers(dp, sim):
    """Layers near the faces where Ohm's law raises the resistivity and the hyper-resistivity
    (see boundary_layers.read_damping_layer). Nothing is written when no face asks for one."""
    layers = damping_layers(sim)
    if not layers:
        return
    path = "simulation/algo/ohm/damping_layers"
    dp.add_size_t(f"{path}/count", len(layers))
    for i, layer in enumerate(layers):
        dp.add_int(f"{path}/{i}/direction", layer["direction"])
        dp.add_bool(f"{path}/{i}/lower", layer["lower"])
        for key in ("face", "thickness", "eta_max", "nu_max"):
            dp.add_double(f"{path}/{i}/{key}", layer[key])


def _populate_mask_layers(dp, sim):
    """Layers near the hybrid inflow faces where the solver masks the tangential B - B0, and the
    ions of the wind populations if asked (see boundary_layers.read_mask_layer). Nothing is
    written when no face asks for one."""
    layers = mask_layers(sim)
    if not layers:
        return
    path = "simulation/algo/mask_layers"
    dp.add_size_t(f"{path}/count", len(layers))
    # the strength is per level-0 step: a level of step dt applies F^(dt / time_step)
    dp.add_double(f"{path}/time_step", getattr(sim.time_stepper, "time_step", 0.0))
    for i, layer in enumerate(layers):
        dp.add_int(f"{path}/{i}/direction", layer["direction"])
        dp.add_bool(f"{path}/{i}/lower", layer["lower"])
        for key in ("face", "thickness", "strength"):
            dp.add_double(f"{path}/{i}/{key}", layer[key])
        # B0 and the wind: numbers, or functions read at the masked point and time
        add_face_vector(dp, f"{path}/{i}", "B0", layer["B0"], sim.ndim)
        dp.add_size_t(f"{path}/{i}/winds/count", len(layer["winds"]))
        for j, (name, wind) in enumerate(layer["winds"].items()):
            dp.add_string(f"{path}/{i}/winds/{j}/population", name)
            add_face_quantity(dp, f"{path}/{i}/winds/{j}/density", wind["density"], sim.ndim)
            add_face_vector(dp, f"{path}/{i}/winds/{j}", "velocity", wind["velocity"], sim.ndim)


def _populate_populations(dp, sim):
    init_model = sim.model
    modelDict = init_model.model_dict

    if init_model.nbr_populations() < 0:
        raise RuntimeError("Number of populations cannot be negative")
    dp.add_size_t("simulation/ions/nbrPopulations", init_model.nbr_populations())

    partinit = "particle_initializer"
    for pop_index, pop in enumerate(init_model.populations):
        pop_path = "simulation/ions/pop"
        partinit_path = pop_path + f"{pop_index:d}/" + partinit + "/"
        d = modelDict[pop]
        dp.add_string(pop_path + f"{pop_index:d}/name", pop)
        dp.add_double(pop_path + f"{pop_index:d}/mass", d["mass"])
        dp.add_string(partinit_path + "name", "maxwellian")

        dp.add_init_function(sim.ndim, partinit_path + "density", d["density"])
        for k in ["x", "y", "z"]:
            dp.add_init_function(
                sim.ndim, partinit_path + f"bulk_velocity_{k}", d[f"v{k}"]
            )
            dp.add_init_function(
                sim.ndim, partinit_path + f"thermal_velocity_{k}", d[f"vth{k}"]
            )
        dp.add_double(partinit_path + "charge", d["charge"])
        dp.add_string(partinit_path + "basis", "cartesian")
        if "init" in d and "seed" in d["init"]:
            dp.add_optional_size_t(partinit_path + "init/seed", d["init"]["seed"])

        dp.add_int(partinit_path + "nbr_part_per_cell", d["nbrParticlesPerCell"])
        dp.add_double(partinit_path + "density_cut_off", d["density_cut_off"])

        if "source" in d:
            _populate_ion_source(dp, sim, f"{pop_path}{pop_index:d}/source", d["source"])


def _populate_ion_source(dp, sim, path, source):
    dp.add_init_function(sim.ndim, f"{path}/rate", source["rate"])
    dp.add_double(f"{path}/thermal_velocity", source["vth"])
    dp.add_double(f"{path}/weight", source["weight"])
    for axis, component in zip("xyz", source["velocity"]):
        dp.add_double(f"{path}/velocity/{axis}", component)


def _populate_electromagnetic(dp, sim):
    modelDict = sim.model.model_dict

    dp.add_string("simulation/electromag/name", "EM")
    dp.add_string("simulation/electromag/electric/name", "E")
    dp.add_string("simulation/electromag/magnetic/name", "B")

    maginit_path = "simulation/electromag/magnetic/initializer/"
    dp.add_init_function(sim.ndim, maginit_path + "x_component", modelDict["bx"])
    dp.add_init_function(sim.ndim, maginit_path + "y_component", modelDict["by"])
    dp.add_init_function(sim.ndim, maginit_path + "z_component", modelDict["bz"])


def _populate_electrons(dp, sim):
    if sim.electrons is None:
        raise RuntimeError("Error - no electrons registered to this Simulation")

    for item in sim.electrons.dict_path():
        if isinstance(item[1], str):
            dp.add_string("simulation/" + item[0], item[1])
        else:
            dp.add_double("simulation/" + item[0], item[1])
