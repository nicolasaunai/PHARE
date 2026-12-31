"""
The files a Mercury run would write, with a known answer, for the tests of the scripts that look at runs.
"""

from pathlib import Path

import h5py  # noqa: TID253  only the tests come here
import mercury_deck
import mercury_references as references
import numpy as np
from mercury_fields import centred_curl


class MadeUpRun:
    """The start of the deck, which has its current sheet at the front of the start, and a bow shock added in front of
    it, a plane 'shock_distance' ahead of the planet. Two levels, one patch per box. With 'compress_field',
    Bz - B0z follows the density of the shock, down to the planet."""

    compression = references.perpendicular_shock_compression(5.0, 0.65, 0.65)
    absorbed_per_time = 30.0  # in 2D 1/5 of n V 2 R_M = 150
    times = (0.0, 1.0, 2.0, 3.0)
    ghosts = 2

    def __init__(self, directory, parameters, shock_distance, compress_field=True):
        self.directory, self.parameters = Path(directory), parameters
        self.shock_distance, self.compress_field = shock_distance, compress_field
        mercury_deck.save_parameters(parameters, self.directory)
        directions = range(parameters.ndim)
        on_faces = [tuple(direction == component for direction in directions) for component in range(3)]
        on_nodes = [(True,) * parameters.ndim]
        self._write("EM_B1", "EM_B1", self._magnetic_field(total=False), on_faces)
        if "B" in parameters.DUMPED_FIELDS:
            self._write("EM_B", "EM_B", self._magnetic_field(total=True), on_faces)
        Vx = lambda x, *yz: parameters.start.velocity_functions()[0](x, *yz) / self.shock_density(x)
        nothing = lambda x, *_: 0.0 * x
        self._write("ions_bulkVelocity", "bulkVelocity", [Vx, nothing, nothing], on_nodes * 3)
        self._write("ions_charge_density", "charge_density", [self._density], on_nodes)
        self._write_absorbed_ions()

    def shock_density(self, x):
        ramp = np.tanh((x - self.parameters.centre[0] + self.shock_distance) / 2.0)
        return 1.0 + 0.5 * (self.compression - 1.0) * (1.0 + ramp)

    def _density(self, x, *yz):
        return self.parameters.start.density_function()(x, *yz) * self.shock_density(x)

    def _magnetic_field(self, total):
        def component(i):
            def value(x, *yz):
                B = self.parameters.start.magnetic_functions()[i](x, *yz)
                if i == 2 and self.compress_field:
                    B = B * self.shock_density(x)
                return B + (self._dipole_on_level_0(x, *yz)[i] if total else 0.0)

            return value

        return [component(i) for i in range(3)]

    def _dipole_on_level_0(self, *coordinates):
        """The discrete curl PHARE makes there."""
        mesh = (self.parameters.mesh_size,) * self.parameters.ndim
        return centred_curl(self.parameters.dipole.potential, coordinates, mesh)

    def _patches(self):
        yield 0, np.zeros_like(self.parameters.cells), np.array(self.parameters.cells) - 1
        for lower, upper in np.array(self.parameters.refinement_boxes(1)):
            yield 1, 2 * lower, 2 * upper + 1

    def _write(self, stem, dataset, components, centerings):
        ndim, cells = self.parameters.ndim, np.array(self.parameters.cells, dtype=np.int32)
        with h5py.File(self.directory / f"{stem}.h5", "w") as file:
            file.attrs.update(
                cell_width=[self.parameters.mesh_size] * ndim,
                domain_box=cells - 1,
                dimension=np.uint64(ndim),
                interpOrder=np.uint64(1),
                layoutType="yee",
                origin=[0.0] * ndim,
                periodicities=np.zeros(ndim, dtype=np.int32),
            )
            if stem == "EM_B":
                file.attrs["external_field_in_B"] = np.uint64(1)
            first_dump = f"t/{self.times[0]:.10f}"
            for number, (level, lower, upper) in enumerate(self._patches()):
                patch = file.create_group(f"{first_dump}/pl{level}/p0#{number}")
                self._fill(patch, dataset, components, centerings, level, lower, upper)
            for time in self.times[1:]:
                file.copy(first_dump, f"t/{time:.10f}")

    def _fill(self, patch, dataset, components, centerings, level, lower, upper):
        dx = self.parameters.mesh_size_of(level)
        patch.attrs.update(
            lower=np.array(lower, dtype=np.int32),
            upper=np.array(upper, dtype=np.int32),
            nbrCells=np.array(upper - lower + 1, dtype=np.uint32),
            origin=np.array(lower) * dx,
            mpi_rank=np.uint64(0),
        )
        names = [dataset] if len(components) == 1 else [f"{dataset}_{c}" for c in "xyz"]
        for name, component, centering in zip(names, components, centerings, strict=True):
            points = np.meshgrid(
                *(
                    (np.arange(lo - self.ghosts, hi + 1 + self.ghosts + is_primal)
                     + (0.0 if is_primal else 0.5)) * dx
                    for lo, hi, is_primal in zip(lower, upper, centering)
                ),
                indexing="ij",
            )  # fmt: skip
            values = patch.create_dataset(name, data=component(*points).astype(np.float32))
            values.attrs["ghosts"] = np.uint64(self.ghosts)

    def _write_absorbed_ions(self):
        with h5py.File(self.directory / "absorbed_ions.h5", "w") as file:
            for time in self.times:
                mass = self.absorbed_per_time * time
                file.create_group(f"t/{time:.10f}/protons").attrs.update(
                    particles=int(mass), mass=mass, momentum=[mass, 0.0, 0.0], kinetic_energy=mass
                )


class Restarted(MadeUpRun):
    times = (2.0, 3.0, 4.0, 5.0)


def made_up_run_in_parts(directory, parameters, shock_distances):
    """Dumps at 0, 1, 2, 3, killed; restarted from 2, dumps at 2, 3, 4, 5 with the shock elsewhere; a last part without
    any dump yet."""
    before, after = shock_distances
    MadeUpRun(directory, parameters, before)
    Restarted(Path(directory) / "from_2", parameters, after)
    (Path(directory) / "from_5").mkdir()
