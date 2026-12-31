"""
A run that '--restart' went on with, read as one: mercury_deck.py writes each continuation in <run>/from_<time>.
"""

from pathlib import Path

import numpy as np

from pyphare.pharesee.run import Run
from pyphare.pharesee.run.run import IonTally


def from_the_part_with_the_time(getter):
    def read(self, time, **options):
        return getattr(self._part_with[time], getter)(time, **options)

    return read


class RunInParts:
    """A run and its restarts. Each time is read in the last part that has it."""

    def __init__(self, directory):
        restarts = sorted(Path(directory).glob("from_*"), key=lambda part: float(part.name.removeprefix("from_")))
        with_dumps = [part for part in (directory, *restarts) if (Path(part) / "ions_charge_density.h5").exists()]
        self._part_with = {}
        for part in map(Run, map(str, with_dumps)):
            self._part_with.update(dict.fromkeys(part.times("Ni"), part))

    @property
    def times(self):
        return np.array(sorted(self._part_with))

    GetNi = from_the_part_with_the_time("GetNi")
    GetVi = from_the_part_with_the_time("GetVi")
    GetE = from_the_part_with_the_time("GetE")
    GetB = from_the_part_with_the_time("GetB")
    GetB1 = from_the_part_with_the_time("GetB1")
    GetJ = from_the_part_with_the_time("GetJ")

    def GetAbsorbedIons(self, pop_name):
        """The checkpoints hold the totals: those of a restart count from the start of the run too."""
        tallies = {part: part.GetAbsorbedIons(pop_name) for part in set(self._part_with.values())}
        rows = []
        for time in self.times:
            tally = tallies[self._part_with[time]]
            rows.append([values[tally.times == time] for values in tally])
        return IonTally(*map(np.concatenate, zip(*rows, strict=True)))
