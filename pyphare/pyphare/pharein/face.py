"""
A face of the domain, known by its location: 'xlower', 'zupper'...
"""

from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class Face:
    location: str

    @property
    def axis(self):
        return self.location[0]

    @property
    def normal(self):
        """The index of its axis."""
        return "xyz".index(self.axis)

    @property
    def is_lower(self):
        return self.location.endswith("lower")

    @property
    def inward_sign(self):
        """Of the normal component of a vector that points into the domain."""
        return 1.0 if self.is_lower else -1.0

    def position(self, cells, dl):
        """Along its axis, from the lower corner of the domain."""
        return 0.0 if self.is_lower else cells[self.normal] * dl[self.normal]

    def cell_centres(self, cells, dl):
        """The coordinates of the centres of its cells, one flat array per direction (the normal one
        holds the position of the face)."""
        axes = [(np.arange(nbr_cells) + 0.5) * size for nbr_cells, size in zip(cells, dl)]
        axes[self.normal] = np.array([self.position(cells, dl)])
        return [c.ravel() for c in np.meshgrid(*axes, indexing="ij")]
