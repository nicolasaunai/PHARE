#!/usr/bin/env python3
"""
3D Mercury in a hybrid PIC + AMR run: a southward dipole, an absorbing planet with a resistive mantle over a
conducting core, a super-fast wind. Aizawa et al. 2021 case (a), with a planet
of 8 d_i.

                     prescribed wind            
            +--------------------------------------+
     wind   |     +-- . -------+                   |
     n = 1  | --> |  . shock   | L1            :   |
     V = 5  | --> | .   ( )    |               :   | outflow, behind
     |B| = 1| --> |  .         |               :   | a damping layer
            |     +-- . -------+                   |        z, north
            +--------------------------------------+        |
                     prescribed wind                        +-- x, along the wind; y likewise

    python3 mercury_3d.py --case small3d --budget                 the numbers, no run
    mpirun -n 8 python3 -u mercury_3d.py --case smoke3d           the first run
    mpirun -n 192 python3 -u mercury_3d.py --case small3d         northward field
    mpirun -n 192 python3 -u mercury_3d.py --case small3d_south   southward field
    mpirun -n 192 python3 -u mercury_3d.py --case small3d_spiral  field along the Parker spiral

Every number comes from mercury_parameters_3d.py, which says where it comes from. The run refuses to start if a budget
of mercury_budget_3d.py is broken. The modules for 3D, order 1, 6 refined particles are needed.

* The model's bx, by, bz are B1 = B - B0, B0 being the dipole. So is the B of a prescribed face.
* Side faces: the wind, tangent to them. A field normal to them has to be uniform along them (README.md, "The side
  faces"): the total field on the four of them is that of the wind.
"""

from pathlib import Path

import mercury_deck
from mercury_budget_3d import Budget3D
from mercury_parameters_3d import CASES, Mercury3D

DECK = mercury_deck.Deck(
    cases=CASES,
    run_class=Mercury3D,
    budget_class=Budget3D,
    outputs=Path("phare_outputs/mercury_3d"),
    description=__doc__,
)

if __name__ == "__main__":
    mercury_deck.main(DECK)
