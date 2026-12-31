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

from pathlib import Path

import mercury_deck
from mercury_budget import Budget
from mercury_parameters import CASES, Mercury2D

DECK = mercury_deck.Deck(
    cases=CASES,
    run_class=Mercury2D,
    budget_class=Budget,
    outputs=Path("phare_outputs/mercury_2d"),
    description=__doc__,
    field_options={
        "southward_IMF": {"type": float},
        "IMF_along_wind": {"type": float},
        "dipole_strength_factor": {"type": float},
        "nbr_band_levels": {"type": int},
    },
    switches={
        "no_steady_shock": (
            "measures_bow_shock",
            False,
            "accept a run too short, too small or too coarse to measure the bow shock",
        )
    },
)
load_parameters = DECK.load_parameters

if __name__ == "__main__":
    mercury_deck.main(DECK)
