# Can the redraw (`PHARE_ION_SYNC=draw`, band of 4 cells) be the default? Five checks

Scripts are run from the folder that holds `runs/` and `logs/`, like the rest of the study.

1. **3D** `shock3d.py` (planar shock, periodic in y and z) and `recon3d.py` (PHARE's 3D Harris sheet with a second level placed by tagging),
   runs of `long.txt`. `ana3.py t0 t1 runs`: behind the level, t = 10 to 15: n 2.32, T 3.30 with the redraw, 3.11 and 2.03 without. Same box in 1D
   (`shock_1d_references.txt`): fine cells everywhere 2.14 and 3.57, redraw 2.17 and 3.53, no redraw 3.12 and 1.84. `rec3.py`: hidden and fine ions
   of the Harris sheet on small cubes, same difference with and without the redraw.
2. **Fine level moved by PHARE's tagging** VT runs of `long.txt`, `mvt.py`: plasma left behind the 2D shock at t = 25: T 3.06 to 3.10, 1.72 to 1.83
   without the redraw, 3.03 to 3.05 with fine cells everywhere.
3. **Ranks** `ranks.sh`, `same_ions.py`: 1, 8 and 16 ranks (2D), 1 and 8 (3D) give the same ions, within 4e-15, for 20 steps. `mpi_late.py`: 1 to 16 ranks
   still agree to the third decimal after 800 steps and their regrids. All on 4 cores.
4. **Restarts** `restart.sh`, `samebits.py`: a moving 2D shock restarted halfway is the same bit for bit for 300 steps on one rank with `regrid="always"`.
   With `regrid="auto"` a level is also rebuilt for its cost in measured time: two runs then part, with or without the redraw. On 4 ranks the ions are the
   same to rounding, with or without the redraw, and the patches are not always cut at the same places.
5. **PHARE's tests** `suite.sh` and `par.sh`. Two fail because of the redraw, both ask for a constant number of ions on level 0:
   `test_regrids_with_tagging` of `test_patch_layout_independence.py`, and `check_invariants` of `tdtagged/td1dtagged.py`. The rest of both passes.
   Not run: five tests of error messages, that need a build where errors are thrown. `conserv.py` was stopped after 30 minutes, with and without the redraw.

**Mass** (`massc.py`): the mass of level 0 is no longer constant, up to 0.8% in 50 time units, because hidden ions below the redrawn band differ from the
fine ones. The mass that counts, level 0 outside and level 1 inside, is kept as well as before or better: it changed by up to 2.3% in the 3D shock without
the redraw, 0.13% with it.
