# Ion synchronization study (1D, two levels)

Do the coarse ions under a fine level stay in step with the fine ones, and how can they be redrawn?
Study code for the prototype in `src/amr/messengers/ion_synchronizer.hpp`, not a test suite.

- `shock.py name key=value ...`: shock at rest on the mesh. `smooth.py`: problems without a shock.
  Parameters are the dictionary `P` at the top of each file, `mode` is the redraw method.
- `run_list.sh runs_lists/A.txt`: runs a list, 4 at a time, skipping finished runs. It sources an
  `env.sh` (to be written) that sets PYTHONPATH to PHARE's python and build directories. Set
  `SCRIPT=smooth.py` for the lists S, SR and SE.
- `digest.py` summarizes the shock runs, `tabB.py`, `tabS.py`, `rest.py`, `friction.py` print the
  tables, `data.py` writes the data of the parameter map in `page/data.json`.
- `page_data.py`, `page_data_charts.py`, `page_data_maps.py`, then `page_data_maps2d.py` write `page/data2.json` for the web page, from two runs with
  `parts=1.0` (ion dumps, read by `particles.py`) named `PH_none` and `PH_pair`. These feed the older versions of the page (see git history).
- The present page: `page/head.html`, `style.css`, `body.html`, `text.js`, `tail.js`, assembled by `page/build.py data.json`.
  Its data come from `page_final.py`, after `page_quantities.py A` and `digest.py`, with the runs of `runs_lists/final_1d.txt` (`shock.py`)
  and `runs_lists/final_2d.txt` (`shock2d.py`), all made with the final redraw. The 2D errors in the text come from
  `moving_2d_today_and_fix.py` and `moving_2d_border_distance.py`, the three-level ones from `three_levels_final.py`, the 1D waves from `waves_past_border.py`.
  The comparison with coarse cells everywhere (`A_coarse`, `level=none`) is added to the data by `coarse_only.py data.json`, after `page_final.py`.
  Mach 5, past the border: T = 3.09 with fine cells everywhere, 2.93 with coarse cells everywhere, 1.96 with a fine patch and no redraw.
  `fine_ions_same_run.py data.json` then adds the fine ions of the run with the fix (the animation compares ions of one run), and the run where all the hidden ions are redrawn (`PH_drawall`).
- `coupling_fields_only.py`: could a better coupling of the PPC steps replace the redraw? Coarse ions, never replaced, moved in the fields of a run
  with fine cells everywhere (`shock.py CPL_u level=uniform every_out=0.01`, then `coupling_fields_only_data.py`), with the final push as today, with the
  first prediction only, or with both ends of the step from the fine run. Mach 5: the last two stay steady but come out about 30% too cold.
- `border_in_foreshock.py FG FH FD FE` and `border_in_foreshock_velocities.py` (same arguments, uses `phc.py`), with the runs of `runs_lists/foreshock.txt`
  (`shock.py`): is a band of 4 cells enough when the border cuts through the reflected ions? 4 cells and everything redrawn agree within the
  spread of the seeds; their fine levels first differ by rounding.
- `reconnection.py`: double Harris sheet, runs of `runs_lists/reconnection.txt`. `ran.py` reads them; `rdes.py t1,t2 runs` compares hidden and fine ions
  on small squares, `rvdf.py` their velocity distributions near the border, `rout.py` the outflow and `rflux.py` the reconnected flux against the
  references. No mismatch beyond noise, with or without the redraw. The runs with nb=0.1 (RF) stop between t = 26 and 30, with both codes.
- `held_density_reach.py`: idea, not built: without ions deep under the fine level, the density and flux of t^n would be kept there. How many cells
  does that spread in one PPC step (1D)? 1 cell for the E of the push, 1.5 for the last B, 3 for the last E.
- `checks/`: can the redraw be the default? 3D, tagging, ranks, restarts, PHARE's tests, mass. See its README.
- `redraw_noise.py`: how much one redraw of a real cell misses, random against pair.
- `position_noise.py`: density and flux on the coarse nodes after a redraw, for several choices of position,
  orders 1 to 3. `repeated_pairing.py`: keeping one ion in 2, 4, 8.
- `shape_exact_reduction.py`: generalization of `pair` that makes the density, flux and energy on the coarse
  nodes exact by changing weights only (test on real cells, not in the prototype).
- `shock2d.py`, `ana2.py`: the shock in 2D and its measures. `unit_dim.cpp`: redraw of one cell in 1D, 2D, 3D.
- 2D shock followed by the fine level: apply `tag_window.patch`, set `PHARE_TAG_WINDOW="50 66 2"`, run `runs_lists/moving_2d.txt`. `level_position.py` prints where the fine level is, `mv2.py` and `local2.py` measure the plasma it leaves behind, `page_data_moving_2d.py` makes the maps.
- Distance from the shock to the border: `runs_lists/border_1d.txt` (1D, `shock.py`) and `runs_lists/border_2d.txt` (2D, `win=` needs `tag_window.patch`). `waves_past_border.py LO HI group ...` (`TMIN=` to set the first time), `shock_position.py` and `balance_across_border.py` read the 1D runs, `border_2d.py` the 2D ones, `page_data_border.py` makes the maps.
- Slices under the 2D maps: `page_data_slices.py` (run after the map scripts). `slice_error.py` compares them region by region. `runs_lists/ion_count_2d.txt`: same shock with 4 times fewer or more ions.
- `allq.py` (A or T), `vdf.py`: all moments and the velocity distribution past the border. `page_data_quantities.py`
  puts them in the page data.
- `three_levels.py`: errors past each border of the three level runs (`runs_lists/L3.txt`).
- `run_ranks.sh`, `compare_ranks.py`, `compare_ranks_nearest.py`: the same case on 1, 2 and 4 ranks, ions compared one by
  one. Patches must be the same on all ranks (`pmax=20 pmin=20`), `parts0=n` writes the ions of the first n steps.
- `identities.py`: sympy proofs of what the methods conserve. `unit.cpp`: the same, on particles.
- `unit_redraw.cpp`: `draw` and `shape` on one coarse cell: time per ion, noise, bias, hard cases.
- `moving_1d.py`, `runs_lists/moving_1d.txt`: a fine level that follows the shock, only the edge being redrawn or all
  the covered cells: errors in the plasma left behind.
- `edge_only_2d.py`, `runs_lists/moving_2d_border_only.txt`: the same in 2D. `ion_count_2d.py group ...`: height of the
  temperature bumps behind the shock against the number of ions (`TS=` sets the times).

Environment variables of the prototype:

- `PHARE_ION_SYNC`: `none` (default, nothing changes), `draw` or `shape`. To compare only, on a slow path: random, pair,
  merge2, merge4, cell, node, exact, maxwell, copy.
- `PHARE_ION_SYNC_BAND`: depth in coarse cells, from the border of the fine level, of what is redrawn at each step
  (default 4, 0 for all the covered cells). The others are redrawn when a regrid uncovers them.
- `PHARE_ION_SYNC_ROUNDS` (one ion kept in 2^n), `PHARE_ION_SYNC_EVERY` (coarse steps), `PHARE_ION_SYNC_SEED`,
  `PHARE_IONS_FEEL_RESISTIVE_E=1` (former ion push).

`draw` orders the fine ions of a coarse cell along a Hilbert curve in velocity, then keeps those under the teeth of a
regular comb set at random on their cumulated weights. `shape` (interpolation order 1) also keeps the density and flux
on the coarse nodes, and the energy. Time added to a run, one core: `draw` 0.8% in 2D, 1.1% in 1D; `shape` 2.4% and 2.0%
(5 to 7% and 17 to 22% with band 0). Runs made before this version used `pair`, on all the covered cells.
