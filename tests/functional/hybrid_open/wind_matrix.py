#!/usr/bin/env python3
"""
Open boundary, the uniform-wind matrix: runs wind.py case after case (one run at a time) and writes one
summary table.

    fields   Bz, By (along the face), Bx (normal), oblique (Bx = By = 1/sqrt 2), lobe (Bx with u_y 0.2)
    winds    sub-fast V 0.5, super-fast V 2.5, rest V 0
    faces    open (its reference read inside the box), and the two settings of before: open_r0 (the plain
             copy), open_r0.5 (stiffness 0.5, total_pressure = the wind's, remembered reference)
The reference of the noise, per case (reference_kind):
    B along the face (bz, by)        s1: the same box whose x-upper face draws the KNOWN wind (prescribed-hybrid-
                                     face, fixed_B = fixed_E = False), node by node (wind.py --ref-mode direct),
                                     same seed: the difference is what the open face does, and the box's own
                                     slowing (grid instability of the drifting plasma) cancels
    B with a normal part, at rest    the periodic box: same seed, same particles, and at rest it does not drift;
                                     node by node as above (s1 with floating fields is unstable by construction when
                                     B_n != 0: MIRROR review)
    B with a normal part, moving     none: the gates compare with the wind itself, with the noise of the run alone
                                     (wind.py without --ref)
The table says which one each row used. A periodic run per case is optional (--with-periodic): it only tells how
far the box itself drifts.
Seeds: --seed for every case, --sub-seeds more seeds for the sub-fast cases (each with its own reference).
--with-memory0 FIELD:WIND adds the open face at wave_memory 0 (the stiffness alone) to that case.
Two more checks, on the open face (stiffness 0, B_z, V 0.5):
    layout   --cells-y 20 against --cells-y 20 --patch-y 10 (the face cut in two patches)
    ranks    1 rank against 2 ranks
Both must agree to round-off at first (same particles: the draws are keyed by cell), then only
statistically (sums in another order: round-off grows through the particle orbits). The table gives the
last dump where they still agree to 1e-9 and the late difference in sigma.

Plasma: the warm one (vth 0.3, T_e 0.1) unless --vth / --te say otherwise. A periodic reference that
already has a gates.json is reused (--force runs it again).

Output: build/runs/wind/SUMMARY_<tag>.md, and the usual run directories (names end with _<tag>).

Usage (from the worktree, PYTHONPATH set as for wind.py):
    python3 tests/functional/hybrid_open/wind_matrix.py --tag m1 --ranks 2 --dry-run      # list the commands
    python3 tests/functional/hybrid_open/wind_matrix.py --tag m1 --ranks 2 --fields bz by --winds sub
    python3 tests/functional/hybrid_open/wind_matrix.py --tag m1 --summary-only            # table from what exists
    python3 tests/functional/hybrid_open/wind_matrix.py --tag m2 --fields oblique --winds rest --cells-y 20 40
    final pass: see FINAL_PASS below (--faces open_r0.5 --sub-seeds 2 --with-memory0 bz:sub)
    Alfven pass, the B_n != 0 rows only (ALFVEN_PASS):
    python3 tests/functional/hybrid_open/wind_matrix.py --tag a1 --ranks 2 --fields bx oblique lobe --winds sub rest \
        --faces open_r0.5 --sub-seeds 2
"""

import argparse
import json
import math
import shlex
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import wind as wind_script  # noqa: E402

WORKTREE = HERE.parents[2]
RUNS = WORKTREE / "build" / "runs" / "wind"

FIELDS = {
    "bz": ["--bz", "1"],
    "by": ["--by", "1"],
    "bx": ["--bx", "1"],
    "oblique": ["--bx", f"{1 / math.sqrt(2):.6f}", "--by", f"{1 / math.sqrt(2):.6f}"],
    "lobe": ["--bx", "1", "--uy", "0.2"],
}
WINDS = {"sub": "0.5", "super": "2.5", "rest": "0"}
# open: the reference read inside the box (wind.py's default); the two others: the settings of before
FACES = {"open": ["--upper", "open"],
         "open_r0": ["--upper", "open", "--reference-inside", "0", "--stiffness", "0", "--wave-memory", "0"],
         "open_r0.5": ["--upper", "open", "--reference-inside", "0", "--stiffness", "0.5"]}
AGREE = 1e-9  # relative difference still called round-off
FINAL_PASS = ["--faces", "open_r0.5", "--sub-seeds", "2", "--with-memory0", "bz:sub"]
# the rows where B crosses the face (the Alfven closure): sub and rest, two seeds for sub
ALFVEN_PASS = ["--fields", "bx", "oblique", "lobe", "--winds", "sub", "rest", "--faces", "open_r0.5", "--sub-seeds", "2"]
REFERENCE_TEXT = {"s1": "s1 run (known wind at the face)", "periodic": "periodic box at rest",
                  "wind": "the wind itself (run's own noise)"}


def has_normal_field(field):
    return "--bx" in FIELDS[field]


def reference_kind(field, wind):
    """s1 when B lies along the face; with a normal part the periodic box at rest, nothing when moving."""
    if not has_normal_field(field):
        return "s1"
    return "periodic" if wind == "rest" else "wind"


def parse():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--tag", required=True, help="names the summary and ends every run name")
    parser.add_argument("--ranks", type=int, default=2)
    parser.add_argument("--fields", nargs="+", default=list(FIELDS), choices=list(FIELDS))
    parser.add_argument("--winds", nargs="+", default=list(WINDS), choices=list(WINDS))
    parser.add_argument("--faces", nargs="+", default=list(FACES), choices=list(FACES))
    parser.add_argument("--checks", nargs="*", default=[], choices=["layout", "ranks"],
                        help="layout / rank independence runs (give them to ONE instance only)")
    parser.add_argument("--cells-y", nargs="+", type=int, default=[wind_script.CELLS_Y],
                        help="cells along the face, one case per value (reference and faces alike): a pattern "
                             "along the face picks its wavelength from it")
    parser.add_argument("--wave-memory", default=None,
                        help="open face key wave_memory for every open face (default: wind.py's, 4 L / c_f of each "
                             "case; 0: the faces of before, whose run directories have no _wm in their names)")
    parser.add_argument("--seed", default="12334")
    parser.add_argument("--sub-seeds", nargs="*", default=[], help="more seeds for the sub-fast cases")
    parser.add_argument("--with-memory0", nargs="*", default=[], metavar="FIELD:WIND",
                        help="cases that also get the open face r 0.5 at wave_memory 0")
    parser.add_argument("--vth", default="0.3")
    parser.add_argument("--te", default="0.1")
    parser.add_argument("--ppc", default="100")
    parser.add_argument("--final-time", default="160")
    parser.add_argument("--extra", default="", help="more wind.py arguments for every run, one string")
    parser.add_argument("--nice", type=int, default=10)
    parser.add_argument("--force", action="store_true", help="run the references again")
    parser.add_argument("--with-periodic", action="store_true", help="also one periodic run per case (information)")
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--summary-only", action="store_true",
                        help="table from the runs that exist; with all fields/winds/faces it merges what parallel "
                             "instances (same --tag, disjoint --fields) produced")
    parser.add_argument("--movies-only", action="store_true",
                        help="rebuild the reports and movies of the runs that exist (wind.py --analyse-only)")
    return parser.parse_args()


class Run:
    """One wind.py run: its arguments, its directory, how it ended."""

    def __init__(self, label, wind_args, ranks, reference="-"):
        self.label = label
        self.reference = reference  # what the gates of this run compare with (REFERENCE_TEXT)
        self.wind_args = wind_args
        self.ranks = ranks
        self.directory = wind_script.out_dir(wind_script.parse(wind_args))
        self.exit_code = None
        self.minutes = None

    def command(self, nice):
        # --bind-to none: Open MPI binds each job's ranks to cores 0, 1, ... from scratch, so parallel
        # jobs pile onto the same cores (8 ranks at 25 % CPU on this workstation)
        return (["nice", "-n", str(nice), "mpirun", "--bind-to", "none", "-n", str(self.ranks), sys.executable, "-u",
                 str(HERE / "wind.py")] + self.wind_args)

    def gates(self):
        path = self.directory / "gates.json"
        return json.loads(path.read_text()) if path.exists() else None

    def profiles(self):
        path = self.directory / "profiles.npz"
        return dict(np.load(path)) if path.exists() else None


def common_args(args, field, wind, cells_y=wind_script.CELLS_Y, seed=None):
    return (["--velocity", WINDS[wind]] + FIELDS[field] + ["--seed", seed or args.seed]
            + ["--vth", args.vth, "--te", args.te, "--ppc", args.ppc, "--final-time", args.final_time]
            + (["--cells-y", str(cells_y)] if cells_y != wind_script.CELLS_Y else [])
            + (["--wave-memory", args.wave_memory] if args.wave_memory is not None else [])
            + shlex.split(args.extra))


def case_name(field, wind, cells_y, seed, args):
    return (f"{field} {wind}" + (f" ny{cells_y}" if cells_y != wind_script.CELLS_Y else "")
            + (f" seed{seed}" if seed != args.seed else ""))


def seeds_of(wind, args):
    return [args.seed] + (list(args.sub_seeds) if wind == "sub" else [])


def plan(args):
    """The runs in the order they are made: each periodic reference before the faces that use it."""
    runs = []
    tag = ["--tag", f"_{args.tag}"]
    cases = [(field, wind, cells_y, seed) for field in args.fields for wind in args.winds
             for cells_y in args.cells_y for seed in seeds_of(wind, args)]
    for field, wind, cells_y, seed in cases:
        base = common_args(args, field, wind, cells_y, seed)
        name = case_name(field, wind, cells_y, seed, args)
        kind = reference_kind(field, wind)
        if args.with_periodic and kind != "periodic":
            runs.append(Run(f"{name} periodic", base + ["--upper", "periodic"] + tag, args.ranks))
        compare = []
        if kind != "wind":
            reference = Run(f"{name} {kind} (reference)", base + ["--upper", kind] + tag, args.ranks)
            runs.append(reference)
            compare = ["--ref", str(reference.directory / "profiles.npz"), "--ref-mode", "direct"]
        faces = [(face, FACES[face]) for face in args.faces]
        if f"{field}:{wind}" in args.with_memory0:
            faces.append(("open_r0.5 wm0", FACES["open_r0.5"] + ["--wave-memory", "0"]))
        for label, face_args in faces:
            runs.append(Run(f"{name} {label}", base + face_args + compare + tag, args.ranks, REFERENCE_TEXT[kind]))
    checks = {}
    base = common_args(args, "bz", "sub") + FACES["open_r0"]
    if "layout" in args.checks:
        checks["layout"] = (Run("layout: one patch along the face", base + ["--cells-y", "20", "--tag", f"_{args.tag}"],
                                args.ranks),
                            Run("layout: two patches along the face",
                                base + ["--cells-y", "20", "--patch-y", "10", "--tag", f"_{args.tag}"], args.ranks))
    if "ranks" in args.checks:
        checks["ranks"] = (Run("ranks: 1", base + ["--tag", f"_{args.tag}_1rank"], 1),
                           Run("ranks: 2", base + ["--tag", f"_{args.tag}_2ranks"], 2))
    return runs, checks


def is_reference(run):
    return "periodic" in run.label or "reference" in run.label


def is_reusable_reference(run, args):
    return is_reference(run) and not args.force and run.gates() is not None


def execute(run, args):
    if is_reusable_reference(run, args):
        print(f"[matrix] reuse {run.directory.name}", flush=True)
        run.exit_code = 0
        return
    print(f"[matrix] {run.label}: {shlex.join(run.command(args.nice))}", flush=True)
    if args.dry_run:
        return
    start = time.time()
    run.exit_code = subprocess.run(run.command(args.nice), cwd=WORKTREE).returncode
    run.minutes = (time.time() - start) / 60
    print(f"[matrix] {run.label}: exit {run.exit_code} after {run.minutes:.1f} min", flush=True)


# --------------------------------------------------------------------------------------------
# summary
# --------------------------------------------------------------------------------------------

GATE_COLUMNS = (  # (column, gate names starting with)
    ("profiles", ("n  profile", "Vx profile", "Vy profile", "By profile", "Bz profile", "Ey profile", "Ez profile")),
    ("flux", ("flux out",)),  # "flux out - in, minus the reference's" (before: "flux out = in")
    ("trends", ("box mass", "box flux")),
    ("E_t face", ("Ey x-upper", "Ez x-upper")),
    ("B_t/n", ("By / n", "Bz / n")),
    ("2dx", ("n  2dx", "Vx 2dx", "By 2dx", "Bz 2dx", "Ex 2dx")),
    ("along face", ("Bz along face", "Bx along face", "n  along face")),
    ("face Ohm", ("face Ohm",)),
    ("drift", ("transverse drift",)),
)


def gate_column(gates, prefixes):
    chosen = [gate for gate in gates if gate["name"].startswith(prefixes)]
    if not chosen:
        return "-"
    failed = [gate["name"] for gate in chosen if not gate["ok"]]
    return "ok" if not failed else "FAIL " + ", ".join(name.split()[0] for name in failed)


def case_row(run):
    result = run.gates()
    if result is None:
        status = "not run" if run.exit_code is None else f"CRASH (exit {run.exit_code})"
        return f"| {run.label} | {run.reference} | {status} |" + " |" * (len(GATE_COLUMNS) + 6)
    numbers = result["numbers"]
    cells = [gate_column(result["gates"], prefixes) for _, prefixes in GATE_COLUMNS]
    keys = [f"{numbers['face_n']:+.2f}", f"{numbers['face_Vx']:+.2f}", f"{numbers['face_Et_bias']:+.2f}",
            f"{numbers['flux_out_minus_in']:+.2f}", f"{numbers['mass_trend_per_period']:+.3f}",
            f"{numbers['face_structure']:.1f}" if "face_structure" in numbers else "-"]
    verdict = "PASS" if result["passed"] else "FAIL"
    memory = float(result["args"].get("wave_memory") or 0.0)
    keys.append(f"{memory:.0f}")
    return f"| {run.label} | {run.reference} | {verdict} | " + " | ".join(cells + keys) + " |"


def compare_profiles(first, second, names=("n", "Vx", "Bz", "Ey", "Ex")):
    """(last dump index where every profile agrees to AGREE, late difference of the means in sigma)."""
    a, b = first.profiles(), second.profiles()
    if a is None or b is None:
        return None
    nbr = min(a["t"].size, b["t"].size)
    last_agreeing = -1
    for k in range(nbr):
        worst = max(np.max(np.abs(a[n][k] - b[n][k])) / max(np.max(np.abs(a[n][k])), 1e-30) for n in names)
        if worst > AGREE:
            break
        last_agreeing = k
    late = a["t"][:nbr] >= a["t"][nbr - 1] - 20.0 - 1e-9
    worst_z = 0.0
    for n in names:
        difference = (a[n][:nbr][late] - b[n][:nbr][late]).mean(axis=1)
        spread = np.sqrt(a[n][:nbr][late].std(axis=1).mean() ** 2 + b[n][:nbr][late].std(axis=1).mean() ** 2)
        sigma = spread / np.sqrt(a[n].shape[1] * late.sum())
        if sigma > 0:
            worst_z = max(worst_z, abs(difference.mean()) / sigma)
    return float(a["t"][last_agreeing]) if last_agreeing >= 0 else None, worst_z, float(a["t"][nbr - 1])


def write_summary(args, runs, checks):
    header_gates = " | ".join(column for column, _ in GATE_COLUMNS)
    lines = [
        f"# Uniform-wind matrix `{args.tag}`",
        "",
        f"Plasma vth {args.vth}, T_e {args.te}, ppc {args.ppc}, T {args.final_time}, {args.ranks} ranks"
        + (f", extra `{args.extra}`" if args.extra else "")
        + ", wave_memory " + (args.wave_memory if args.wave_memory is not None else "4 L / c_f of each case (column)")
        + ". Gates of PLAN_v4 section 4, against the reference of each row (column 'reference'). Numbers in % (face = x-upper face node; V_x absolute at rest).",
        "",
        f"| case | reference | verdict | {header_gates} | face n | face V_x | E_t bias | flux out-in "
        "| mass trend / period | structure (x inside) | wave_memory |",
        "|" + "---|" * (len(GATE_COLUMNS) + 10),
    ]
    lines += [case_row(run) for run in runs if not is_reference(run)]
    lines += ["", "## References (s1: the known wind drawn at the face; periodic: the box alone, at rest), their own numbers in %", "",
              "| reference | face n | V_x | mass trend / period | structure (x inside) |", "|---|---|---|---|---|"]
    for run in runs:
        if is_reference(run):
            result = run.gates()
            if result is None:
                lines.append(f"| {run.label} | not run | | | |")
            else:
                numbers = result["numbers"]
                structure = f"{numbers['face_structure']:.1f}" if "face_structure" in numbers else "-"
                lines.append(f"| {run.label} | {numbers['face_n']:+.2f} | {numbers['face_Vx']:+.2f} | "
                             f"{numbers['mass_trend_per_period']:+.3f} | {structure} |")
    if checks:
        lines += ["", "## Layout and rank independence (open, stiffness 0, B_z, V 0.5)", "",
                  f"| check | agree to {AGREE:g} until t = | late difference (sigma) | verdict |", "|---|---|---|---|"]
        for name, (first, second) in checks.items():
            compared = compare_profiles(first, second)
            if compared is None:
                lines.append(f"| {name} | not run | | |")
                continue
            last_t, z, end = compared
            verdict = "PASS" if z <= 3.0 and last_t is not None else "FAIL"
            lines.append(f"| {name} | {last_t if last_t is not None else 'never'} (of {end:g}) | {z:.1f} | {verdict} |")
    path = RUNS / f"SUMMARY_{args.tag}{subset_suffix(args)}.md"
    path.write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    print(f"\n[matrix] summary written to {path}")


def subset_suffix(args):
    """Instances run in parallel with disjoint --fields (or winds, faces) each write their own summary;
    --summary-only with everything writes the merged SUMMARY_<tag>.md."""
    parts = []
    for chosen, every in ((args.fields, FIELDS), (args.winds, WINDS), (args.faces, FACES)):
        if set(chosen) != set(every):
            parts.append("-".join(chosen))
    if args.cells_y != [wind_script.CELLS_Y]:
        parts.append("ny" + "-".join(str(n) for n in args.cells_y))
    return ("_" + "_".join(parts)) if parts else ""


def rebuild_movie(run, args):
    """Report and movie again from profiles.npz, without mpirun (rank 0 work only)."""
    if run.profiles() is None:
        return
    command = [sys.executable, "-u", str(HERE / "wind.py")] + run.wind_args + ["--analyse-only"]
    print(f"[matrix] movie {run.label}", flush=True)
    subprocess.run(command, cwd=WORKTREE, stdout=subprocess.DEVNULL)


def main():
    args = parse()
    runs, checks = plan(args)
    every_run = runs + [run for pair in checks.values() for run in pair]
    if args.movies_only:
        for run in every_run:
            rebuild_movie(run, args)
    elif not args.summary_only:
        for run in every_run:
            execute(run, args)
    if not args.dry_run:
        write_summary(args, runs, checks)


if __name__ == "__main__":
    main()
