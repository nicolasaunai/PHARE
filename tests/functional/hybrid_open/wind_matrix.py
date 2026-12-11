#!/usr/bin/env python3
"""
Open boundary, the uniform-wind matrix: runs wind.py case after case (one run at a time) and writes one
summary table.

    fields   Bz, By (along the face), Bx (normal), oblique (Bx = By = 1/sqrt 2), lobe (Bx with u_y 0.2)
    winds    sub-fast V 0.5, super-fast V 2.5, rest V 0
    faces    open stiffness 0, open stiffness 0.5 (total_pressure = the wind's)
Each case is compared with the same box whose x-upper face draws the KNOWN wind (s1: prescribed-hybrid-face,
fixed_B = fixed_E = False), node by node (wind.py --ref-mode direct), same seed: the difference is what the open
face does, and the box's own slowing (grid instability of the drifting plasma) cancels. A periodic run per case
is optional (--with-periodic): it only tells how far the box itself drifts.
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
FACES = {"open_r0": ["--upper", "open", "--stiffness", "0"],
         "open_r0.5": ["--upper", "open", "--stiffness", "0.5"]}
AGREE = 1e-9  # relative difference still called round-off


def parse():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--tag", required=True, help="names the summary and ends every run name")
    parser.add_argument("--ranks", type=int, default=2)
    parser.add_argument("--fields", nargs="+", default=list(FIELDS), choices=list(FIELDS))
    parser.add_argument("--winds", nargs="+", default=list(WINDS), choices=list(WINDS))
    parser.add_argument("--faces", nargs="+", default=list(FACES), choices=list(FACES))
    parser.add_argument("--checks", nargs="*", default=["layout", "ranks"], choices=["layout", "ranks"])
    parser.add_argument("--vth", default="0.3")
    parser.add_argument("--te", default="0.1")
    parser.add_argument("--ppc", default="100")
    parser.add_argument("--final-time", default="160")
    parser.add_argument("--extra", default="", help="more wind.py arguments for every run, one string")
    parser.add_argument("--nice", type=int, default=10)
    parser.add_argument("--force", action="store_true", help="run the references again")
    parser.add_argument("--with-periodic", action="store_true", help="also one periodic run per case (information)")
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--summary-only", action="store_true")
    return parser.parse_args()


class Run:
    """One wind.py run: its arguments, its directory, how it ended."""

    def __init__(self, label, wind_args, ranks):
        self.label = label
        self.wind_args = wind_args
        self.ranks = ranks
        self.directory = wind_script.out_dir(wind_script.parse(wind_args))
        self.exit_code = None
        self.minutes = None

    def command(self, nice):
        return (["nice", "-n", str(nice), "mpirun", "-n", str(self.ranks), sys.executable, "-u",
                 str(HERE / "wind.py")] + self.wind_args)

    def gates(self):
        path = self.directory / "gates.json"
        return json.loads(path.read_text()) if path.exists() else None

    def profiles(self):
        path = self.directory / "profiles.npz"
        return dict(np.load(path)) if path.exists() else None


def common_args(args, field, wind):
    return (["--velocity", WINDS[wind]] + FIELDS[field]
            + ["--vth", args.vth, "--te", args.te, "--ppc", args.ppc, "--final-time", args.final_time]
            + shlex.split(args.extra))


def plan(args):
    """The runs in the order they are made: each periodic reference before the faces that use it."""
    runs = []
    for field in args.fields:
        for wind in args.winds:
            base = common_args(args, field, wind)
            if args.with_periodic:
                runs.append(Run(f"{field} {wind} periodic", base + ["--upper", "periodic", "--tag", f"_{args.tag}"],
                                args.ranks))
            reference = Run(f"{field} {wind} s1 (reference)", base + ["--upper", "s1", "--tag", f"_{args.tag}"],
                            args.ranks)
            runs.append(reference)
            for face in args.faces:
                runs.append(Run(f"{field} {wind} {face}",
                                base + FACES[face] + ["--ref", str(reference.directory / "profiles.npz"),
                                                      "--ref-mode", "direct", "--tag", f"_{args.tag}"], args.ranks))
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
    ("flux", ("flux out = in",)),
    ("trends", ("box mass", "box flux")),
    ("E_t face", ("Ey x-upper", "Ez x-upper")),
    ("B_t/n", ("By / n", "Bz / n")),
    ("2dx", ("n  2dx", "Vx 2dx", "By 2dx", "Bz 2dx", "Ex 2dx")),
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
        return f"| {run.label} | {status} |" + " |" * (len(GATE_COLUMNS) + 4)
    numbers = result["numbers"]
    cells = [gate_column(result["gates"], prefixes) for _, prefixes in GATE_COLUMNS]
    keys = [f"{numbers['face_n']:+.2f}", f"{numbers['face_Vx']:+.2f}", f"{numbers['face_Et_bias']:+.2f}",
            f"{numbers['flux_out_minus_in']:+.2f}", f"{numbers['mass_trend_per_period']:+.3f}"]
    verdict = "PASS" if result["passed"] else "FAIL"
    return f"| {run.label} | {verdict} | " + " | ".join(cells + keys) + " |"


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
        + (f", extra `{args.extra}`" if args.extra else "") + ". Gates of PLAN_v4 section 4, against the periodic"
        " s1 run of the same box, node by node. Numbers in % (face = x-upper face node; V_x absolute at rest).",
        "",
        f"| case | verdict | {header_gates} | face n | face V_x | E_t bias | flux out-in | mass trend / period |",
        "|" + "---|" * (len(GATE_COLUMNS) + 7),
    ]
    lines += [case_row(run) for run in runs if not is_reference(run)]
    lines += ["", "## References (s1: the known wind drawn at the face; periodic: the box alone), their own numbers in %", "",
              "| reference | face n | V_x | mass trend / period |", "|---|---|---|---|"]
    for run in runs:
        if is_reference(run):
            result = run.gates()
            if result is None:
                lines.append(f"| {run.label} | not run | | |")
            else:
                numbers = result["numbers"]
                lines.append(f"| {run.label} | {numbers['face_n']:+.2f} | {numbers['face_Vx']:+.2f} | "
                             f"{numbers['mass_trend_per_period']:+.3f} |")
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
    path = RUNS / f"SUMMARY_{args.tag}.md"
    path.write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    print(f"\n[matrix] summary written to {path}")


def main():
    args = parse()
    runs, checks = plan(args)
    if not args.summary_only:
        for run in runs + [run for pair in checks.values() for run in pair]:
            execute(run, args)
    if not args.dry_run:
        write_summary(args, runs, checks)


if __name__ == "__main__":
    main()
