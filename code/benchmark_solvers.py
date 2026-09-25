"""
benchmark_solvers
==================

Compare Gurobi and GLPK for enumerating N minimal sets (N taken from
--n-values), on the full reaction set or on a subset (reactions with
non-default bounds), with multiple repeats per condition and a randomized
run order (to avoid a systematic drift — load, thermal — biasing one
solver over the other).

Each run is written immediately to --output (append + flush): nothing is
lost if the benchmark is interrupted, which matters for potentially long
n=1000 conditions.

Example
-------
    python scripts/benchmark_solvers.py \
        --model data/models/Mitocore_mouse_calpain_65.xml \
        --target-rxn OF_ATP_MitoCore \
        --target-value 45.4 \
        --default-bound 100 \
        --solvers gurobi glpk \
        --n-values 1 20 1000 \
        --scopes full subset \
        --repeats 5 \
        --output results/benchmark.csv

Re-running the command (possibly with different --n-values/--repeats)
simply appends rows to the same CSV.
"""

from __future__ import annotations

import argparse
import csv
import logging
import random
import sys
import time
from pathlib import Path

import cobra

# sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from flux_restoration import get_solution_sets, configure_logging  # noqa: E402

logger = logging.getLogger(__name__)

FIELDNAMES = ["solver", "n_target", "scope", "repeat", "n_found", "seconds", "timestamp"]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--model", required=True, type=Path)
    parser.add_argument("--target-rxn", required=True)
    parser.add_argument("--target-value", required=True, type=float)
    parser.add_argument("--default-bound", type=float, default=100.0)
    parser.add_argument("--solvers", nargs="+", default=["gurobi", "glpk"])
    parser.add_argument("--n-values", nargs="+", type=int, default=[1, 20, 1000])
    parser.add_argument("--scopes", nargs="+", choices=["full", "subset"], default=["full", "subset"])
    parser.add_argument("--repeats", type=int, default=5, help="Repeats per condition")
    parser.add_argument("--threads", type=int, default=1, help="Threads per solver (1 = fair comparison)")
    parser.add_argument("--filtering", action="store_true")
    parser.add_argument("--seed", type=int, default=0, help="Seed for the randomized run order")
    parser.add_argument("--output", type=Path, default=Path("results/benchmark.csv"))
    parser.add_argument("--log-level", default="INFO")
    return parser.parse_args()


def build_conditions(args: argparse.Namespace) -> list[tuple[str, int, str, int]]:
    return [
        (solver, n, scope, repeat)
        for solver in args.solvers
        for n in args.n_values
        for scope in args.scopes
        for repeat in range(args.repeats)
    ]


def main() -> None:
    args = parse_args()
    # See flux_restoration.configure_logging: raising just the root logger's
    # level is not enough to silence library log calls (GLPK's terminal
    # output leaks through it), so this sets a WARNING floor on the root
    # handler and gives our own logger a dedicated one.
    configure_logging(args.log_level)

    model = cobra.io.read_sbml_model(str(args.model))
    # full_rxn_ids = [r.id for r in model.reactions]
    transport_rxns = ["ICDHy",
    "r1434",
    "O2t",
    "HCO3t_MitoCore",
    "GLCt1r",
    "HDCAtr",
    "L_LACt2r",
    "BHBt",
    "ACACt2",
    "BUTt2r",
    "GLYCt",
    "HIStiDF",
    "ILEtec",
    "LEUtec",
    "LYStiDF",
    "METtec",
    "PHEtec",
    "r2534",
    "TRPt",
    "VALtec",
    "ARGtiDF",
    "ASPte",
    "CYStec",
    "GLYt2r",
    "PROt2r",
    "r2526",
    "TYRt",
    "r2532",
    "ALAt2r",
    "ACt2r"]
    subset_rxn_ids = [r.id for r in model.reactions if r.bounds != (-args.default_bound, args.default_bound)]

    scope_map = {"full": subset_rxn_ids, "subset": transport_rxns}
    logger.info("full = %d reactions, subset = %d reactions", len(subset_rxn_ids), len(transport_rxns))

    conditions = build_conditions(args)
    random.Random(args.seed).shuffle(conditions)
    n_conditions = len(args.solvers) * len(args.n_values) * len(args.scopes)
    logger.info("%d runs to execute (%d conditions x %d repeats).", len(conditions), n_conditions, args.repeats)

    args.output.parent.mkdir(parents=True, exist_ok=True)
    write_header = not args.output.exists()
    with open(args.output, "a", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=FIELDNAMES)
        if write_header:
            writer.writeheader()

        for solver, n, scope, repeat in conditions:
            model.solver = solver
            try:
                model.solver.problem.Params.Threads = args.threads
            except AttributeError:
                logger.debug("Solver %s does not expose Threads, parameter ignored.", solver)

            logger.info("solver=%s n=%d scope=%s repeat=%d", solver, n, scope, repeat)
            start = time.perf_counter()
            sets = get_solution_sets(
                model,
                args.target_rxn,
                args.target_value,
                n=n,
                max_bound=args.default_bound,
                rxn_set=scope_map[scope],
                filtering=args.filtering,
                #solver_verbosity=0,  # applied inside minimal_restoration on each copied model
                show_progress=False,
            )
            elapsed = time.perf_counter() - start

            writer.writerow(
                {
                    "solver": solver,
                    "n_target": n,
                    "scope": scope,
                    "repeat": repeat,
                    "n_found": len(sets),
                    "seconds": elapsed,
                    "timestamp": time.strftime("%Y-%m-%dT%H:%M:%S"),
                }
            )
            f.flush()
            logger.info("-> %.2fs, %d set(s) found", elapsed, len(sets))


if __name__ == "__main__":
    main()
