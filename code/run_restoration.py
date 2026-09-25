#!/usr/bin/env python
"""
Search for minimal sets of reactions to unlock in order to restore a
target flux in a metabolic model, and export the results to CSV.

Example
-------
    python scripts/run_restoration.py \
        --model data/models/Mitocore_mouse_calpain_65.xml \
        --target-rxn OF_ATP_MitoCore \
        --target-value 45.4 \
        --default-bound 100 \
        --n 1000 \
        --output results/solution_sets.csv
"""

from __future__ import annotations

import argparse
import logging
import time
from pathlib import Path

import cobra
import pandas as pd

import sys

# sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from flux_restoration import get_solution_sets, configure_logging


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--model", required=True, type=Path, help="SBML model file (.xml)")
    parser.add_argument("--target-rxn", required=True, help="Target reaction ID")
    parser.add_argument("--target-value", required=True, type=float, help="Target flux value")
    parser.add_argument("--default-bound", type=float, default=100.0, help="Default model bound")
    parser.add_argument("--n", type=int, default=100, help="Number of sets to search for (-1 = all)")
    parser.add_argument("--solver", default="gurobi", help="MILP solver (gurobi, glpk...)")
    parser.add_argument("--mip-gap", type=float, default=1e-5, help="Tolerated optimality gap")
    parser.add_argument("--threads", type=int, default=1, help="Number of threads for the solver")
    parser.add_argument("--filtering", action="store_true", help="Enable pFBA pre-filtering of candidates")
    parser.add_argument("--output", type=Path, default=Path("results/solution_sets.csv"))
    parser.add_argument("--log-level", default="INFO")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    configure_logging(args.log_level)
    logger = logging.getLogger(__name__)


    start_time = time.time()

    model = cobra.io.read_sbml_model(str(args.model))
    model.solver = args.solver
    

    try:
        model.solver.problem.Params.MIPGap = args.mip_gap
        model.solver.problem.Params.Threads = args.threads
    except AttributeError:
        # The chosen solver does not expose these parameters (e.g. glpk); ignore.
        logger.info("Solver %s does not expose MIPGap/Threads, parameters ignored.", args.solver)

    # rxn_subset = ["ICDHy",
    # "r1434",
    # "O2t",
    # "HCO3t_MitoCore",
    # "GLCt1r",
    # "HDCAtr",
    # "L_LACt2r",
    # "BHBt",
    # "ACACt2",
    # "BUTt2r",
    # "GLYCt",
    # "HIStiDF",
    # "ILEtec",
    # "LEUtec",
    # "LYStiDF",
    # "METtec",
    # "PHEtec",
    # "r2534",
    # "TRPt",
    # "VALtec",
    # "ARGtiDF",
    # "ASPte",
    # "CYStec",
    # "GLYt2r",
    # "PROt2r",
    # "r2526",
    # "TYRt",
    # "r2532",
    # "ALAt2r",
    # "ACt2r"]
    
    rxn_subset = [
        r.id for r in model.reactions if r.bounds != (-args.default_bound, args.default_bound)
    ]
    logger.info("Number of reactions with non-default bounds: %d", len(rxn_subset))

    sets = get_solution_sets(
        model,
        args.target_rxn,
        args.target_value,
        max_bound=args.default_bound,
        rxn_set=rxn_subset,
        n=args.n,
        filtering=args.filtering,
    )
    logger.info("Found %d distinct set(s) restoring the target flux.", len(sets))

    args.output.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(sets).to_csv(args.output, index=False)
    logger.info("Results written to %s", args.output)

    logger.info("Total time: %.1f s", time.time() - start_time)


if __name__ == "__main__":
    main()
