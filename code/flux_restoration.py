"""
flux_restoration
=================

Search for the minimal set(s) of reaction bounds to relax in order to
restore a target flux in a COBRA metabolic model (MILP formulation).

This module only contains the business logic (no I/O, no CLI): see
`scripts/run_restoration.py` for a command-line usage example.
"""

from __future__ import annotations

import logging
import os
import sys
from contextlib import contextmanager
from typing import Iterable, Sequence

import cobra

logger = logging.getLogger(__name__)

DEFAULT_MAX_BOUND = 1000.0
_REV_SUFFIX = "_rev"


def configure_logging(level: str | int = "INFO") -> None:
    """Configure logging so only *our* messages (this module and the calling
    script's ``__main__`` logger) are shown at `level`, while every other
    logger's output is capped at WARNING regardless of its own level.

    Why this needs two separate handlers: raising the *root* logger's level
    to WARNING is not enough to silence library log calls (this was tried
    and did not silence GLPK's terminal output relayed through optlang).
    That's because Python's logging only checks a record's level against
    its *originating* logger before propagating it — ancestor loggers'
    levels are never re-checked, only ancestor *handlers*' levels are. If a
    dependency sets its own logger's level independently of root (which is
    apparently what happens here), the record sails past root's level and
    only a WARNING-level *handler* on root will actually stop it. Our own
    logger gets a dedicated handler with `propagate=False` so it isn't
    subject to that WARNING floor.
    """
    formatter = logging.Formatter("%(asctime)s [%(levelname)s] %(message)s")

    root_handler = logging.StreamHandler()
    root_handler.setLevel(logging.WARNING)
    root_handler.setFormatter(formatter)
    root = logging.getLogger()
    root.handlers = [root_handler]
    root.setLevel(logging.WARNING)

    own_handler = logging.StreamHandler()
    own_handler.setFormatter(formatter)
    for name in (__name__, "__main__"):
        own_logger = logging.getLogger(name)
        own_logger.handlers = [own_handler]
        own_logger.propagate = False
        own_logger.setLevel(level)


@contextmanager
def silence_stdout():
    """Temporarily redirect stdout to /dev/null.

    Useful to suppress the verbose messages emitted by COBRApy/the solver
    while copying or optimizing a model.
    """
    with open(os.devnull, "w") as devnull:
        old_stdout = sys.stdout
        sys.stdout = devnull
        try:
            yield
        finally:
            sys.stdout = old_stdout


def filter_reactions(
    model: cobra.Model,
    target_rxn_id: str,
    target_value: float,
    rxn_ids: Sequence[str],
    max_bound: float = DEFAULT_MAX_BOUND,
) -> list[cobra.Reaction] | None:
    """Pre-filter a list of candidate reactions.

    Opens the bounds of all candidate reactions and runs pFBA: only the
    reactions that carry a non-zero flux in that solution are kept. This
    reduces the size of the downstream MILP.

    Returns None if the target is infeasible even with all candidates
    fully open.
    """
    with model:
        for rid in rxn_ids:
            rxn = model.reactions.get_by_id(rid)
            rxn.lower_bound = -max_bound
            rxn.upper_bound = max_bound

        try:
            pfba_sol = cobra.flux_analysis.pfba(model)
        except Exception:
            logger.warning("Filtering failed: the model appears structurally infeasible.")
            return None

        if pfba_sol.status != "optimal" or pfba_sol.fluxes[target_rxn_id] < (target_value - 1e-6):
            logger.info("Infeasible: the target cannot be reached even with all candidates open.")
            return None

        filtered_ids = [rid for rid in rxn_ids if abs(pfba_sol.fluxes[rid]) > 1e-6]

    logger.info("Filtering reduced candidates from %d to %d.", len(rxn_ids), len(filtered_ids))
    return [model.reactions.get_by_id(rid) for rid in filtered_ids]


def minimal_restoration(
    original_model: cobra.Model,
    target_rxn_id: str,
    target_value: float,
    max_bound: float = DEFAULT_MAX_BOUND,
    blocked_set: Sequence[Sequence[str]] | None = None,
    rxn_set: Sequence[str] | None = None,
    size_min: int | None = None,
    size_max: int | None = None,
    filtering: bool = False,
) -> list[str] | None:
    """Find the minimal set of bounds to relax in order to reach `target_value`.

    For each candidate reaction, a binary variable y_j allows (or not) its
    bound to be relaxed (UB and/or LB separately for reversible reactions).
    The objective minimizes the sum of the y_j under the constraint that
    the flux of `target_rxn_id` reaches `target_value`.

    Parameters
    ----------
    original_model : cobra.Model
        Reference model (copied internally, never modified in place).
    target_rxn_id : str
        Reaction whose flux should be restored.
    target_value : float
        Target flux value to reach (constraint lb=target_value).
    max_bound : float
        Bound that "unlocked" reactions can reach.
    blocked_set : list of sets of reaction_id already found
        Prevents finding exactly a solution set already identified (used
        by `get_solution_sets` to enumerate distinct solutions).
    rxn_set : list of candidate reaction_id (all reactions if None).
    size_min, size_max : optional bounds on the solution set size.
    filtering : enables pFBA pre-filtering (see `filter_reactions`).

    Returns
    -------
    list[str] | None
        List of reaction IDs to unlock (suffix "_rev" for a lower-bound
        unlock), or None if no optimal solution was found.
    """
    with silence_stdout():
        model = original_model.copy()
        
    try:
        model.solver.configuration.verbosity = 0
    except AttributeError:
        pass


    prob = model.problem
    y_vars: dict[str, object] = {}

    target_rxn = model.reactions.get_by_id(target_rxn_id)

    # Constraints 1: Target requirement
    target_cons = prob.Constraint(target_rxn.flux_expression, lb=target_value, name="target_flux")
    model.add_cons_vars([target_cons])

    rxn_list: Iterable[cobra.Reaction]
    rxn_list = model.reactions if rxn_set is None else [model.reactions.get_by_id(rid) for rid in rxn_set]

    # Pre-filtering step 
    if filtering:
        candidate_ids = [rxn.id for rxn in rxn_list]
        filtered_rxns = filter_reactions(model, target_rxn_id, target_value, candidate_ids, max_bound=max_bound)
        if filtered_rxns is None:
            return None
    else:
        filtered_rxns = rxn_list

    for rxn in filtered_rxns:
        if rxn.upper_bound < max_bound:
            y = prob.Variable(f"y_{rxn.id}", type="binary")
            y_vars[rxn.id] = y
            ub_factor = max_bound - rxn.upper_bound
            ub_cons = prob.Constraint(
                rxn.flux_expression - (ub_factor * y),
                ub=rxn.upper_bound,
                name=f"unlock_ub_{rxn.id}",
            )
            rxn.upper_bound = max_bound
            model.add_cons_vars([y, ub_cons])

        if rxn.lower_bound > -max_bound:
            y = prob.Variable(f"y_{rxn.id}{_REV_SUFFIX}", type="binary")
            y_vars[f"{rxn.id}{_REV_SUFFIX}"] = y
            lb_factor = -max_bound - rxn.lower_bound
            lb_cons = prob.Constraint(
                rxn.flux_expression - (lb_factor * y),
                lb=rxn.lower_bound,
                name=f"unlock_lb_{rxn.id}",
            )
            rxn.lower_bound = -max_bound
            model.add_cons_vars([y, lb_cons])

    model.objective = prob.Objective(sum(y_vars.values()), direction="min")

    if size_min is not None:
        model.add_cons_vars(prob.Constraint(sum(y_vars.values()), lb=size_min, name="min_size"))
    if size_max is not None:
        model.add_cons_vars(prob.Constraint(sum(y_vars.values()), ub=size_max, name="max_size"))

    if blocked_set:
        for i, group in enumerate(blocked_set):
            model.add_cons_vars(
                prob.Constraint(
                    sum(y_vars[rid] for rid in group),
                    ub=len(group) - 1,
                    name=f"no_modify_set_{i}",
                )
            )

    try:
        solution = model.optimize()
    except Exception:
        logger.error("Error while solving the MILP problem. No solution found.")
        return None

    if solution.status == "optimal":
        return [rid for rid, var in y_vars.items() if var.primal > 0.5]

    logger.info("Infeasible: the target cannot be reached even by unlocking all bounds.")
    return None


def get_solution_sets(
    model: cobra.Model,
    target_rxn_id: str,
    target_value: float,
    n: int = 5,
    max_bound: float = DEFAULT_MAX_BOUND,
    rxn_set: Sequence[str] | None = None,
    size_min: int | None = None,
    size_max: int | None = None,
    filtering: bool = False,
    show_progress: bool = False,
) -> list[list[str]]:
    """Enumerate up to `n` distinct minimal sets (or all of them if n == -1).

    Each previously found set is blocked (via `blocked_set`) before the
    next call to `minimal_restoration`, forcing the search to return a
    different set at each iteration.
    """
    solution_sets: list[list[str]] = []
    common_kwargs = dict(
        rxn_set=rxn_set,
        size_min=size_min,
        size_max=size_max,
        filtering=filtering,
        max_bound=max_bound,
    )

    if n == -1:#enumerate all possible solutions until no more can be found
        i = 0
        while True:
            modified = minimal_restoration(
                model, target_rxn_id, target_value, blocked_set=solution_sets, **common_kwargs
            )
            if modified is None:
                break
            i += 1
            logger.info("Found solution set %d.", i)
            solution_sets.append(modified)
    else:
        iterator = range(n)
        if show_progress:
            from tqdm import tqdm

            iterator = tqdm(iterator)
        for _ in iterator:
            modified = minimal_restoration(
                model, target_rxn_id, target_value, blocked_set=solution_sets, **common_kwargs
            )
            if modified is None:
                break
            solution_sets.append(modified)

    return solution_sets


def get_flux(
    original_model: cobra.Model,
    set_rxn_id: Sequence[str],
    target_rxn_id: str = "OF_ATP_MitoCore",
    target_value: float = 45.4,
    save: bool = False,
    max_bound: float = DEFAULT_MAX_BOUND,
):
    """Replay a set of unlocks and report the resulting fluxes.

    Returns
    -------
    str if `save=True` (text report ready to be written to a file),
    otherwise the COBRA `Solution` object from the second optimization
    (the report is then logged via `logging`).
    """
    with silence_stdout():
        model = original_model.copy()

    model.reactions.get_by_id(target_rxn_id).upper_bound = target_value
    model.objective = target_rxn_id
    model.optimize()
    flux_target = model.reactions.get_by_id(target_rxn_id).flux

    lines = [f"Flux through target reaction {target_rxn_id} with no bound unlocked: {flux_target}"]

    original_bounds: dict[str, float] = {}
    for rxn in set_rxn_id:
        is_reverse = rxn.endswith(_REV_SUFFIX)
        rxn_id = rxn[: -len(_REV_SUFFIX)] if is_reverse else rxn
        reaction = model.reactions.get_by_id(rxn_id)

        if is_reverse:
            original_bounds[rxn_id] = reaction.lower_bound
            reaction.lower_bound = -max_bound
        else:
            original_bounds[rxn_id] = reaction.upper_bound
            reaction.upper_bound = max_bound

    model.reactions.get_by_id(target_rxn_id).bounds = (flux_target, target_value)
    solution = model.optimize()

    for rxn in set_rxn_id:
        is_reverse = rxn.endswith(_REV_SUFFIX)
        rxn_id = rxn[: -len(_REV_SUFFIX)] if is_reverse else rxn
        reaction = model.reactions.get_by_id(rxn_id)
        note = original_model.reactions.get_by_id(rxn_id).notes

        lines.append(f"\nReaction {rxn_id}: {reaction.name}")
        if note and "SUBSYSTEM" in note:
            lines.append(f"Subsystem: {note['SUBSYSTEM']}")

        bound_kind = "LB" if is_reverse else "UB"
        new_bound = -max_bound if is_reverse else max_bound
        lines.append(f"Changing {bound_kind} of {rxn_id}: {original_bounds[rxn_id]} -> {new_bound}")
        lines.append(f"Flux through {rxn_id} (bound unlocked): {reaction.flux}")

    lines.append(f"\nFlux through target reaction {target_rxn_id}: {model.reactions.get_by_id(target_rxn_id).flux}")
    report = "\n".join(lines)

    if save:
        return report

    logger.info(report)
    return solution
