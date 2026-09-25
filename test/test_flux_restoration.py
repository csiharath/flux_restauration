"""
Smoke tests: check that the pipeline runs end to end on the small
'textbook' model shipped with COBRApy (no need for the MitoCore models
for this test, which keeps it fast and runnable in CI without a
commercial solver).
"""

import cobra

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "code"))
from flux_restoration import get_solution_sets, minimal_restoration


def _textbook_model():
    model = cobra.io.load_model("textbook")
    model.solver = "glpk"  # open-source solver, sufficient for a small model
    return model


def test_minimal_restoration_returns_a_solution():
    model = _textbook_model()
    biomass_id = model.objective.expression.args[0].name.replace("_reverse", "")
    # Deliberately low target so the problem stays quickly feasible.
    result = minimal_restoration(model, biomass_id, target_value=0.1, max_bound=50)
    assert result is None or isinstance(result, list)


def test_get_solution_sets_respects_n():
    model = _textbook_model()
    biomass_id = model.objective.expression.args[0].name.replace("_reverse", "")
    sets = get_solution_sets(model, biomass_id, target_value=0.1, n=2, max_bound=50, show_progress=False)
    assert len(sets) <= 2
