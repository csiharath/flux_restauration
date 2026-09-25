# flux-restoration

Search for minimal sets of reactions to unlock (bound relaxation) in order
to restore a target flux in a genome-scale metabolic model, via a MILP
(mixed-integer linear programming) formulation solved with
[COBRApy](https://opencobra.github.io/cobrapy/).

Developed as part of a metabolic network modeling project (MitoCore model)
applied to neuromuscular disease contexts.

## Principle

For a target reaction whose flux is abnormally low (for example
mitochondrial ATP production in a "pathological" contextualized model), we
search for the smallest set of reactions whose bounds (upper and/or lower)
would need to be relaxed for the model to reach a given target flux value
again.

Each candidate reaction is associated with a binary variable y_j:
- y_j = 0: the original bound is kept
- y_j = 1: the bound is relaxed up to `max_bound`

The objective minimizes `Σ y_j` under the constraint that the target
reaction's flux reaches `target_value`. By iterating and excluding
previously found sets (`get_solution_sets`), several distinct minimal sets
can be enumerated.

## Installation

With conda:

```bash
conda env create -f environment.yml
conda activate flux-restoration
```

<!-- With pip/venv:

```bash
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
``` -->

The default MILP solver is **Gurobi** (free academic license, needed for
realistically sized models). Without a license, use the open-source solver
included in COBRApy with `--solver glpk` (slower, suited to small models /
tests) — `environment.yml` already installs the GLPK bindings (`swiglpk`)
via conda-forge.

## Usage

```bash
python code/run_restoration.py \
    --model data/Mitocore_mouse_calpain_65.xml \
    --target-rxn OF_ATP_MitoCore \
    --target-value 45.4 \
    --default-bound 100 \
    --n 1000 \
    --output results/solution_sets.csv
```

Main options (see `--help` for the full list):

| Option | Description |
|---|---|
| `--model` | SBML model file (`.xml`) |
| `--target-rxn` | ID of the reaction whose flux should be restored |
| `--target-value` | Target flux value |
| `--n` | Number of distinct sets to search for (`-1` = all) |
| `--filtering` | Enables pFBA pre-filtering of candidate reactions |
| `--solver` | `gurobi` (default), `glpk`, `cplex`... |

The result is a CSV where each row is a minimal set of reactions to
unlock (one column per position, padded with `NaN` for shorter sets).

## Repository structure

```
flux-restoration/
├── README.md
├── environment.yml          
├── config.example.yaml      # record of the parameters used (copy to config.yaml)
├── .gitignore
├── data/
│   └── models/               # SBML models (not versioned, see below)
├── src/
│   └── flux_restoration.py   # business logic (filtering, MILP, enumeration)
├── scripts/
│   ├── run_restoration.py    # CLI entry point
│   ├── analyze_solution_sets.ipynb  # comparison / visualization of solution sets
│   └── benchmark_solvers.py  # Gurobi vs GLPK benchmark
├── results/                   # generated outputs (not versioned)
├── notebooks/                  # ad hoc exploration (optional)
└── tests/
    └── test_flux_restoration.py
```

### Models


## Tests

```bash
pytest tests/
```

Tests use the small `textbook` model shipped with COBRApy with the
`glpk` solver, to stay fast and avoid depending on a Gurobi license.

## Known limitations / possible improvements

- The pFBA pre-filtering (`--filtering`) barely reduces the number of
  candidates on large models (e.g. Recon3D): worth revisiting
  (see comments in `filter_reactions`).
- Unlocking the lower bound is not conditioned on the biological
  reversibility of the reaction — worth checking depending on the use
  case (an irreversible reaction unlocked on LB may not make biological
  sense).
- The CSV output format (one column per position in the set) is not very
  convenient for downstream analysis; a long format
  (`solution_set_id, reaction_id`) would be more practical.

## License


