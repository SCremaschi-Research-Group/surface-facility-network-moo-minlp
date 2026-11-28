# Surface Facility Network Design — Multi-Objective MINLP

> **Status:** Research code / template documentation. Review the assumptions, solver settings, and file paths for your environment before running optimization cases.

## Overview

This repository contains a Python/Pyomo model for surface-facility network design. It explores trade-offs among sand carryover, sand accumulation, and equipment cost, including erosion-related equipment replacement. The workflow includes an ε-constraint formulation, an MILP-based reformulation/relaxation, and a derivative-free optimization (DFO) workflow with Pareto and MCDA analysis.

## Repository structure

```text
.
├── README.md
├── LICENSE
└── src/
    ├── main.py
    ├── model_core.py
    ├── constraint.py
    ├── parameters_design.py
    ├── parameters_reformulation.py
    ├── parameters_well7.py
    ├── var_store.py
    └── epsilon_generator.py
```

### Source files

| File | Purpose |
|---|---|
| `src/main.py` | Builds and solves a selected MINLP or MILP case. Parses ε bounds and run settings from command-line arguments; writes solver logs, timing records, and objective data. |
| `src/model_core.py` | Defines the Pyomo model sets, variables, and selected objective. |
| `src/constraint.py` | Adds model constraints. |
| `src/parameters_design.py` | Loads equipment design bounds and other design parameters. |
| `src/parameters_reformulation.py` | Loads reformulation parameters and bounds used by the MILP/MINLP workflow. |
| `src/parameters_well7.py` | Provides well/production parameters for case 7. `main.py` imports `parameters_well{case}`, so add a matching module for any other case value. |
| `src/var_store.py` | Stores and retrieves variable values used to initialize model variables. |
| `src/epsilon_generator.py` | Runs the DFO/ε-constraint workflow and computes Pareto/MCDA results, including TOPSIS and D-CRITIC calculations. |

## Model outputs

Depending on the run and configuration, the scripts may create:

- `obj_data.pkl` — serialized objective and bound data used by the ε-generation workflow.
- Solver log files and `Solution_time_*.xlsx` timing workbooks under the configured output directory.
- `rbfopt_iteration_results.xlsx` — per-iteration DFO results when running `epsilon_generator.py`.

Output locations are currently configured in the scripts and may need to be changed for your machine or cluster.

## Requirements

The repository does not currently include a dependency lockfile or installation manifest. Configure a Python environment with the packages used by the workflow, including:

- Python
- Pyomo
- NumPy
- pandas and an Excel engine supported by pandas (for example, `openpyxl`)
- SciPy
- RBFOpt (for `epsilon_generator.py`)

You will also need compatible solver executables and licenses for the solver(s) selected in the scripts. The current code references BARON and Gurobi, and also contains configuration for IPOPT, BONMIN, and GAMS. Availability, licensing, and solver interfaces depend on your installation.

## Configuration before running

1. Install the Python packages and optimization solvers required for the chosen workflow.
2. Edit the hard-coded solver executable/library paths and output directories in `src/main.py` and `src/epsilon_generator.py` for your environment.
3. Confirm that the solver names configured through Pyomo are available and licensed.
4. Choose a valid `case` for which a matching `parameters_well{case}.py` module exists.
5. Review the model data, objective bounds, ε values, and other case assumptions before starting a potentially long solve.

## Running

Run commands from the `src/` directory so that the local modules can be imported, or configure `PYTHONPATH` to include `src/`.

`main.py` requires all of the following arguments:

```bash
cd src
python main.py \
  --ep1 <value> \
  --ep2 <value> \
  --ep3 <value> \
  --p3 <value> \
  --p4 <value> \
  --it <value> \
  --dp <value> \
  --loc <integer> \
  --case <integer>
```

Replace each placeholder with a value appropriate to your study. The meaning and valid ranges of these inputs are determined by the implementation and case setup; verify them before running. The `epsilon_generator.py` script currently contains its own run settings and environment-specific paths, so review those settings before using it.

## Reproducibility and interpretation

- Record the Python/package versions, solver versions, solver options, input parameters, and machine used for each study.
- Check solver termination status and feasibility before interpreting a reported solution.
- Treat results as dependent on the supplied physical assumptions, parameter bounds, reformulation settings, and solver configuration.
- Do not compare cases unless their inputs and modeling assumptions are consistent.

## Citation

If you use this code in a publication, cite the associated project or paper:

> **[Add author(s), title, publication, year, and DOI or URL.]**

## License

See [`LICENSE`](LICENSE) for license terms.

## Contact

For questions or contributions, open a GitHub issue or contact **[maintainer/contact information]**.
