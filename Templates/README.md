# Templates

Notebooks to start a computation of your own from. `Examples/` shows what the
package does; a template is a specification you fill in: you edit one section,
evaluate the notebook from the top, and read the results.

| Notebook | What you give | What you get |
|---|---|---|
| `01-LatticeAction.nb` | a Lagrangian as a cochain expression, its gauge transformations as rules | total derivative or not (a proof), the primitive, a missing correction term, the levels for which a large gauge transformation is harmless |
| `02-BackgroundAnomaly.nb` | a theory, the coupling of a background field, the background gauge transformation | the terms of the change, the counterterm, the anomaly in d dimensions and as inflow from d + 1, its class |
| `03-ExactExpectation.nb` | lattice, coupling, operators of the modified Villain theory | Wilson and 't Hooft operators, the duality, whether a dilute gas of monopoles is an approximation, the dependence on theta |
| `04-LinkConfiguration.nb` | U(1) link angles as arrays (from a simulation, or made in the notebook) | the Villain field, admissibility, monopoles, topological charge, fluxes, Wilson and Polyakov loops, averages over a set |
| `05-PaperCrosscheck.nb` | formulas of a paper, typed in with a dictionary of the notation | agreement as identities on cubes and simplices, the difference where they do not agree, numbers, a record |

Every template has the same sections:

0. Load
1. What is checked or computed, and when it holds
2. Conventions
3. Your input: the only section to edit
4. Checks or results: evaluate as they are
5. Reading the results, and what to suspect when a check gives False

The examples filled in are taken from the tests of the package. The identities
of templates 1 and 2 that are not in `Tests/` are checked with random cochains,
on cubes and on simplices, in `reference/templates_reference.py`. The expected
results written in the text cells are therefore known values, except for the
random configurations of template 4.

## Using a template

Copy the notebook, open the copy in Mathematica, edit section 3 and evaluate
from the top. The first cell loads the package from the folder above the
notebook; if your copy is somewhere else, replace it by
`PacletDirectoryLoad["/path/to/Operadica"]`.

The templates of one kernel session share their symbols. Each template clears
the symbols it needs without values in its first input cell of section 3.

## The package files

The notebook is the source. `Name.wl` next to each notebook holds the same
text cells (as comments) and input cells (as code), without output; it is
written by a script and is there to read changes with `git diff` and to run a
template without a front end.

```
wolframscript -file Scripts/ExtractTemplates.wls          # write Templates/*.wl from the notebooks
wolframscript -file Scripts/ExtractTemplates.wls check    # exit code 1 if a .wl is not up to date
wolframscript -file Scripts/RunExamples.wls               # evaluate the input cells of Examples/ and Templates/
wolframscript -file Templates/01-LatticeAction.wl         # run one template as a script
```

After editing a notebook: run `ExtractTemplates.wls`, look at the diff of the
`.wl`, run `RunExamples.wls`, and commit the notebook and the `.wl` together.
Do not edit a `.wl` by hand; the next run of the script overwrites it.

The notebooks are stored without output cells. To keep the output in the
repository, evaluate a notebook in the front end and save it; the scripts read
both forms (cells that hold strings, and cells that hold boxes).
