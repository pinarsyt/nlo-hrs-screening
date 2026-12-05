# Case studies

Each numbered directory measures one or more of the claims the repository makes. The
claim-to-study mapping, in both directions, is in [CLAIMS.md](CLAIMS.md).

| Study | What it measures | Wall-clock |
|---|---|---|
| [01_raw_output_parse_and_termination](01_raw_output_parse_and_termination/) | Parse of all 240 deposited outputs; harmonic-frequency census. | 4 s |
| [02_hyper_rayleigh_averaging_routes](02_hyper_rayleigh_averaging_routes/) | Hyper-Rayleigh observables by independent routes; Kleinman asymmetry. | 1 s |
| [03_vector_versus_hrs_ranking](03_vector_versus_hrs_ranking/) | Rank disagreement between the two response measures. | 3 s |
| [04_cross_functional_rank_persistence](04_cross_functional_rank_persistence/) | Magnitude spread and rank agreement across four levels of theory. | 3 s |
| [05_frequency_dispersion_at_1064_nm](05_frequency_dispersion_at_1064_nm/) | Enhancement of both measures at the fundamental. | 3 s |
| [06_figure_output_formats](06_figure_output_formats/) | Files written per figure, their resolution and compression, marker sizing. | 40 to 67 s |
| [07_input_and_geometry_provenance](07_input_and_geometry_provenance/) | Each deposited input against its reconstruction; routes; geometry provenance. | 3 s |
| [08_exploratory_descriptor_diagnostics](08_exploratory_descriptor_diagnostics/) | Leave-one-out ridge error; family-resolved rank associations. | 3 s |

## Running them

All eight, in order, with a pass or fail verdict and the wall-clock time of each:

```bash
python scripts/run_case_studies.py
```

One study on its own:

```bash
python case_studies/03_vector_versus_hrs_ranking/run.py
```

Through the test suite, where the same eight runs are collected as `slow` tests:

```bash
python -m pytest -q -m slow tests/test_case_studies.py
```

The whole set takes one to two minutes, of which study 06 is two thirds because it
redraws every figure. Studies 01 and 07 read the deposited archive, so they need the repository
checked out in full rather than a sparse clone.

## What each directory holds

| File | Content |
|---|---|
| `README.md` | What the study measures and which claims it validates. |
| `README.tex` | The same report in LaTeX, over the shared layout in [preamble.tex](preamble.tex); `python scripts/build_case_study_pdfs.py` renders each one to a `README.pdf` beside the source. |
| `README.pdf` | The typeset report a reviewer reads without cloning, rendered from `README.tex` with MiKTeX (LuaLaTeX); a rebuild reproduces it byte for byte. |
| `objective.md` | The claim under test, the falsification condition, the expectation, and the finding. |
| `interpretation.md` | What the measured result does and does not establish. |
| `run.py` | The study. Ends in assertions that state the falsification condition. |
| `expected_output.txt` | The committed report, written with LF line endings. |
| `runtime.txt` | Machine, environment, wall-clock time, reproducibility assessment. |

Each run writes `observed_output.txt` beside `run.py` and compares it with
`expected_output.txt` byte for byte, naming the first differing line when they disagree.
`observed_output.txt` is a build artefact and is not committed.
