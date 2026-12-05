# NLO multidescriptor screening: user manual

This manual takes you from a machine with nothing installed to a complete regeneration of
every table, every statistic and every figure in this repository. Read it from the top and
run the commands in the order they appear. You do not need any other document.

Contents: requirements, then section 1 (install), section 2 (the first run), section 3
(where every output lands), section 4 (the stages on their own), section 5 (the command-line
interface), section 6 (tests), section 7 (case studies), section 8 (the Gaussian inputs and
the cluster templates), section 9 (reading the main results), section 10 (troubleshooting)
and section 11 (where to go next). Sections 1 and 2 take about 15 minutes of waiting and a
few minutes of typing; the whole manual takes about an hour to walk.

## At a glance

- **What this repository is.** A Python package, a command-line program and a set of stage
  scripts that re-read 240 archived Gaussian 16 output files committed inside the
  repository, rebuild the descriptor tables, recompute the statistics, redraw 16 figures in
  four file formats each, and rebuild the 240 Gaussian input files from the routes the
  outputs echo.
- **Who it is for.** Anyone who wants to check the analysis or reuse it: a reviewer, a
  reader of the deposited data, or a chemist who wants the same descriptors for another
  library of molecules.
- **What you will be able to do after reading this manual.** Install the exact software
  environment the deposited results were produced in; run the whole analysis in about one
  minute; run each stage on its own; run the test suite; run the eight case studies; find
  every output file and know what it holds.
- **What you do not need.** Gaussian 16 is not required. The calculations were run once and
  their outputs are committed in `data/raw/`. No step in this manual runs Gaussian, and no
  step needs an internet connection after the clone and the dependency install.

### Vocabulary used throughout

- **Molecule identifiers `M1`–`M30`.** The thirty pi-conjugated organic molecules of the
  library.
- **Stage.** One kind of Gaussian calculation: geometry optimization, harmonic frequency,
  static polarizability and hyperpolarizability, TD-DFT, or frequency-dependent second
  harmonic generation (SHG).
- **Level of theory.** A functional and a basis set, for example `CAM-B3LYP/6-31+G(d,p)`.
- **Vector contraction, `beta_static_au`.** The norm of the first-hyperpolarizability
  vector that Gaussian prints.
- **HRS amplitude, `beta_HRS_au`.** The hyper-Rayleigh scattering amplitude computed from
  the full Cartesian tensor.
- **a.u.** Atomic units. For the first hyperpolarizability, 1 a.u. = 8.6393 x 10^-33 esu.

### The environment this manual was walked in

Every command that this manual pairs with an expected output was executed on:

- Windows 11 Pro, build 26300, x86-64.
- A laptop processor reported by Windows as `Intel64 Family 6 Model 154 Stepping 3`, 16
  logical cores, 7.7 GB RAM, no GPU.
- CPython 3.13.12, 64-bit.
- The package versions pinned in `requirements.lock.txt`.
- Git 2.53.0, pip 26.0.1.

The exceptions are the macOS and Linux installer commands in sections 1.1 and 1.2, which are
the platform equivalents of the Windows commands and were not run on this machine. Where a
command behaves differently on macOS or Linux, the manual says so. Where a step was
exercised under a second environment (a conda environment with newer libraries), the manual
reports what changed.

## Requirements

### Operating system

Windows 10 or newer, macOS 13 or newer, or a Linux distribution with Python 3.10 or newer
available (Ubuntu 22.04 and newer, Debian 12 and newer, Fedora 38 and newer all qualify).
The code uses no operating-system-specific feature.

### Hardware

| Resource | Requirement | Why |
|---|---|---|
| CPU | Any x86-64 or ARM64 processor. One core is enough; the analysis is single-threaded. | The whole pipeline is scalar arithmetic over 30 molecules. |
| RAM | 4 GB free. The walk above ran on a machine with 7.7 GB total. | The largest archived output is 17.3 MB and is read in one pass. |
| Disk | 1.5 GB free: about 420 MB for the checkout (202 MB of archived Gaussian outputs in the working tree and about 199 MB in the `.git` directory) and about 400 MB for the Python environment. | The archive is committed in the repository so that a fresh clone reproduces the analysis without a separate download. |
| GPU | Not used. | No step performs linear algebra large enough to benefit. |
| Network | Needed twice: once to clone, once to install the five dependencies. Not needed afterwards. | |

### Software

| Software | Version | Needed for |
|---|---|---|
| Python | 3.10 or newer. The deposited results and this walk used CPython 3.13.12. | Everything. |
| Git | Any current release. The walk used 2.53.0. | Cloning the repository. |
| pip | Ships with Python 3.10 and newer. | Installing the dependencies on the pip route. |
| conda | Optional, only for the conda route in section 1.5. Miniconda or Miniforge. | An alternative to pip. |

The five runtime dependencies (`numpy`, `pandas`, `scipy`, `matplotlib`, `scikit-learn`) and
the test dependency (`pytest`) are installed in section 1.4 or 1.5. You do not install them
by hand.

### Accounts and keys

None. The repository is self-contained and reads nothing from the network at run time.

## 1. Install

### 1.1 Install Python

Check first whether a usable Python is already present. Open a terminal and run:

```bash
python --version
```

Expected output, on the machine this manual was walked on:

```
Python 3.13.12
```

Any answer of the form `Python 3.10.x` or higher is sufficient. If the command reports
`Python 2.7.x`, try `python3 --version` instead and use `python3` in place of `python` for
every command in this manual. If the command is not found, install Python as follows.

**Windows.** Either download the 64-bit installer from <https://www.python.org/downloads/>
and tick *Add python.exe to PATH* on the first screen of the installer, or run in
PowerShell:

```powershell
winget install --id Python.Python.3.13 --source winget
```

Close and reopen the terminal afterwards so that the new `PATH` takes effect.

**macOS.** With Homebrew (<https://brew.sh>):

```bash
brew install python@3.13
```

**Ubuntu or Debian.**

```bash
sudo apt update
sudo apt install python3 python3-venv python3-pip
```

**Fedora.**

```bash
sudo dnf install python3 python3-pip
```

Verify in a new terminal:

```bash
python --version
```

Expected output: a line beginning `Python 3.1` with a minor version of 10 or higher.

### 1.2 Install Git

Check first:

```bash
git --version
```

Expected output, on the machine this manual was walked on:

```
git version 2.53.0.windows.2
```

On macOS and Linux the version string has no `.windows` suffix.

If Git is missing, install it:

- **Windows:** download from <https://git-scm.com/download/win>, or run
  `winget install --id Git.Git --source winget`.
- **macOS:** `brew install git`, or accept the Xcode command-line-tools prompt that appears
  the first time you run `git`.
- **Ubuntu or Debian:** `sudo apt install git`.
- **Fedora:** `sudo dnf install git`.

### 1.3 Clone the repository

Pick a directory with at least 1.5 GB free and run:

```bash
git clone https://github.com/pinarsyt/nlo-hrs-screening.git
cd nlo-hrs-screening
```

The clone transfers about 199 MB and takes a few minutes on a domestic connection. Git LFS
is not used, so no extra tool or extra fetch step is involved.

Confirm that the archive arrived complete:

```bash
python -c "from pathlib import Path; print(len(list(Path('data/raw').rglob('M*.out'))), 'archived outputs')"
```

Expected output:

```
240 archived outputs
```

If the number is lower than 240, the clone was partial or shallow. Re-clone without
`--depth` and without a sparse-checkout filter; two of the case studies and three of the
tests read every file in the archive.

Every remaining command in this manual is run from the repository root, that is, from the
directory that holds `master_nlo_workflow.py`. Confirm where you are:

```bash
python -c "import os; print(os.path.isfile('master_nlo_workflow.py'))"
```

Expected output:

```
True
```

### 1.4 Create the environment with pip (recommended)

This route installs the exact versions the deposited tables, statistics and figures were
produced with. `requirements.lock.txt` holds those versions.

**Windows, PowerShell:**

```powershell
python -m venv .venv
.venv\Scripts\Activate.ps1
python -m pip install --upgrade pip
python -m pip install -r requirements.lock.txt
```

**Windows, Command Prompt:** identical, except that the second line is
`.venv\Scripts\activate.bat`.

**Linux and macOS, bash or zsh:**

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install -r requirements.lock.txt
```

The install fetches 25 wheels, about 90 MB in total, and finishes in one to three minutes.
It needs about 400 MB of disk once unpacked. The last line of a successful install names
every package and version:

```
Successfully installed cloudpickle-3.1.3 colorama-0.4.6 contourpy-1.3.3 cycler-0.12.1
fonttools-4.63.0 iniconfig-2.3.1 joblib-1.6.0 kiwisolver-1.5.0 matplotlib-3.9.2
narwhals-2.30.0 numpy-2.1.1 packaging-25.0 pandas-2.2.3 pillow-12.3.0 pluggy-1.7.0
pygments-2.19.2 pyparsing-3.3.2 pytest-9.2.0 python-dateutil-2.9.0.post0 pytz-2026.2
scikit-learn-1.9.1 scipy-1.18.0 six-1.17.0 threadpoolctl-3.8.0 tzdata-2026.3
```

pip prints that list on one long line; it is wrapped here for readability.

> **Tip.** If PowerShell refuses to run `Activate.ps1` because of its script-execution
> policy, you do not need activation at all. Call the interpreter inside the environment
> directly: `.venv\Scripts\python.exe -m pip install -r requirements.lock.txt`, and then
> `.venv\Scripts\python.exe master_nlo_workflow.py` in place of
> `python master_nlo_workflow.py`. Every command in this manual works in that form. On
> Linux and macOS the equivalent is `.venv/bin/python`.

`requirements.txt` is an alternative to `requirements.lock.txt`. It lists the same five
runtime dependencies and `pytest` at their minimum versions rather than at the archived
ones, so pip resolves current releases:

```bash
python -m pip install -r requirements.txt
```

Use `requirements.txt` when you want the analysis to run under current libraries. Use
`requirements.lock.txt` when you want the committed numbers reproduced exactly; section 10
explains the one place where the difference is visible.

### 1.5 Create the environment with conda (alternative)

Use this route instead of section 1.4 if you prefer conda. It pins the interpreter to the
3.13 line and installs the same five runtime packages plus `pytest` from `conda-forge`, at
their minimum versions.

```bash
conda env create -f environment.yml
conda activate nlo-screening
```

Creating the environment takes two to five minutes and ends with:

```
# To activate this environment, use
#
#     $ conda activate nlo-screening
#
# To deactivate an active environment, use
#
#     $ conda deactivate
```

This route was walked on the machine named above and resolved to CPython 3.13.18 with
`numpy` 2.5.5, `pandas` 3.1.2, `scipy` 1.18.1, `matplotlib` 3.11.2, `scikit-learn` 1.9.1
and `pytest` 9.2.0. The full workflow in section 2 and the case studies in section 7 run to completion under
those versions.

To remove the environment later: `conda env remove -n nlo-screening`.

### 1.6 Verify the install

With the environment active, run:

```bash
python -c "import sys, numpy, pandas, scipy, matplotlib, sklearn, pytest; print(sys.version.split()[0]); print('numpy', numpy.__version__); print('pandas', pandas.__version__); print('scipy', scipy.__version__); print('matplotlib', matplotlib.__version__); print('scikit-learn', sklearn.__version__); print('pytest', pytest.__version__)"
```

Expected output on the pip route of section 1.4 with `requirements.lock.txt`:

```
3.13.12
numpy 2.1.1
pandas 2.2.3
scipy 1.18.0
matplotlib 3.9.2
scikit-learn 1.9.1
pytest 9.2.0
```

Then run the fast half of the test suite, which touches no file in `data/raw/` and takes
a few seconds:

```bash
python -m pytest -q -m "not slow"
```

Expected final line:

```
156 passed, 12 deselected in 4.61s
```

The elapsed time varies with the machine. The counts do not. Lines of `.` characters above
the summary are pytest's progress marks. Deprecation warnings from `matplotlib` and
`pyparsing` may appear between the progress marks and the summary; they are a property of
the pinned `matplotlib` and `pyparsing` pair and do not affect any result. Add `-W ignore`
to the command to silence them.

If this step passes, the installation is complete.

### 1.7 Optional: put the `nlo-screening` command on the path

The analysis runs without any installation of the package itself, through
`master_nlo_workflow.py` (section 2). Install the package only if you want the
`nlo-screening` command, or if you want to `import nlo_screening` from your own code.

```bash
python -m pip install -e .
```

Expected final line:

```
Successfully installed nlo-multidescriptor-screening-1.1.0
```

This writes a build-metadata directory, `src/nlo_multidescriptor_screening.egg-info/`, into
the checkout. It is a build artefact; deleting it does not affect anything.

Verify:

```bash
nlo-screening --help
```

Expected output:

```
usage: nlo-screening [-h] [--repo-root REPO_ROOT]

Reproduce the NLO multidescriptor screening analysis.

options:
  -h, --help            show this help message and exit
  --repo-root REPO_ROOT
                        Repository checkout holding data/raw (default: the
                        working directory)
```

Section 5 describes the command and its one option.

## 2. First run: the whole analysis in one command

Run:

```bash
python master_nlo_workflow.py
```

Expected output:

```
Reference level of theory: CAM-B3LYP/6-31+G(d,p)
Archived Gaussian outputs parsed: 240
Gaussian inputs written: 240
Processed tables written: 7
  data/processed/dynamic_SHG_1064nm_M1-M30.csv
  data/processed/frequency_check_M1-M30.csv
  data/processed/geometric_descriptors_M1-M30.csv
  data/processed/geometry_td_summary.csv
  data/processed/master_molecular_descriptors.csv
  data/processed/static_electronic_nlo.csv
  data/processed/td_dft_states_M1-M30.csv
Figures written: 16
Result tables written: 12
Output validation passed: True
HRS averaging cross-check passed: True
  closed form vs quadrature, largest relative difference: 1.63e-15
  input vs dipole orientation, largest relative difference: 4.60e-06
```

**Runtime.** 57 seconds on the machine named above with nothing else running; expect 50 to
90 seconds, and longer while another process competes for the disk. The step reads the
211 MB archive twice, once to parse it and once to hash it for the dataset fingerprint, and
writes about 18 MB. It is single-threaded, so more cores do not make it faster; a
solid-state disk does.

**What the two closing numbers mean.** The pipeline checks itself twice before it reports
success. `Output validation passed` means all 240 archived outputs terminated normally and
carried the section the parser reads from them. `HRS averaging cross-check passed` means
every hyper-Rayleigh quantity was computed twice, once in closed form and once by numerical
quadrature over the sphere, and the two agreed: `1.63e-15` is the largest relative
disagreement over all 150 molecule-and-response blocks, which is floating-point round-off.
The second figure, `4.60e-06`, compares the tensor Gaussian printed in the input
orientation with the tensor it printed in the dipole orientation; that floor is set by the
six-figure precision of the printed components, not by the arithmetic. Both final numbers
can vary in their last digits between library versions; the `True` verdicts do not.

**What the run overwrites.** Everything derived: the seven tables in `data/processed/`, the
240 Gaussian inputs and 30 geometry files under `inputs/`, both manifests, the 14 files in
`results/statistics/`, the 11 tables in `results/tables/` and the 64 figure files in
`results/figures/`, then the dataset fingerprint and the evidence pack of section 3.7.
Nothing in `data/raw/` is written to except that fingerprint. No value is carried forward from a
previous run; the pipeline reads the archive and rebuilds each artefact from scratch.

**Running it from another directory.** `master_nlo_workflow.py` locates the repository from
its own path, so this works from anywhere:

```bash
python /path/to/nlo-hrs-screening/master_nlo_workflow.py
```

## 3. Where every output lands

After the run in section 2, the checkout holds the following. Paths are relative to the
repository root.

### 3.1 Inputs the repository ships (read, never written)

| Path | Content |
|---|---|
| `data/raw/optimization/B3PW91_6-31G(d,p)/M1.out` … `M30.out` | Geometry optimizations, 30 files. |
| `data/raw/frequency/B3PW91_6-31G(d,p)/` | Harmonic frequency jobs, 30 files. |
| `data/raw/static/B3PW91_6-31G(d,p)/`, `.../CAM-B3LYP_6-31G(d,p)/`, `.../CAM-B3LYP_6-31+G(d,p)/`, `.../M06-2X_6-31G(d,p)/` | Static polarizability and hyperpolarizability at four levels of theory, 30 files each. |
| `data/raw/td_dft/CAM-B3LYP_6-31+G(d,p)/` | TD-DFT, ten singlet states per molecule, 30 files. |
| `data/raw/dynamic_shg/1064nm/` | Frequency-dependent SHG at a 1064 nm fundamental, 30 files. |
| `data/raw/file_manifest.csv` | One row per archived output: molecule, stage, method, functional, basis set, path, the route the job ran, and whether it terminated normally. Rewritten by every run from the archive itself. |
| `src/nlo_screening/data/molecule_families.csv` | The family label of each molecule. |

240 outputs in total: 30 molecules across eight stage-and-level combinations.

### 3.2 Processed tables, `data/processed/`

| File | Rows | Content |
|---|---|---|
| `master_molecular_descriptors.csv` | 30 | The single analysis table, 83 columns: one row per molecule, one column set per static level of theory, plus the reference-level columns used for ranking. |
| `static_electronic_nlo.csv` | 120 | Frontier orbitals, dipole, polarizability and static hyperpolarizability: one row per molecule and static level of theory. |
| `td_dft_states_M1-M30.csv` | 300 | All ten calculated singlet states per molecule. |
| `geometric_descriptors_M1-M30.csv` | 30 | Orientation-independent shape descriptors from the converged geometry. |
| `geometry_td_summary.csv` | 30 | The same descriptors joined to the TD-DFT summary. |
| `dynamic_SHG_1064nm_M1-M30.csv` | 30 | Full-precision SHG results at the 1064 nm fundamental, with the HRS amplitude, depolarization ratio and Kleinman asymmetry of that tensor. |
| `frequency_check_M1-M30.csv` | 30 | Mode count, imaginary-mode count, lowest and highest harmonic frequency per molecule. |

A per-column description of every one of these tables is in `docs/DATA_DICTIONARY.md`.

### 3.3 Statistics, `results/statistics/`

Fifteen files. `statistics_summary.json` is the one to open first: it carries the reference
level of theory, the family comparison, the partial-rank analysis, the variance explained by
the first two principal components, the rank correlations between the response measures, and
the ridge diagnostics. The fourteen CSV files beside it hold the full matrices:
`spearman_rho.csv` and `spearman_pvalues.csv` (descriptor matrix),
`static_beta_cross_method_rho.csv` and `static_HRS_cross_method_rho.csv` with their p-value
counterparts (agreement across the four levels of theory, two files each),
`descriptor_response_spearman.csv` (pooled and family-resolved associations),
`response_pair_spearman.csv`, `family_response_medians.csv`, `family_pairwise_tests.csv`,
`static_HRS_cross_method_ranks.csv`, `pca_scores.csv`, `pca_loadings.csv`, and
`spearman_bootstrap_ci.csv`, the 95 % BCa bootstrap interval of every response-pair rho and
of the orbital-gap and permanent-dipole associations, pooled and per family.

### 3.4 Ranked and diagnostic tables, `results/tables/`

| File | Content |
|---|---|
| `static_beta_ranking.csv` | The library ordered by the static vector contraction, descending. |
| `static_HRS_ranking.csv` | Ordered by the static HRS amplitude. |
| `SHG_1064_ranking.csv`, `HRS_1064_ranking.csv` | The same two orderings at the 1064 nm fundamental. |
| `Fdisp_1064_ranking.csv`, `F_HRS_1064_ranking.csv` | Ordered by the dispersion enhancement of each measure. |
| `vector_versus_HRS_ranking.csv` | The two measures side by side with the per-molecule rank shift. Read this one to see where the choice of response measure changes a shortlist. |
| `cross_method_static_HRS.csv` | Static HRS amplitude and depolarization ratio at every archived level of theory. |
| `frequency_no_imag_lowest.csv` | Imaginary-mode count and lowest harmonic frequency per molecule. |
| `raw_output_validation.csv` | One row per archived output: normal termination, required section found, pass or fail, and a detail column. 240 rows. |
| `hrs_averaging_validation.csv` | One row per molecule and response block: the HRS amplitude, the depolarization ratio, the Kleinman asymmetry, and the three independent agreement checks. 150 rows. |
| `static_tensor_irreducible_parts.csv` | One row per molecule and static level: the norms of the dipolar (J = 1) and octupolar (J = 3) parts of the static tensor, their ratio, the dipolar fraction, and the check that the two norms alone rebuild the HRS amplitude and ratio. 120 rows. |

### 3.5 Figures, `results/figures/`

Sixteen figures, each written four times: a 600 dpi PNG in `results/figures/`, an
LZW-compressed TIFF in `results/figures/tiff_600dpi/`, and editable vector versions in
`results/figures/pdf_vector/` and `results/figures/svg_vector/`. 64 files in total.

| Stem | What it plots |
|---|---|
| `main_geometry_map` | Maximum heavy-atom distance against global plane RMSD. |
| `main_extension_alpha` | Maximum heavy-atom distance against mean polarizability. |
| `main_extension_gap` | Maximum heavy-atom distance against the HOMO–LUMO gap. |
| `main_gap_beta` | HOMO–LUMO gap against the static vector response, on a log scale. |
| `main_mu_beta` | Dipole moment against the static vector response, in two panels; the second expands the crowded low-dipole corner. |
| `main_family_boxplot` | The response distribution of each of the three families, with every molecule drawn as a point. |
| `main_correlation_heatmap` | Spearman matrix over the descriptor set, coefficient printed in every cell. |
| `main_static_beta_cross_method` | Rank agreement of the static response across the four levels of theory. |
| `main_static_vector_functional_comparison` | The static vector magnitude at the reference level against the other three levels. |
| `main_rank_vector_vs_hrs` | Vector rank against HRS rank, in the static limit and at 1064 nm. |
| `main_hrs_amplitude_vs_depolarization` | HRS amplitude against depolarization ratio, with the dense near-1.5 cluster expanded. |
| `main_frequency_enhancement` | Enhancement of both measures at the 1064 nm fundamental. |
| `dynamic_static_vs_1064` | The static response against the response at 1064 nm. |
| `si_pca` | The first two principal components of the descriptor set. |
| `si_plane_rmsd_beta` | Global plane RMSD against the static vector response. |
| `si_thickness_mu` | Principal-axis thickness against the dipole moment, in two panels. |

Every scatter plot uses one fixed marker size, so point area never encodes a second
variable, and molecule labels are placed by the algorithm in
`src/nlo_screening/labeling.py` rather than by hand.

### 3.6 Regenerated Gaussian inputs, `inputs/`

See section 8.

### 3.7 Provenance artefacts

Three files record where the numbers came from. The run writes the first two; the third is
written by hand and committed.

| Path | Content |
|---|---|
| `data/raw/dataset_fingerprint.json` | SHA-256 of each of the 240 deposited outputs and of each of the seven processed tables, with one envelope hash per block. The envelope is the hash of the block's `sha256sum`-style listing sorted by path, so `sha256sum <the files of a block in that order> \| sha256sum` reproduces it. Committed, and checked against the tree by `tests/test_provenance.py`. |
| `results/evidence_pack.json` | The signature of one run: package version, the commit of the checkout when git is available, the SHA-256 of `requirements.lock.txt`, the interpreter and platform, both fingerprint envelopes, the UTC start and finish of the run, the seed position, and eighteen headline numbers, each with the file and the column or key it was read from. Not committed, because its run block cannot be stated truthfully by a file inside the commit; any run rewrites it. |
| `docs/decision_log.jsonl` | One JSON object per line: date, category, choice, rationale, alternatives considered. The analysis choices a reviewer could question, from the reference level of theory to the two molecules whose convergence criterion was recorded rather than rerun. |

Open the evidence pack first when you want to check a number you read elsewhere: every
claim in it names the file and the column or key the value was read from, so the number in
the pack and the number in the table cannot disagree.

The fingerprint is the one file a run writes under `data/raw/`; the deposited outputs
themselves are only ever read.

## 4. Running the stages separately

The single command in section 2 runs the extraction, the input regeneration, the statistics
and the figures in one pass. Each of those stages is also available on its own, which is
useful when you change one part of the analysis and do not want to re-read the whole
archive. Run them from the repository root.

The stages are not independent. `01` must run before `02` and `03`, because those two read
the master table it writes. `05` reads only the archive, and `04` reads only the directory
of XYZ files you name, so both can run at any time.

### 4.1 Rebuild the processed tables

```bash
python scripts/01_extract_processed_data.py
```

Expected output:

```
data/processed/static_electronic_nlo.csv: 120 rows, 21 columns
data/processed/td_dft_states_M1-M30.csv: 300 rows, 8 columns
data/processed/geometry_td_summary.csv: 30 rows, 18 columns
data/processed/geometric_descriptors_M1-M30.csv: 30 rows, 12 columns
data/processed/dynamic_SHG_1064nm_M1-M30.csv: 30 rows, 15 columns
data/processed/frequency_check_M1-M30.csv: 30 rows, 9 columns
data/processed/master_molecular_descriptors.csv: 30 rows, 83 columns
240 archived outputs checked; all passed: True
```

Runtime: 9 seconds. This is the stage that reads all 211 MB of the archive.

### 4.2 Recompute the statistics

```bash
python scripts/02_run_statistics.py
```

Expected output:

```
Statistics written to results/statistics
```

Runtime: 3 seconds.

### 4.3 Redraw the figures

```bash
python scripts/03_make_figures.py
```

The script prints the absolute path of each of the 16 PNG files as it writes them; the three
other formats are written beside each one. The last six lines on the walk machine were:

```
...\results\figures\si_thickness_mu.png
...\results\figures\dynamic_static_vs_1064.png
...\results\figures\main_rank_vector_vs_hrs.png
...\results\figures\main_hrs_amplitude_vs_depolarization.png
...\results\figures\main_frequency_enhancement.png
...\results\figures\main_static_vector_functional_comparison.png
```

The paths are printed in full; they are shortened here. Runtime: 44 seconds, which is most
of the cost of the whole pipeline. The drawing is single-threaded.

### 4.4 Recompute the geometry descriptors from XYZ files

This stage is the only one that takes an argument. It recomputes the shape descriptors
directly from a directory of XYZ files, which is the route to follow if you want the same
descriptors for geometries of your own.

```bash
python scripts/04_geometry_from_xyz.py inputs/geometries/optimized_xyz
```

Expected output: the absolute path of the table it wrote, by default
`results/tables/geometric_descriptors_from_xyz.csv`.

```
...\results\tables\geometric_descriptors_from_xyz.csv
```

Runtime: under one second. The directory must contain files named `M1.xyz` through
`M30.xyz`, or the script stops with `No M*.xyz files found in <directory>`. Write the table
elsewhere with `--output`:

```bash
python scripts/04_geometry_from_xyz.py inputs/geometries/optimized_xyz --output my_descriptors.csv
```

Its help text:

```
usage: 04_geometry_from_xyz.py [-h] [--output OUTPUT] xyz_dir

Recompute the geometry descriptors straight from a directory of optimized XYZ
files.

positional arguments:
  xyz_dir          Directory containing M1.xyz ... M30.xyz

options:
  -h, --help       show this help message and exit
  --output OUTPUT
```

The header and the first row of the result read:

```
Molecule,max_distance_A,pca_length_A,pca_width_A,thickness_A,plane_RMSD_A,Rg_A,length_width_ratio
M1,13.572376661387128,13.545698405835427,12.493580596349652,1.2841012129659461,0.34760146204158227,5.163872496210797,1.0842126723697754
```

This table is a side product. The descriptors the analysis uses come from the archive
directly, through section 4.1.

### 4.5 Rebuild the Gaussian inputs and the manifests

```bash
python scripts/05_regenerate_inputs.py
```

Expected output:

```
30 optimized geometries written
240 Gaussian inputs written to inputs/gaussian
240 archived outputs indexed in data/raw/file_manifest.csv
```

Runtime: 6 seconds. Section 8 describes what it produces.

### 4.6 Every pipeline stage in one process

```bash
python scripts/run_all.py
```

Expected output:

```
Archived Gaussian outputs parsed: 240
Gaussian inputs written: 240
Processed tables written: 7
Figures written: 16
Result tables written: 12
Output validation passed: True
```

Runtime: 54 seconds. This runs the same pipeline as `master_nlo_workflow.py` and reports
fewer diagnostic lines. Use `master_nlo_workflow.py` unless you have a reason to prefer
this one.

## 5. The command-line interface

Section 1.7 installs the `nlo-screening` command. It runs the same pipeline as
`master_nlo_workflow.py` and prints a shorter report.

```bash
nlo-screening --repo-root .
```

Expected output:

```
Reference level of theory: CAM-B3LYP/6-31+G(d,p)
Parsed 240 archived Gaussian outputs
Wrote 240 Gaussian inputs
Wrote 7 processed tables
Generated 16 figures and 11 tables
Validation passed: True
HRS averaging cross-check passed: True
```

Runtime: 53 seconds.

The command has one option.

| Option | Default | Meaning |
|---|---|---|
| `--repo-root PATH` | The current working directory | The checkout that holds `data/raw/`. Outputs are written under this path, not under the installed package. |
| `-h`, `--help` | | Print the usage text in section 1.7 and exit. |

The default is the working directory because the repository is the data: an installed copy
of the package sits in `site-packages` and carries no archive to read. Give `--repo-root`
whenever you run the command from somewhere other than a checkout:

```bash
nlo-screening --repo-root /path/to/nlo-hrs-screening
```

Section 10.2 shows what happens if you forget.

The package is also importable. After the install in section 1.7:

```bash
python -c "from nlo_screening.pipeline import run_pipeline; print(run_pipeline('.')['validation_passed'])"
```

Expected output: `True`, after about one minute. `run_pipeline` returns a dictionary with
the counts, the two verdicts, the two agreement figures, and the list of files written.

## 6. Tests

The suite has 142 tests. Twelve of them carry the `slow` marker: four re-read the whole
archive and eight execute a case study.

### 6.1 Smoke mode

```bash
python -m pytest -q -m "not slow"
```

Expected final line:

```
156 passed, 12 deselected in 4.61s
```

These 156 tests need no file from `data/raw/`. Run this first after any change; it takes
a few seconds.

### 6.2 The whole suite

```bash
python -m pytest -q
```

Expected final line:

```
168 passed in 76.13s (0:01:16)
```

Runtime: one to three minutes, depending on the disk and on whether the archive is already
in the operating system's file cache.

### 6.3 Only the case-study tests

```bash
python -m pytest -q -m slow tests/test_case_studies.py
```

Expected final line:

```
8 passed, 2 deselected in 117.33s (0:01:57)
```

These eight tests run the same eight studies as section 7, each in its own process.

### 6.4 One test file, or one test

```bash
python -m pytest -q tests/test_hyper_rayleigh.py
python -m pytest -q "tests/test_geometry.py::test_a_planar_square_has_zero_thickness_and_zero_plane_rmsd"
```

The eight test files are `test_gaussian_parser.py`, `test_geometry.py`,
`test_hyper_rayleigh.py`, `test_inputs.py`, `test_master_table.py`, `test_reproduction.py`,
`test_statistics.py` and `test_case_studies.py`. Add `-v` to any of these commands to see
one line per test instead of one dot.

Run pytest from the repository root. Its configuration lives in `pyproject.toml` and puts
`src/` on the import path, so the tests find the package whether or not you installed it.

## 7. Case studies

The eight directories under `case_studies/` each measure one or more of the claims this
repository makes. Each study writes a plain-text report, compares it with a reference
committed beside it, and ends in assertions that state the condition under which its claim
would be false. `case_studies/CLAIMS.md` maps every claim to the study that measures it, in
both directions.

### 7.1 Run all eight

```bash
python scripts/run_case_studies.py
```

Each study prints its own report; the runner frames each one and times it. With the reports
themselves removed, the frame of the run on the walk machine was:

```
=== 01_raw_output_parse_and_termination
--- 01_raw_output_parse_and_termination: passed in 4.8 s
=== 02_hyper_rayleigh_averaging_routes
--- 02_hyper_rayleigh_averaging_routes: passed in 1.6 s
=== 03_vector_versus_hrs_ranking
--- 03_vector_versus_hrs_ranking: passed in 4.4 s
=== 04_cross_functional_rank_persistence
--- 04_cross_functional_rank_persistence: passed in 4.2 s
=== 05_frequency_dispersion_at_1064_nm
--- 05_frequency_dispersion_at_1064_nm: passed in 4.0 s
=== 06_figure_output_formats
--- 06_figure_output_formats: passed in 41.4 s
=== 07_input_and_geometry_provenance
--- 07_input_and_geometry_provenance: passed in 5.6 s
=== 08_exploratory_descriptor_diagnostics
--- 08_exploratory_descriptor_diagnostics: passed in 3.1 s

8 of 8 case studies passed
```

Total runtime: 69 seconds. Study 06 is two thirds of it because it redraws every figure
into a temporary directory. The command exits with status 1 if any study fails, and names
the failures in the closing lines.

### 7.2 Run one study

```bash
python case_studies/03_vector_versus_hrs_ranking/run.py
```

The study prints its report and closes with:

```
observed_output.txt matches the committed expected_output.txt.
```

Runtime: 4 seconds.

### 7.3 What each study measures

| Study | Measures | Runtime |
|---|---|---|
| `01_raw_output_parse_and_termination` | The parse of all 240 deposited outputs, the archive size, and the harmonic-frequency census. | 5 s |
| `02_hyper_rayleigh_averaging_routes` | The hyper-Rayleigh observables by independent routes, the departure from Kleinman symmetry, and three analytic limits of the same contraction. | 2 s |
| `03_vector_versus_hrs_ranking` | The rank disagreement between the two response measures, and the shortlist overlap. | 4 s |
| `04_cross_functional_rank_persistence` | The magnitude spread and the rank agreement of the static response across four levels of theory. | 4 s |
| `05_frequency_dispersion_at_1064_nm` | The enhancement of both measures at the 1064 nm fundamental. | 4 s |
| `06_figure_output_formats` | The files written per figure, their resolution and compression, and the marker size of every scatter call. | 41 s |
| `07_input_and_geometry_provenance` | Each regenerated input against the output it came from, the routes the archive ran, and the geometry the property jobs started from. | 6 s |
| `08_exploratory_descriptor_diagnostics` | The leave-one-out ridge error and the family-resolved rank associations. | 3 s |

### 7.4 How to read a study

Each directory holds six files.

| File | Read it for |
|---|---|
| `README.md` | What the study measures and which claims it validates. |
| `objective.md` | The claim under test, the falsification condition, the expectation held before the run, and the finding. Two studies contradicted the expectation they were written to confirm; `objective.md` records both. |
| `interpretation.md` | What the measured result does and does not establish. |
| `run.py` | The study itself. Its closing assertions are the falsification condition in executable form. |
| `expected_output.txt` | The committed report, with LF line endings. |
| `runtime.txt` | The machine, the environment, the wall-clock time, and a reproducibility assessment. |

Every run also writes `observed_output.txt` beside `run.py` and compares it with
`expected_output.txt` byte for byte, naming the first differing line when they disagree.
`observed_output.txt` is a build artefact and is not committed.

Start with study 03 if you want one number that shows why the repository reports two
response measures rather than one. Its report records that no molecule is common to the two
static top-three shortlists, and that the largest rank shift between the measures is 14
places, for M22.

## 8. Gaussian inputs and the cluster templates

### 8.1 What the input tree is

`inputs/gaussian/` holds 240 Gaussian input files, one per archived output. They are not
retyped: Gaussian echoes the Link 0 directives, the route section, the title card, the
charge state and the input geometry of every job, so `scripts/05_regenerate_inputs.py`
recovers each input from the output it produced. The tree mirrors `data/raw/`, with a
path-safe method slug in place of the basis-set notation:

```
inputs/gaussian/optimization/B3PW91_6-31Gdp/M1.gjf
inputs/gaussian/frequency/B3PW91_6-31Gdp/M1.gjf
inputs/gaussian/static/B3PW91_6-31Gdp/M1.gjf
inputs/gaussian/static/CAM-B3LYP_6-31Gdp/M1.gjf
inputs/gaussian/static/CAM-B3LYP_6-31plusGdp/M1.gjf
inputs/gaussian/static/M06-2X_6-31Gdp/M1.gjf
inputs/gaussian/td_dft/CAM-B3LYP_6-31plusGdp/M1.gjf
inputs/gaussian/dynamic_shg/1064nm/CAM-B3LYP_6-31plusGdp/M1.gjf
```

Thirty files per directory. `inputs/input_manifest.csv` records, for each one, the stage, the
level of theory, the route written, the archived output it was recovered from, and a
provenance note. Two deviations are recorded there and in `inputs/README.md`: the
`geom=connectivity` keyword is dropped from the optimization inputs because the bond-order
block it reads is not echoed in the output, and four molecules ran a convergence or SCF
setting of their own, which their own inputs carry.

`inputs/geometries/optimized_xyz/M1.xyz` … `M30.xyz` carry the converged structure of the
frequency stage, which is the structure the static, TD-DFT and SHG jobs were run on.

Regenerate all of it with the command in section 4.5. Inspect one input without running
anything:

```bash
python -c "print(open('inputs/gaussian/dynamic_shg/1064nm/CAM-B3LYP_6-31plusGdp/M1.gjf', encoding='utf-8').read()[:400])"
```

The first four lines are the checkpoint name, the processor and memory directives, and the
route:

```
%chk=M01_CAM_631pGdp_1064.chk
%nprocshared=56
%mem=80GB
#p CAM-B3LYP/6-31+G(d,p) Polar=DCSHG CPHF=RdFreq Int=UltraFine SCF=(Tight,XQC,MaxCycle=512) NoSymm
```

The dynamic SHG inputs end with the fundamental frequency that `CPHF=RdFreq` reads,
`0.0428226997` a.u., which is 45.56335252 / 1064.

### 8.2 The cluster templates

`inputs/slurm_templates/` holds two shell scripts. They exist so that the archived
calculations can be repeated on a cluster that has Gaussian 16. **Nothing in this manual
requires you to run them.** The analysis in sections 2 to 7 reads the outputs that are
already committed.

`gaussian_single_job.slurm` submits one input. It requests one node, one task, 24 cores,
24 GB and a 24-hour limit, loads a Gaussian module, and runs `g16`:

```bash
sbatch inputs/slurm_templates/gaussian_single_job.slurm inputs/gaussian/static/CAM-B3LYP_6-31plusGdp/M1.gjf
```

`submit_all_inputs.sh` walks every stage in dependency order (optimization, frequency,
static, TD-DFT, dynamic SHG) and submits each input through the single-job template:

```bash
bash inputs/slurm_templates/submit_all_inputs.sh
```

Both scripts need adapting before they will run anywhere: the `module load gaussian/g16`
line names a module that is specific to one cluster, and the core, memory and time requests
are specific to one site's queue policy. Gaussian 16 is commercial software with a separate
licence; this repository does not ship it and does not call it.

To run one input outside a queue system, on a machine that has Gaussian on its path:

```bash
g16 < inputs/gaussian/dynamic_shg/1064nm/CAM-B3LYP_6-31plusGdp/M1.gjf > M1.out
```

## 9. Reading the main results

This section is a short orientation, not a discussion of the chemistry.

### 9.1 The two response measures

The repository reports the first hyperpolarizability in two ways, and they do not order the
library the same way.

- **The vector contraction**, `beta_static_au` and `beta_SHG_1064_au`, is the norm of the
  vector Gaussian prints. Gaussian reports `beta_i = sum_j (beta_ijj + beta_jij + beta_jji)`,
  which is three times the conventional static trace contraction. That convention is kept
  throughout the repository, so a comparison with a value from elsewhere has to account for
  the factor of three.
- **The HRS amplitude**, `beta_HRS_au` and `beta_HRS_1064_au`, is
  `sqrt(<beta_ZZZ squared> + <beta_XZZ squared>)`, built from isotropic orientational
  averages of the full Cartesian tensor. `depolarization_ratio` is
  `<beta_ZZZ squared> / <beta_XZZ squared>`.

Open `results/tables/vector_versus_HRS_ranking.csv` to see both, side by side, with the
per-molecule `static_rank_shift` and `dynamic_rank_shift` columns. A positive shift marks a
molecule that the HRS amplitude places lower than the vector contraction does.

### 9.2 Dispersion at 1064 nm

`Fdisp_1064` is `beta_SHG_1064_au / beta_static_au` and `F_HRS_1064` is
`beta_HRS_1064_au / beta_HRS_au`. Both divide a dynamic response by a static response
computed at the same functional and basis set, CAM-B3LYP/6-31+G(d,p), which is the level the
TD-DFT and SHG jobs were run at. Ranked versions are in
`results/tables/Fdisp_1064_ranking.csv` and `results/tables/F_HRS_1064_ranking.csv`; the
figure is `main_frequency_enhancement`.

### 9.3 Level of theory

The static response was computed at four levels. The absolute values depend on the level;
the ordering largely does not. `results/statistics/static_beta_cross_method_rho.csv` holds
the pairwise Spearman coefficients, and `main_static_beta_cross_method` draws them. In the
run reported in section 2 the smallest of those six coefficients is 0.9635, between
CAM-B3LYP/6-31+G(d,p) and M06-2X/6-31G(d,p). Read those two artefacts before you quote an
absolute hyperpolarizability from any single level.

### 9.4 Statistics to treat as exploratory

`results/statistics/descriptor_response_spearman.csv` reports descriptor-to-response rank
correlations for the pooled library and within each family of ten. The p values are
unadjusted and no correction is applied across the rows. Ten molecules cannot separate a
monotone association from rank noise at useful power, so the family-resolved coefficients
are there to show that the pooled trend is not uniform, not to establish a within-family
rule. The ridge model in `statistics_summary.json` is a diagnostic of the same kind: it
reports a leave-one-out error over 30 molecules, not a predictor for new ones.

### 9.5 Self-checks to read before the numbers

- `results/tables/raw_output_validation.csv`: 240 rows, one per archived output. The `pass`
  column is the per-file verdict the pipeline aggregates into `Output validation passed`.
- `results/tables/hrs_averaging_validation.csv`: 150 rows. The three agreement columns are
  the closed-form-against-quadrature check, the input-orientation-against-dipole-orientation
  check, and the recovery of Gaussian's own printed vector from the component rows.
- `data/processed/frequency_check_M1-M30.csv`: no molecule in the library has an imaginary
  harmonic frequency.

## 10. Troubleshooting

Ordered by how often each one occurs on a first walk.

### 10.1 `ModuleNotFoundError: No module named 'pandas'`

```
  File "...\src\nlo_screening\pipeline.py", line 12, in <module>
    import pandas as pd
ModuleNotFoundError: No module named 'pandas'
```

**Cause.** The dependencies are not installed, or they are installed in a different
environment from the interpreter that is running. The usual trigger is an activation that
did not take effect, or a new terminal in which the virtual environment is not active.

**Fix.** Repeat section 1.4 in the current terminal, then run `python -m pip list` and
confirm that `pandas`, `numpy`, `scipy`, `matplotlib` and `scikit-learn` appear. Calling the
environment's interpreter by its full path, `.venv\Scripts\python.exe` on Windows or
`.venv/bin/python` elsewhere, removes the activation question entirely.

### 10.2 `FileNotFoundError` naming a file under `data\raw`

```
FileNotFoundError: [Errno 2] No such file or directory:
'C:\\some\\other\\directory\\data\\raw\\static\\B3PW91_6-31G(d,p)\\M1.out'
```

**Cause.** The `nlo-screening` command defaults to the working directory, and the working
directory is not a checkout. The path in the message tells you where the command looked.

**Fix.** Either `cd` into the checkout, or name it:
`nlo-screening --repo-root /path/to/nlo-hrs-screening`. `master_nlo_workflow.py`
does not have this failure mode; it locates the repository from its own path.

### 10.3 The archive is short of 240 files

**Symptom.** The check in section 1.3 reports fewer than 240 outputs, or
`01_extract_processed_data.py` stops with a `FileNotFoundError` naming a file inside the
checkout.

**Cause.** A shallow clone (`--depth 1`), a sparse checkout, a partial-clone filter, or an
interrupted clone.

**Fix.** Clone again with no `--depth` and no filter, and let it finish. The archive is
202 MB in the working tree; a complete clone also carries about 199 MB in `.git`.

### 10.4 PowerShell refuses to run the activation script

**Symptom.** `.venv\Scripts\Activate.ps1` reports that running scripts is disabled on this
system.

**Cause.** Windows PowerShell's script-execution policy.

**Fix.** Use the environment's interpreter directly and skip activation:
`.venv\Scripts\python.exe -m pip install -r requirements.lock.txt`, then
`.venv\Scripts\python.exe master_nlo_workflow.py`. Every command in this manual works in
that form. The Command Prompt variant, `.venv\Scripts\activate.bat`, is also unaffected by
the PowerShell policy.

### 10.5 Deprecation warnings during pytest

**Symptom.** Lines such as
`PyparsingDeprecationWarning: 'resetCache' deprecated - use 'reset_cache'`, attributed to
`matplotlib\_fontconfig_pattern.py`, appear between the progress marks and the summary.

**Cause.** The `matplotlib` and `pyparsing` versions pinned in `requirements.lock.txt`
together produce these warnings.

**Fix.** None needed; the summary line is the verdict. Add `-W ignore` to the pytest command
to suppress them.

### 10.6 `pytest` collects no tests

**Symptom.** `no tests ran`.

**Cause.** pytest was started outside the repository root, so it did not find the
configuration in `pyproject.toml` that names `tests` as the test path.

**Fix.** `cd` into the repository root and run the command again.

### 10.7 The run is much slower than the times in this manual

**Cause.** The first run on a cold file cache reads 211 MB from disk; a mechanical disk, a
network drive, or an on-access virus scanner each add to that. The figure stage is
single-threaded and sensitive to processor clock throttling on laptops.

**Fix.** Run the command a second time and compare; a warm cache usually removes most of the
difference. If the checkout is on a network drive or in a synchronised folder, move it to a
local disk. Expect 50 to 90 seconds for the whole pipeline on a current laptop with a
solid-state disk.

### 10.8 A figure file is missing or truncated

**Cause.** A previous run was interrupted while writing, or another process held the file
open. Image viewers on Windows can hold a lock on a PNG or TIFF being displayed.

**Fix.** Close any program that has the file open and run `python scripts/03_make_figures.py`
again. The stage rewrites all 64 files every time, so a partial state repairs itself.

## 11. Where to go next

- `docs/DATA_DICTIONARY.md`: a per-column description of every table in `data/processed/`,
  plus the method slugs and the response-measure conventions.
- `docs/REPRODUCIBILITY_NOTES.md`: thirteen numbered notes on what is deterministic, what is
  level-dependent, which statistics are exploratory, and which measured figures support each
  statement.
- `case_studies/CLAIMS.md`: every claim the repository makes, with the study that measures
  it.
- `inputs/README.md`: the input-reconstruction procedure, the recorded deviations, and the
  per-molecule route position.
- `src/nlo_screening/`: the Gaussian parsers (`gaussian.py`), the extraction layer
  (`extract.py`), the geometry descriptors (`geometry.py`), the hyper-Rayleigh averaging
  (`hyper_rayleigh.py`), the statistics (`statistics.py`), the label placement
  (`labeling.py`), the figures (`figures.py`), the level definitions (`levels.py`), the
  input regeneration (`inputs.py`) and the pipeline (`pipeline.py`).
- To report a problem or ask a question, open an issue on the repository page,
  <https://github.com/pinarsyt/nlo-hrs-screening>.

## Licences

- Source code: GNU General Public License v3.0 only. The full text is in `LICENSE`.
- Deposited processed data: Creative Commons Attribution 4.0 International, as recorded in
  `LICENSE-DATA` (<https://creativecommons.org/licenses/by/4.0/>).
- Gaussian 16 is commercial software and is not distributed with this repository. The
  archived outputs under `data/raw/` are data produced with it, not the program.
