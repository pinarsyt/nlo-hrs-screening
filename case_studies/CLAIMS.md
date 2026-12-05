# Claim inventory

Every claim the repository makes in `README.md`, `docs/REPRODUCIBILITY_NOTES.md`,
`docs/DATA_DICTIONARY.md` and `inputs/README.md`, with the case study that measures it.
The mapping is complete in both directions: no claim below is without a study, and no
study in `case_studies/` measures something the repository does not claim.

Fourteen claims are mapped onto eight studies. There are fewer studies than claims
because three studies each cover more than one claim, as the table records.

Five further claims concern the provenance artefacts or a mathematical identity rather than a
result of the study. They are measured by the test suite rather than by a case study, and are listed in their own
section below.

## Claims

| ID | Claim | Stated in | Study |
|---|---|---|---|
| C1 | Every number and figure is derived from the deposited Gaussian outputs; one run re-parses all 240 and rebuilds every processed table, Gaussian input and manifest, so no processed value is carried forward between runs. | `README.md`, `docs/REPRODUCIBILITY_NOTES.md` 1-2 | 01 |
| C2 | All 240 archived outputs terminate normally and carry the section the pipeline reads from them; no molecule has an imaginary harmonic frequency and the lowest mode in the library is 0.43 cm-1. | `README.md`, `docs/REPRODUCIBILITY_NOTES.md` 1, 6 | 01 |
| C3 | The archive is 30 molecules across eight stage-and-level combinations, 240 outputs, indexed by `data/raw/file_manifest.csv`. | `README.md` | 01, 07 |
| C4 | The hyper-Rayleigh amplitude and depolarization ratio are built from the full Cartesian tensor; the closed-form orientational average agrees with a product quadrature, the input-orientation and dipole-orientation tensors agree, and Gaussian's printed vector is recovered from the component rows. | `README.md`, `docs/REPRODUCIBILITY_NOTES.md` 9-10 | 02 |
| C5 | Full Kleinman symmetry is not imposed on the 1064 nm tensor; the measured departure reaches 2.1 per cent of the tensor norm. | `README.md`, `docs/REPRODUCIBILITY_NOTES.md` 9 | 02 |
| C6 | The vector contraction and the hyper-Rayleigh amplitude do not order the library the same way, so the choice of response measure changes which candidates reach a shortlist. | `README.md` | 03 |
| C7 | The static ranking survives the change of functional and basis set, every pairwise Spearman coefficient being at least 0.96, while the absolute values are level-dependent by a median factor of 1.8 and by two orders of magnitude for a near-vanishing response. | `docs/REPRODUCIBILITY_NOTES.md` 4 | 04 |
| C8 | `Fdisp_1064` and `F_HRS_1064` divide a dynamic by a static response computed at the same functional and basis set, at a 1064 nm fundamental. | `README.md`, `docs/REPRODUCIBILITY_NOTES.md` 3 | 05 |
| C9 | Scatter plots use a single marker size so that point area never encodes a second variable; molecule labels are positioned by a fixed algorithm; each figure is written as a 600 dpi PNG and an LZW-compressed TIFF alongside editable PDF and SVG versions. | `README.md`, `docs/REPRODUCIBILITY_NOTES.md` 8 | 06 |
| C10 | Every Gaussian input is reconstructed from the output it produced rather than retyped, with the recorded deviations, and the SHG inputs carry the read-in fundamental frequency 0.0428226997 a.u. | `inputs/README.md`, `README.md` | 07 |
| C11 | The geometric descriptors come from the converged structure of the frequency stage, which is the structure the property jobs were run on; the preceding plain optimization gives a global plane RMSD differing by up to 0.23 angstrom, so the two are not interchangeable. | `docs/REPRODUCIBILITY_NOTES.md` 5, `inputs/README.md` | 07 |
| C12 | `beta_static_au` is the norm of the vector Gaussian prints, which reports `beta_i = sum_j (beta_ijj + beta_jij + beta_jji)` and is therefore three times the conventional static trace contraction. | `README.md` | 02 |
| C13 | The reported ridge diagnostics are what this implementation produces: leave-one-out MAE 0.52166 log10 units, Q2 0.59888, predicted R2 0.59989. | `docs/REPRODUCIBILITY_NOTES.md` 7 | 08 |
| C14 | The descriptor-response rank correlations are exploratory and unadjusted, and the pooled trend is not uniform across the three families of ten. | `docs/REPRODUCIBILITY_NOTES.md` 11 | 08 |

## Studies

| Study | Measures | Claims |
|---|---|---|
| `01_raw_output_parse_and_termination` | Completeness of the parse over the whole archive, and the harmonic-frequency census. | C1, C2, C3 |
| `02_hyper_rayleigh_averaging_routes` | Agreement of the hyper-Rayleigh observables across independent routes, and the departure from Kleinman symmetry. | C4, C5, C12 |
| `03_vector_versus_hrs_ranking` | Rank agreement and shortlist overlap between the two response measures. | C6 |
| `04_cross_functional_rank_persistence` | Magnitude spread and rank agreement of the static response across four levels of theory. | C7 |
| `05_frequency_dispersion_at_1064_nm` | Enhancement factors of both measures at the fundamental, and the rank agreement they leave behind. | C8 |
| `06_figure_output_formats` | Files written per figure, their resolution and compression, and the marker-size argument of every scatter call. | C9 |
| `07_input_and_geometry_provenance` | Identity of each deposited input with its reconstruction, the routes the archive ran, and the geometry the property jobs were started from. | C10, C11, C3 |
| `08_exploratory_descriptor_diagnostics` | Leave-one-out ridge error and the family-resolved rank associations. | C13, C14 |

## Claims measured by the test suite rather than by a study

These five concern the integrity of a committed artefact or an identity of the averaging, not
a property of the molecule library, so the measurement belongs in the suite where it runs on every change.

| ID | Claim | Stated in | Measured by |
|---|---|---|---|
| C15 | `data/raw/dataset_fingerprint.json` carries the SHA-256 of all 240 deposited outputs and of all seven processed tables, and each block's envelope is the hash of that block's listing sorted by path. | `README.md`, `docs/REPRODUCIBILITY_NOTES.md` 14 | `tests/test_provenance.py` |
| C16 | Every headline number in `results/evidence_pack.json` is read out of the file and the column or key it names, and only the pack's run block differs between two runs of the same checkout. | `README.md`, `docs/REPRODUCIBILITY_NOTES.md` 15 | `tests/test_provenance.py` |
| C17 | `docs/decision_log.jsonl` is readable JSONL, one category per entry, each carrying a date, a choice, a rationale and the alternatives considered. | `docs/REPRODUCIBILITY_NOTES.md` 17 | `tests/test_provenance.py` |
| C18 | The norms of the dipolar and octupolar parts of a fully symmetric static tensor alone rebuild both polarized averages; the printed vector fixes the dipolar norm and is blind to the octupolar one; the depolarization ratio is 9, 5 and 1.5 for a purely dipolar, a one-dimensional and a purely octupolar tensor. | `README.md`, `docs/REPRODUCIBILITY_NOTES.md` 10 | `tests/test_hyper_rayleigh.py`, and per molecule in `results/tables/static_tensor_irreducible_parts.csv`, which the pipeline refuses to finish without |
| C19 | The bootstrap intervals are BCa intervals from paired resampling, reproduced exactly by one seed, and the vectorized coefficient they resample is Spearman's rho. | `README.md`, `docs/REPRODUCIBILITY_NOTES.md` 16 | `tests/test_statistics.py` |

The statement in `docs/REPRODUCIBILITY_NOTES.md` 16, that the bootstrap intervals are the
only pseudo-random step and are fixed by one seed, is measured by
`tests/test_statistics.py`, which computes the interval table twice and requires the two
to be identical.

## Claims whose finding narrowed the statement

Two studies contradicted the expectation they were written to confirm. Both are
recorded in the relevant `objective.md` and `interpretation.md`, and the documentation
was corrected rather than the finding.

- **C10, study 07.** The expectation was that M22 is the only molecule with a route of
  its own. The archive ran eleven distinct routes: the frequency stage ran four, and
  M25 and M28 ran Gaussian's default convergence criterion rather than the tight one
  the documentation described for that stage. `README.md` and `inputs/README.md` now
  state the per-molecule position and point at the manifest as the authoritative
  record.
- **C14, study 08.** The expectation was that the pooled gap-amplitude association,
  rho = -0.930, holds within each family. Within the families it is -0.370, -0.976 and
  -0.564, and the dipole association changes sign between the two response measures in
  the third family.

## Case-study categories considered and dismissed

The categories below are the ones that go missing from a case-study set most often,
because the studies that get written are the ones that pass. Each was considered for a
study of its own and either folded into an existing study or dismissed with a reason.

- **Negative or boundary case.** Covered inside the studies rather than as a separate
  directory, because the boundaries of this artefact are properties of the library and
  not separate inputs. Study 05 names the two molecules whose response falls at the
  fundamental instead of rising; study 04 names the molecule whose value moves by a
  factor of 121 between levels of theory, where the ranking is stable but the absolute
  value is not; study 03 names the three molecules outside the octupolar
  depolarization band. The parsers' refusal to guess at a missing or uncomputed section
  is covered by `tests/test_gaussian_parser.py` and `tests/test_hyper_rayleigh.py`,
  which assert that an uncomputed wavelength and an absent block raise rather than
  returning a nearby value.
- **Surface-agreement case.** Not applicable. The deliverable ships one entry surface,
  a command-line interface over an importable package, and the deviation is recorded in
  `README.md` under *Scope of the deliverable*. With no second surface there is nothing
  to compare against.
- **Degradation case.** Not applicable. There is no optional dependency: the five
  runtime packages in `requirements.txt` are all required, an absent one raises
  `ImportError` on the first import, and no feature is substituted silently. The one
  genuine environment dependence, the Matplotlib backend, is pinned to the
  non-interactive one inside the figure code.
- **Reproduction case.** No published value for this molecule library exists to
  reproduce; the thirty molecules and their responses are the contribution. The nearest
  equivalent is the reproduction of a quantity computed independently of this code:
  study 02 recovers the vector Gaussian printed in each response block from the
  component rows of the same block, and reproduces the three analytic limits of the
  orientational average.
- **Scale case.** Study 01 is the scale case. The largest input the deliverable claims
  to handle is the deposited archive itself, 240 outputs and 210.8 MB with a largest
  single file of 17.3 MB, and the study reads all of it and reports the wall-clock time.
