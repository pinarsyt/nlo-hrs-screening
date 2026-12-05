# Data dictionary

Every table in `data/processed/` is rebuilt from `data/raw/` by `scripts/01_extract_processed_data.py`. Each row carries the `source_file` it was parsed from, except in the master table, where the per-column provenance is the level of theory named in the column suffix.

## Method slugs

| Slug | Level of theory |
|---|---|
| `B3PW91_6-31Gdp` | B3PW91/6-31G(d,p) |
| `CAM-B3LYP_6-31Gdp` | CAM-B3LYP/6-31G(d,p) |
| `CAM-B3LYP_6-31plusGdp` | CAM-B3LYP/6-31+G(d,p) |
| `M06-2X_6-31Gdp` | M06-2X/6-31G(d,p) |

## `master_molecular_descriptors.csv`

One row per molecule. Columns suffixed with a method slug carry that level of theory. Unsuffixed electronic columns repeat the `CAM-B3LYP_6-31plusGdp` values, which are the reference level for the ranked analysis because the TD-DFT and dynamic SHG calculations were run there.

| Column | Meaning |
|---|---|
| `Molecule` | Molecular identifier M1–M30 |
| `Family` | Ar-substituted, R-substituted, or π-bridge family |
| `Formula` | Molecular formula, from the Gaussian stoichiometry line |
| `HOMO_eV_<slug>`, `LUMO_eV_<slug>`, `Eg_eV_<slug>` | Frontier-orbital energies and HOMO–LUMO gap at that level |
| `mu_D_<slug>` | Permanent dipole moment in Debye |
| `alpha_iso_au_<slug>`, `delta_alpha_au_<slug>` | Mean polarizability and anisotropy from the Alpha(0;0) table |
| `beta_static_au_<slug>` | Norm of the Beta(0;0,0) vector, in a.u. |
| `beta_HRS_au_<slug>` | Static hyper-Rayleigh scattering amplitude from the full Cartesian tensor, in a.u. |
| `depolarization_ratio_<slug>` | Static HRS depolarization ratio, dimensionless |
| `HOMO_eV` … `depolarization_ratio` | The same quantities at the reference level |
| `n_atoms`, `n_heavy_atoms` | Atom counts |
| `max_distance_A` | Maximum heavy-atom separation |
| `pca_length_A`, `pca_width_A`, `thickness_A` | Principal-axis coordinate spans |
| `plane_RMSD_A` | RMS distance from the global least-squares heavy-atom plane |
| `Rg_A`, `length_width_ratio` | Heavy-atom radius of gyration and aspect ratio |
| `first_state_eV`, `first_state_nm` | Lowest calculated singlet transition |
| `intense_state`, `E_intense_eV`, `lambda_max_nm`, `fmax` | Most intense state among the ten calculated singlets |
| `perturbation_frequency_au` | Fundamental frequency read by `CPHF=RdFreq` |
| `beta_x_SHG_au`, `beta_y_SHG_au`, `beta_z_SHG_au` | β(-2ω;ω,ω) vector components, input orientation |
| `beta_SHG_1064_au`, `beta_SHG_1064_1e-30_esu` | Dynamic SHG response at a 1064 nm fundamental |
| `beta_HRS_1064_au`, `beta_HRS_1064_1e-30_esu` | HRS amplitude of the β(-2ω;ω,ω) tensor at a 1064 nm fundamental |
| `depolarization_ratio_1064` | HRS depolarization ratio of the same tensor |
| `kleinman_asymmetry_1064` | Largest departure of the SHG tensor from full permutation symmetry, relative to its norm |
| `n_imaginary_frequencies`, `lowest_frequency_cm1` | Harmonic-frequency check |
| `Fdisp_1064` | `beta_SHG_1064_au / beta_static_au`, both at the reference level; the vector enhancement factor |
| `F_HRS_1064` | `beta_HRS_1064_au / beta_HRS_au`, both at the reference level |
| `static_rank`, `dynamic_rank` | Descending rank on the static and the dynamic vector response |
| `static_HRS_rank`, `dynamic_HRS_rank` | Descending rank on the static and the 1064 nm HRS amplitude |
| `log10_beta_static`, `log10_beta_HRS` | Base-10 logarithms of the two reference-level static responses |

## `static_electronic_nlo.csv`

One row per molecule and static level of theory: `method`, `functional`, `basis_set`, the frontier orbitals, the dipole, the Alpha(0;0) isotropic and anisotropic values, the Beta(0;0,0) vector components and its norm in a.u. and in 10⁻³⁰ esu, and the hyper-Rayleigh amplitude and depolarization ratio reconstructed from the same block's Cartesian components.

## `td_dft_states_M1-M30.csv`

One row per calculated singlet state: `state`, `excitation_energy_eV`, `wavelength_nm`, `oscillator_strength`. Ten states per molecule.

## `geometry_td_summary.csv`

The geometric descriptors joined to the TD-DFT summary, one row per molecule.

## `geometric_descriptors_M1-M30.csv`

The geometric descriptors alone, with the family label and the atom counts.

## `dynamic_SHG_1064nm_M1-M30.csv`

Full-precision dynamic SHG results: the read-in fundamental, the perturbation frequency in a.u., the β(-2ω;ω,ω) components and the total in a.u. and in 10⁻³⁰ esu, the HRS amplitude and depolarization ratio of the same tensor, and its Kleinman asymmetry.

## `frequency_check_M1-M30.csv`

Mode count, imaginary-mode count, lowest and highest harmonic frequency, and whether the tight re-optimization converged.

## Response-measure conventions

The two scalar measures contract the same tensor in different ways and are not interchangeable.

- `beta_static_au` and `beta_SHG_1064_au` are the norm of the vector Gaussian prints in the Beta block. Gaussian reports `β_i = Σ_j (β_ijj + β_jij + β_jji)`, which reduces to `3 Σ_j β_ijj` when the tensor is fully permutation symmetric. That convention is kept throughout; it is three times the conventional static trace contraction.
- `beta_HRS_au` and `beta_HRS_1064_au` are `sqrt(⟨β_ZZZ²⟩ + ⟨β_XZZ²⟩)`, where the angle brackets are isotropic orientational averages over the molecular frame and uppercase indices are laboratory axes. `depolarization_ratio` is `⟨β_ZZZ²⟩ / ⟨β_XZZ²⟩`.
- For a unit incident-polarization direction `n`, `A_i = Σ_jk β_ijk n_j n_k`; the parallel intensity is the average of `(n·A)²` and the perpendicular intensity is half the average of `|A|² - (n·A)²`. `src/nlo_screening/hyper_rayleigh.py` evaluates both in closed form and, independently, by quadrature.
- The static tensor is reconstructed under full permutation symmetry. The β(-2ω;ω,ω) tensor is reconstructed under interchange of its two equal-frequency input indices only; full Kleinman symmetry is not imposed.

## Unit conventions

- Hyperpolarizability: 1 a.u. = 8.6393 × 10⁻³³ esu.
- Orbital energies are converted from hartree with 1 Eh = 27.211386245988 eV.
- Vector components of β are taken from the input-orientation block, so they refer to the same frame as the deposited geometry. The norm is orientation-independent.
- The HRS amplitude and the depolarization ratio are rotation invariant. They are computed from the input-orientation tensor; `results/tables/hrs_averaging_validation.csv` records the agreement with the dipole-orientation tensor.
