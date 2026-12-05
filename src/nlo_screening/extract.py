# SPDX-License-Identifier: GPL-3.0-only
"""Derive every processed descriptor table from the archived Gaussian outputs.

Nothing here reads a processed CSV. Each table is rebuilt from ``data/raw`` on every
run, so a processed value cannot drift away from the output that produced it.
"""
from __future__ import annotations

from importlib import resources
from pathlib import Path

import numpy as np
import pandas as pd

from . import gaussian
from .geometry import calculate_geometry_descriptors
from .hyper_rayleigh import (
    HyperRayleigh,
    closed_form_averages,
    gaussian_beta_vector,
    irreducible_parts,
    kleinman_asymmetry,
    quadrature_averages,
    relative_difference,
    shg_beta_tensor,
    static_beta_tensor,
)
from .levels import (
    ALL_LEVELS,
    DYNAMIC_SHG,
    FREQUENCY,
    HARTREE_NM_PRODUCT,
    HARTREE_TO_EV,
    MOLECULES,
    REFERENCE_STATIC_SLUG,
    SHG_FUNDAMENTAL_AU,
    SHG_FUNDAMENTAL_NM,
    STATIC_LEVELS,
    TD_DFT,
    Level,
)

STATIC_PER_METHOD_COLUMNS = (
    "HOMO_eV",
    "LUMO_eV",
    "Eg_eV",
    "mu_D",
    "alpha_iso_au",
    "delta_alpha_au",
    "beta_static_au",
    "beta_HRS_au",
    "depolarization_ratio",
)


def molecule_families() -> pd.DataFrame:
    """Read the molecule-to-family assignment shipped inside the package."""
    with resources.files(__package__).joinpath("data/molecule_families.csv").open(
        "r", encoding="utf-8"
    ) as handle:
        families = pd.read_csv(handle)
    missing = set(MOLECULES).difference(families["Molecule"])
    if missing:
        raise ValueError(f"The family registry is missing {sorted(missing)}.")
    return families


def output_path(repo_root: str | Path, level: Level, molecule: str) -> Path:
    return Path(repo_root) / "data/raw" / level.directory / f"{molecule}.out"


def static_hyper_rayleigh(text: str, orientation: str = "input") -> HyperRayleigh:
    """Hyper-Rayleigh averages from the printed static Cartesian tensor."""
    components = gaussian.parse_static_beta_components(text, orientation)
    return closed_form_averages(static_beta_tensor(components))


def shg_hyper_rayleigh(
    text: str, wavelength_nm: float = SHG_FUNDAMENTAL_NM, orientation: str = "input"
) -> HyperRayleigh:
    """Hyper-Rayleigh averages from the printed beta(-2w;w,w) Cartesian tensor."""
    _, components = gaussian.parse_shg_beta_components(text, wavelength_nm, orientation)
    return closed_form_averages(shg_beta_tensor(components))


def _ordered(frame: pd.DataFrame, *within: str) -> pd.DataFrame:
    """Sort by the numeric part of the molecule identifier, then by ``within``."""
    ordered = frame.copy()
    ordered["_molecule_index"] = ordered["Molecule"].str[1:].astype(int)
    ordered = ordered.sort_values(["_molecule_index", *within])
    return ordered.drop(columns="_molecule_index").reset_index(drop=True)


def extract_static(repo_root: str | Path) -> pd.DataFrame:
    """One row per molecule and static level of theory."""
    rows = []
    for level in STATIC_LEVELS:
        for molecule in MOLECULES:
            path = output_path(repo_root, level, molecule)
            text = gaussian.read_text(path)
            if not gaussian.normal_termination(text):
                raise ValueError(f"{path} did not terminate normally.")
            homo_hartree, lumo_hartree = gaussian.parse_frontier_orbitals(text)
            homo = homo_hartree * HARTREE_TO_EV
            lumo = lumo_hartree * HARTREE_TO_EV
            alpha = gaussian.parse_static_polarizability(text)
            beta = gaussian.parse_static_hyperpolarizability(text)
            dipole = gaussian.parse_dipole_debye(text)
            hrs = static_hyper_rayleigh(text)
            rows.append(
                {
                    "Molecule": molecule,
                    "Formula": gaussian.parse_stoichiometry(text),
                    "method": level.slug,
                    "functional": level.functional,
                    "basis_set": level.basis_set,
                    "source_file": f"data/raw/{level.directory}/{molecule}.out",
                    "HOMO_eV": homo,
                    "LUMO_eV": lumo,
                    "Eg_eV": lumo - homo,
                    "mu_D": dipole[3],
                    "alpha_iso_au": alpha.alpha_iso_au,
                    "delta_alpha_au": alpha.alpha_aniso_au,
                    "beta_x_static_au": beta.beta_x_au,
                    "beta_y_static_au": beta.beta_y_au,
                    "beta_z_static_au": beta.beta_z_au,
                    "beta_static_au": beta.beta_total_au,
                    "beta_static_1e-30_esu": beta.beta_total_1e30_esu,
                    "beta_HRS_au": hrs.beta_hrs,
                    "beta_HRS_1e-30_esu": hrs.beta_hrs * gaussian.AU_TO_1E30_ESU,
                    "depolarization_ratio": hrs.depolarization_ratio,
                }
            )
    return _ordered(pd.DataFrame(rows), "method")


def static_wide(static: pd.DataFrame) -> pd.DataFrame:
    """Pivot the per-level static table into one column set per method."""
    wide = static[["Molecule", "Formula"]].drop_duplicates("Molecule")
    for level in STATIC_LEVELS:
        subset = static.loc[static["method"] == level.slug]
        block = subset[["Molecule", *STATIC_PER_METHOD_COLUMNS]].rename(
            columns={name: f"{name}_{level.slug}" for name in STATIC_PER_METHOD_COLUMNS}
        )
        wide = wide.merge(block, on="Molecule", how="left")
    return _ordered(wide)


def extract_td_states(repo_root: str | Path) -> pd.DataFrame:
    """Every calculated singlet state, one row per state."""
    rows = []
    for molecule in MOLECULES:
        path = output_path(repo_root, TD_DFT, molecule)
        text = gaussian.read_text(path)
        if not gaussian.normal_termination(text):
            raise ValueError(f"{path} did not terminate normally.")
        for state in gaussian.parse_td_states(text):
            rows.append(
                {
                    "Molecule": molecule,
                    "method": TD_DFT.slug,
                    "state": state.state,
                    "excitation_energy_eV": state.energy_eV,
                    "wavelength_nm": state.wavelength_nm,
                    "oscillator_strength": state.oscillator_strength,
                    "source_file": f"data/raw/{TD_DFT.directory}/{molecule}.out",
                }
            )
    return _ordered(pd.DataFrame(rows), "state")


def summarise_td_states(states: pd.DataFrame) -> pd.DataFrame:
    """Reduce the per-state table to the lowest and the most intense transition."""
    rows = []
    for molecule, group in states.groupby("Molecule", sort=False):
        intense = group.loc[group["oscillator_strength"].idxmax()]
        first = group.loc[group["state"].idxmin()]
        rows.append(
            {
                "Molecule": molecule,
                "n_states": int(len(group)),
                "first_state_eV": float(first["excitation_energy_eV"]),
                "first_state_nm": float(first["wavelength_nm"]),
                "intense_state": int(intense["state"]),
                "E_intense_eV": float(intense["excitation_energy_eV"]),
                "lambda_max_nm": float(intense["wavelength_nm"]),
                "fmax": float(intense["oscillator_strength"]),
            }
        )
    return _ordered(pd.DataFrame(rows))


# Gaussian echoes the perturbation frequency to six decimals, so the echoed value can
# differ from the requested one by half a unit in the sixth place.
SHG_FREQUENCY_TOLERANCE_AU = 1e-6


def _check_shg_perturbation_frequency(path: Path, frequency_au: float) -> None:
    """Confirm the response was computed at the 1064 nm fundamental, not another one.

    The wavelength in the block header is the only other statement of the frequency,
    and it is printed to one decimal place. The CPHF perturbation frequency is the
    number the response was actually computed at, so the two are checked against each
    other rather than one being trusted alone.
    """
    if abs(frequency_au - SHG_FUNDAMENTAL_AU) > SHG_FREQUENCY_TOLERANCE_AU:
        wavelength_nm = HARTREE_NM_PRODUCT / frequency_au
        raise ValueError(
            f"{path} reports a CPHF perturbation frequency of {frequency_au:.6f} a.u. "
            f"({wavelength_nm:.1f} nm), not the {SHG_FUNDAMENTAL_NM:g} nm fundamental "
            f"({SHG_FUNDAMENTAL_AU:.6f} a.u.) the analysis reads."
        )


def extract_dynamic_shg(repo_root: str | Path) -> pd.DataFrame:
    """Parse beta(-2w;w,w) at the 1064 nm fundamental for every molecule."""
    rows = []
    for molecule in MOLECULES:
        path = output_path(repo_root, DYNAMIC_SHG, molecule)
        text = gaussian.read_text(path)
        if not gaussian.normal_termination(text):
            raise ValueError(f"{path} did not terminate normally.")
        shg = gaussian.parse_dynamic_shg(text, wavelength_nm=SHG_FUNDAMENTAL_NM, occurrence="first")
        _, components = gaussian.parse_shg_beta_components(text, SHG_FUNDAMENTAL_NM)
        tensor = shg_beta_tensor(components)
        hrs = closed_form_averages(tensor)
        frequency_au = gaussian.parse_perturbation_frequencies_au(text)[-1]
        _check_shg_perturbation_frequency(path, frequency_au)
        rows.append(
            {
                "Molecule": molecule,
                "method": DYNAMIC_SHG.slug,
                "fundamental_nm": shg.wavelength_nm,
                "perturbation_frequency_au": frequency_au,
                "beta_x_SHG_au": shg.beta_x_au,
                "beta_y_SHG_au": shg.beta_y_au,
                "beta_z_SHG_au": shg.beta_z_au,
                "beta_SHG_1064_au": shg.beta_total_au,
                "beta_SHG_1064_1e-30_esu": shg.beta_total_1e30_esu,
                "beta_HRS_1064_au": hrs.beta_hrs,
                "beta_HRS_1064_1e-30_esu": hrs.beta_hrs * gaussian.AU_TO_1E30_ESU,
                "depolarization_ratio_1064": hrs.depolarization_ratio,
                "kleinman_asymmetry_1064": kleinman_asymmetry(tensor),
                "source_file": f"data/raw/{DYNAMIC_SHG.directory}/{molecule}.out",
            }
        )
    return _ordered(pd.DataFrame(rows))


def optimized_geometry(repo_root: str | Path, molecule: str) -> tuple[list[str], np.ndarray]:
    """Return the converged geometry in angstrom.

    The frequency stage re-optimizes at the tight convergence criterion before the
    Hessian, and it is that structure the static, TD-DFT and SHG jobs were run on;
    their echoed input geometries agree with it to the printed precision. Taking the
    geometry from the preceding plain optimization instead would move the global
    plane RMSD by up to 0.23 angstrom, which would correlate a shape descriptor of
    one structure against a response computed for another.
    """
    path = output_path(repo_root, FREQUENCY, molecule)
    text = gaussian.read_text(path)
    if not gaussian.normal_termination(text):
        raise ValueError(f"{path} did not terminate normally.")
    summary = gaussian.parse_optimization_summary(text)
    if not summary.completed:
        raise ValueError(f"{path} does not report a completed optimization.")
    elements = [atom[0] for atom in gaussian.parse_input_geometry(text)]
    records = gaussian.parse_last_standard_orientation(text)
    if len(records) != len(elements):
        raise ValueError(
            f"{path} reports {len(records)} centres but {len(elements)} input atoms."
        )
    coordinates = np.array([[record[2], record[3], record[4]] for record in records], dtype=float)
    return elements, coordinates


def write_optimized_xyz(repo_root: str | Path, outdir: str | Path) -> list[Path]:
    """Write one XYZ file per molecule from the converged optimization geometry."""
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    written = []
    for molecule in MOLECULES:
        elements, coordinates = optimized_geometry(repo_root, molecule)
        lines = [
            str(len(elements)),
            f"{molecule} {FREQUENCY.label} frequency-stage geometry (standard orientation)",
        ]
        for element, (x, y, z) in zip(elements, coordinates):
            lines.append(f"{element:<2s} {x:>14.8f} {y:>14.8f} {z:>14.8f}")
        path = out / f"{molecule}.xyz"
        path.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="")
        written.append(path)
    return written


def extract_geometry(repo_root: str | Path) -> pd.DataFrame:
    """Orientation-independent shape descriptors from the converged geometries."""
    rows = []
    for molecule in MOLECULES:
        elements, coordinates = optimized_geometry(repo_root, molecule)
        descriptors = calculate_geometry_descriptors(elements, coordinates)
        rows.append(
            {
                "Molecule": molecule,
                "n_atoms": len(elements),
                "n_heavy_atoms": sum(1 for element in elements if element.upper() != "H"),
                **descriptors.__dict__,
                "source_file": f"data/raw/{FREQUENCY.directory}/{molecule}.out",
            }
        )
    return _ordered(pd.DataFrame(rows))


def extract_frequency_check(repo_root: str | Path) -> pd.DataFrame:
    """Imaginary-mode count and lowest harmonic frequency per molecule."""
    rows = []
    for molecule in MOLECULES:
        path = output_path(repo_root, FREQUENCY, molecule)
        text = gaussian.read_text(path)
        if not gaussian.normal_termination(text):
            raise ValueError(f"{path} did not terminate normally.")
        frequencies = gaussian.parse_harmonic_frequencies(text)
        summary = gaussian.parse_optimization_summary(text)
        rows.append(
            {
                "Molecule": molecule,
                "method": FREQUENCY.slug,
                "n_modes": len(frequencies),
                "n_imaginary_frequencies": sum(1 for value in frequencies if value < 0.0),
                "lowest_frequency_cm1": min(frequencies),
                "highest_frequency_cm1": max(frequencies),
                "optimization_completed": summary.completed,
                "source_file": f"data/raw/{FREQUENCY.directory}/{molecule}.out",
            }
        )
    return _ordered(pd.DataFrame(rows))


def _descending_rank(values: pd.Series) -> pd.Series:
    return values.rank(ascending=False, method="min").astype(int)


def build_master(
    families: pd.DataFrame,
    static: pd.DataFrame,
    td_summary: pd.DataFrame,
    dynamic: pd.DataFrame,
    geometry: pd.DataFrame,
    frequency: pd.DataFrame,
) -> pd.DataFrame:
    """Assemble the single analysis table used by the statistics and the figures.

    Unsuffixed electronic columns carry the reference level; the suffixed columns
    carry every archived static level so the cross-functional comparison stays in
    the same file as the ranked analysis.
    """
    wide = static_wide(static)
    master = families.merge(wide, on="Molecule", how="right")
    for name in STATIC_PER_METHOD_COLUMNS:
        master[name] = master[f"{name}_{REFERENCE_STATIC_SLUG}"]
    master = master.merge(
        geometry.drop(columns=["source_file"]), on="Molecule", how="left"
    )
    master = master.merge(td_summary.drop(columns=["n_states"]), on="Molecule", how="left")
    master = master.merge(
        dynamic.drop(columns=["method", "source_file", "fundamental_nm"]),
        on="Molecule",
        how="left",
    )
    master = master.merge(
        frequency[["Molecule", "n_imaginary_frequencies", "lowest_frequency_cm1"]],
        on="Molecule",
        how="left",
    )
    master["Fdisp_1064"] = master["beta_SHG_1064_au"] / master["beta_static_au"]
    master["F_HRS_1064"] = master["beta_HRS_1064_au"] / master["beta_HRS_au"]
    master["static_rank"] = _descending_rank(master["beta_static_au"])
    master["dynamic_rank"] = _descending_rank(master["beta_SHG_1064_au"])
    master["static_HRS_rank"] = _descending_rank(master["beta_HRS_au"])
    master["dynamic_HRS_rank"] = _descending_rank(master["beta_HRS_1064_au"])
    master["log10_beta_static"] = np.log10(master["beta_static_au"])
    master["log10_beta_HRS"] = np.log10(master["beta_HRS_au"])
    return _ordered(master)


def write_processed(repo_root: str | Path) -> dict[str, pd.DataFrame]:
    """Rebuild ``data/processed`` and ``inputs/geometries/optimized_xyz`` from the archive."""
    root = Path(repo_root)
    processed = root / "data/processed"
    processed.mkdir(parents=True, exist_ok=True)

    families = molecule_families()
    static = extract_static(root)
    states = extract_td_states(root)
    td_summary = summarise_td_states(states)
    dynamic = extract_dynamic_shg(root)
    write_optimized_xyz(root, root / "inputs/geometries/optimized_xyz")
    geometry = extract_geometry(root)
    frequency = extract_frequency_check(root)
    master = build_master(families, static, td_summary, dynamic, geometry, frequency)

    tables = {
        "static_electronic_nlo.csv": families.merge(static, on="Molecule", how="right"),
        "td_dft_states_M1-M30.csv": families.merge(states, on="Molecule", how="right"),
        "geometry_td_summary.csv": geometry.merge(td_summary, on="Molecule", how="left"),
        "geometric_descriptors_M1-M30.csv": families.merge(geometry, on="Molecule", how="right"),
        "dynamic_SHG_1064nm_M1-M30.csv": families.merge(dynamic, on="Molecule", how="right"),
        "frequency_check_M1-M30.csv": families.merge(frequency, on="Molecule", how="right"),
        "master_molecular_descriptors.csv": master,
    }
    for name, frame in tables.items():
        frame.to_csv(processed / name, index=False, encoding="utf-8", lineterminator="\n")
    return tables


QUADRATURE_TOLERANCE = 1e-9
ORIENTATION_TOLERANCE = 1e-4
PRINTED_VECTOR_TOLERANCE = 1e-4


def _averaging_check(
    text: str, molecule: str, level: Level, block: str, printed_vector: np.ndarray
) -> dict:
    """Three independent checks on one reconstructed tensor.

    The quadrature check confirms the closed-form contraction. The orientation check
    confirms that the reconstruction is rotation invariant, which it can only be if
    the printed component labels were read in the right frame. The printed-vector
    check confirms the label-to-index mapping against a quantity Gaussian computed
    itself: the vector rows of the same block must be recovered from the components.
    The last residual is scaled by the largest component because the vector is a sum
    of nine printed six-figure numbers whose leading terms frequently cancel.
    """
    if block == "Beta(0;0,0)":
        build, parse = static_beta_tensor, gaussian.parse_static_beta_components
        tensor = build(parse(text, "input"))
        other = build(parse(text, "dipole"))
    else:
        tensor = shg_beta_tensor(gaussian.parse_shg_beta_components(text, SHG_FUNDAMENTAL_NM, "input")[1])
        other = shg_beta_tensor(gaussian.parse_shg_beta_components(text, SHG_FUNDAMENTAL_NM, "dipole")[1])
    closed = closed_form_averages(tensor)
    scale = float(np.abs(tensor).max())
    vector_residual = float(np.abs(gaussian_beta_vector(tensor) - printed_vector).max())
    quadrature = relative_difference(quadrature_averages(tensor), closed)
    orientation = relative_difference(closed_form_averages(other), closed)
    scaled_vector = vector_residual / scale if scale > 0.0 else 0.0
    return {
        "Molecule": molecule,
        "stage": level.stage,
        "method": level.slug,
        "response_block": block,
        "file": f"data/raw/{level.directory}/{molecule}.out",
        "beta_HRS_au": closed.beta_hrs,
        "depolarization_ratio": closed.depolarization_ratio,
        "kleinman_asymmetry": kleinman_asymmetry(tensor),
        "quadrature_relative_difference": quadrature,
        "orientation_relative_difference": orientation,
        "printed_vector_relative_residual": scaled_vector,
        "pass": bool(
            quadrature <= QUADRATURE_TOLERANCE
            and orientation <= ORIENTATION_TOLERANCE
            and scaled_vector <= PRINTED_VECTOR_TOLERANCE
        ),
    }


def validate_hrs_averaging(repo_root: str | Path) -> pd.DataFrame:
    """Re-derive every hyper-Rayleigh result by three independent routes.

    One row per molecule and response block: the four static levels of theory and the
    1064 nm SHG response.
    """
    root = Path(repo_root)
    rows = []
    for level in STATIC_LEVELS:
        for molecule in MOLECULES:
            text = gaussian.read_text(output_path(root, level, molecule))
            printed = gaussian.parse_static_hyperpolarizability(text)
            rows.append(
                _averaging_check(
                    text,
                    molecule,
                    level,
                    "Beta(0;0,0)",
                    np.array([printed.beta_x_au, printed.beta_y_au, printed.beta_z_au]),
                )
            )
    for molecule in MOLECULES:
        text = gaussian.read_text(output_path(root, DYNAMIC_SHG, molecule))
        printed = gaussian.parse_dynamic_shg(text, wavelength_nm=SHG_FUNDAMENTAL_NM, occurrence="first")
        rows.append(
            _averaging_check(
                text,
                molecule,
                DYNAMIC_SHG,
                "Beta(-2w;w,w) 1064 nm",
                np.array([printed.beta_x_au, printed.beta_y_au, printed.beta_z_au]),
            )
        )
    return _ordered(pd.DataFrame(rows), "stage", "method")


IRREDUCIBLE_TOLERANCE = 1e-12


def static_irreducible_parts(repo_root: str | Path) -> pd.DataFrame:
    """Dipolar (J = 1) and octupolar (J = 3) norms of every static tensor.

    One row per molecule and static level of theory. The HRS amplitude and the
    depolarization ratio are rebuilt from the two norms alone and compared with the
    closed-form averages of the same tensor, so the split is checked against the
    published averaging route on every row.
    """
    families = molecule_families().set_index("Molecule")["Family"]
    rows = []
    for level in STATIC_LEVELS:
        for molecule in MOLECULES:
            text = gaussian.read_text(output_path(repo_root, level, molecule))
            tensor = static_beta_tensor(gaussian.parse_static_beta_components(text, "input"))
            parts = irreducible_parts(tensor)
            rebuilt = parts.hyper_rayleigh()
            difference = relative_difference(rebuilt, closed_form_averages(tensor))
            rows.append(
                {
                    "Molecule": molecule,
                    "Family": families[molecule],
                    "method": level.slug,
                    "file": f"data/raw/{level.directory}/{molecule}.out",
                    "beta_J1_au": parts.dipolar_norm,
                    "beta_J3_au": parts.octupolar_norm,
                    "octupolar_dipolar_ratio": parts.octupolar_dipolar_ratio,
                    "dipolar_fraction": parts.dipolar_fraction,
                    "beta_HRS_au": rebuilt.beta_hrs,
                    "depolarization_ratio": rebuilt.depolarization_ratio,
                    "irreducible_relative_difference": difference,
                    "pass": bool(difference <= IRREDUCIBLE_TOLERANCE),
                }
            )
    return _ordered(pd.DataFrame(rows), "method")


def validate_raw_outputs(repo_root: str | Path) -> pd.DataFrame:
    """Confirm every archived output terminates normally and carries its key section."""
    root = Path(repo_root)
    checks = {
        "optimization": lambda text: gaussian.parse_optimization_summary(text).completed,
        "frequency": lambda text: len(gaussian.parse_harmonic_frequencies(text)) > 0,
        "static": lambda text: gaussian.parse_static_hyperpolarizability(text).beta_total_au >= 0.0,
        "td_dft": lambda text: len(gaussian.parse_td_states(text)) > 0,
        "dynamic_shg": lambda text: gaussian.parse_dynamic_shg(
            text, wavelength_nm=SHG_FUNDAMENTAL_NM, occurrence="first"
        ).beta_total_au
        >= 0.0,
    }
    rows = []
    for level in ALL_LEVELS:
        for molecule in MOLECULES:
            path = output_path(root, level, molecule)
            text = gaussian.read_text(path)
            terminated = gaussian.normal_termination(text)
            try:
                section_found = bool(checks[level.stage](text))
                detail = ""
            except ValueError as error:
                section_found = False
                detail = str(error)
            rows.append(
                {
                    "Molecule": molecule,
                    "stage": level.stage,
                    "method": level.slug,
                    "file": f"data/raw/{level.directory}/{molecule}.out",
                    "normal_termination": terminated,
                    "required_section_found": section_found,
                    "pass": bool(terminated and section_found),
                    "detail": detail,
                }
            )
    return pd.DataFrame(rows)
