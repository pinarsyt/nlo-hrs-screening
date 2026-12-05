# SPDX-License-Identifier: GPL-3.0-only
"""Parsers for Gaussian 16 text output.

A missing section raises rather than returning a default, so a truncated or failed
job cannot propagate a silent value into the descriptor tables.
"""
from __future__ import annotations

import math
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

DECIMAL_NUMBER_PATTERN = r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[DEde][+-]?\d+)?"
AU_TO_1E30_ESU = 8.6393e-3  # 1 a.u. = 8.6393e-33 esu

# How far past a section header the rows of that section are searched for, in
# characters. Each span is wider than the longest block Gaussian prints there and
# narrower than the distance to the next section that reuses the same row labels.
PROPERTY_LISTING_SPAN = 4000  # the Alpha / Beta property listing inside one frame
ALPHA_BLOCK_SPAN = 1200  # the five rows of an Alpha(0;0) table
BETA_VECTOR_BLOCK_SPAN = 1800  # the three vector rows of a Beta block
BETA_FREQUENCY_BLOCK_TAIL = 6000  # the tail of the last Beta(-2w;w,w) block in a file


def _parse_fortran_float(value: str) -> float:
    return float(value.replace("D", "E").replace("d", "e"))


def read_text(path: str | Path) -> str:
    return Path(path).read_text(encoding="utf-8", errors="replace")


def _as_text(text_or_path: str | Path) -> str:
    """Accept either a path or the output text itself.

    Output text runs to tens of megabytes, so the path test is guarded by a length
    and newline check; handing a whole output to ``Path.exists`` otherwise raises.
    """
    if isinstance(text_or_path, Path):
        return read_text(text_or_path)
    value = str(text_or_path)
    if len(value) < 1024 and "\n" not in value and Path(value).exists():
        return read_text(value)
    return value


def normal_termination(text_or_path: str | Path) -> bool:
    text = _as_text(text_or_path)
    return "Normal termination of Gaussian" in text and "Error termination" not in text


@dataclass(frozen=True)
class DynamicSHGResult:
    wavelength_nm: float
    beta_x_au: float
    beta_y_au: float
    beta_z_au: float
    beta_total_au: float
    beta_total_1e30_esu: float
    occurrence: int


def _beta_blocks(text: str) -> list[tuple[float, str]]:
    header = re.compile(r"Beta\(-2w;w,w\)\s+w=\s*(%s)\s*nm:" % DECIMAL_NUMBER_PATTERN, re.I)
    matches = list(header.finditer(text))
    blocks: list[tuple[float, str]] = []
    for i, m in enumerate(matches):
        end = (
            matches[i + 1].start()
            if i + 1 < len(matches)
            else min(len(text), m.end() + BETA_FREQUENCY_BLOCK_TAIL)
        )
        blocks.append((_parse_fortran_float(m.group(1)), text[m.end():end]))
    return blocks


def parse_dynamic_shg(
    text_or_path: str | Path,
    wavelength_nm: float | None = None,
    occurrence: str | int = "last",
    tolerance_nm: float = 0.2,
) -> DynamicSHGResult:
    """Parse Gaussian's beta(-2w;w,w) vector and return its Euclidean norm.

    Gaussian commonly prints the block in both input and dipole orientations.
    The Cartesian components differ after rotation but the norm is invariant, so the
    choice of block does not change the reported magnitude. ``occurrence`` defaults to
    the last matching block; the extraction layer asks for ``"first"``, which is the
    input orientation, so that the vector and the Cartesian components it is checked
    against are read in the same frame.
    """
    text = _as_text(text_or_path)
    blocks = _beta_blocks(text)
    if wavelength_nm is not None:
        blocks = [b for b in blocks if abs(b[0] - wavelength_nm) <= tolerance_nm]
    if not blocks:
        target = "requested wavelength" if wavelength_nm is not None else "any wavelength"
        raise ValueError(f"No Beta(-2w;w,w) block found for {target}.")
    if occurrence == "last":
        idx = len(blocks) - 1
    elif occurrence == "first":
        idx = 0
    elif isinstance(occurrence, int):
        if not -len(blocks) <= occurrence < len(blocks):
            raise ValueError(
                f"occurrence {occurrence} is outside the {len(blocks)} matching block(s)"
            )
        idx = occurrence % len(blocks)
    else:
        raise ValueError("occurrence must be 'first', 'last', or an integer index")
    wl, block = blocks[idx]
    vals: dict[str, float] = {}
    for axis in ("x", "y", "z"):
        m = re.search(rf"(?m)^\s*{axis}\s+({DECIMAL_NUMBER_PATTERN})\s+", block)
        if not m:
            raise ValueError(f"Missing {axis} component in the SHG block at {wl:g} nm")
        vals[axis] = _parse_fortran_float(m.group(1))
    total = math.sqrt(sum(v * v for v in vals.values()))
    return DynamicSHGResult(
        wavelength_nm=wl,
        beta_x_au=vals["x"],
        beta_y_au=vals["y"],
        beta_z_au=vals["z"],
        beta_total_au=total,
        beta_total_1e30_esu=total * AU_TO_1E30_ESU,
        occurrence=idx,
    )


@dataclass(frozen=True)
class TDState:
    state: int
    multiplicity: str
    energy_eV: float
    wavelength_nm: float
    oscillator_strength: float


def parse_td_states(text_or_path: str | Path) -> list[TDState]:
    text = _as_text(text_or_path)
    pat = re.compile(
        rf"Excited State\s+(\d+):\s+([^\s]+).*?({DECIMAL_NUMBER_PATTERN})\s+eV\s+({DECIMAL_NUMBER_PATTERN})\s+nm\s+f=({DECIMAL_NUMBER_PATTERN})",
        re.I,
    )
    states = [
        TDState(int(m.group(1)), m.group(2), _parse_fortran_float(m.group(3)), _parse_fortran_float(m.group(4)), _parse_fortran_float(m.group(5)))
        for m in pat.finditer(text)
    ]
    if not states:
        raise ValueError("No Gaussian TD-DFT excited-state lines were found.")
    return states


def most_intense_state(states: Iterable[TDState]) -> TDState:
    states = list(states)
    if not states:
        raise ValueError("The state list is empty.")
    return max(states, key=lambda s: s.oscillator_strength)


def parse_last_standard_orientation(text_or_path: str | Path) -> list[tuple[int, int, float, float, float]]:
    """Return the last Gaussian Standard orientation table.

    Each record is (center_number, atomic_number, x, y, z), with coordinates in Å.
    """
    text = _as_text(text_or_path)
    starts = [m.start() for m in re.finditer(r"Standard orientation:", text)]
    if not starts:
        starts = [m.start() for m in re.finditer(r"Input orientation:", text)]
    if not starts:
        raise ValueError("No Gaussian orientation table was found.")
    chunk = text[starts[-1]:]
    lines = chunk.splitlines()
    dash = [i for i, line in enumerate(lines) if re.match(r"\s*-{20,}\s*$", line)]
    if len(dash) < 3:
        raise ValueError("The final orientation table is incomplete.")
    records = []
    for line in lines[dash[1] + 1:dash[2]]:
        parts = line.split()
        if len(parts) < 6:
            continue
        try:
            records.append((int(parts[0]), int(parts[1]), float(parts[3]), float(parts[4]), float(parts[5])))
        except ValueError:
            continue
    if not records:
        raise ValueError("No coordinates could be parsed from the final orientation table.")
    return records


def parse_frontier_orbitals(text_or_path: str | Path) -> tuple[float, float]:
    """Return the last alpha HOMO and first following alpha LUMO in hartree."""
    text = _as_text(text_or_path)
    occ = list(re.finditer(r"Alpha\s+occ\. eigenvalues --\s+(.+)", text))
    virt = list(re.finditer(r"Alpha\s+virt\. eigenvalues --\s+(.+)", text))
    if not occ or not virt:
        raise ValueError("Alpha occupied/virtual eigenvalue lines were not found.")
    # Use the final occupied line and the first virtual line after it.
    om = occ[-1]
    vm = next((m for m in virt if m.start() > om.start()), virt[-1])
    homo = _parse_fortran_float(re.findall(DECIMAL_NUMBER_PATTERN, om.group(1))[-1])
    lumo = _parse_fortran_float(re.findall(DECIMAL_NUMBER_PATTERN, vm.group(1))[0])
    return homo, lumo


def parse_dipole_debye(text_or_path: str | Path) -> tuple[float, float, float, float]:
    text = _as_text(text_or_path)
    pat = re.compile(
        rf"Dipole moment \(field-independent basis, Debye\):\s*\n\s*X=\s*({DECIMAL_NUMBER_PATTERN})\s+Y=\s*({DECIMAL_NUMBER_PATTERN})\s+Z=\s*({DECIMAL_NUMBER_PATTERN})\s+Tot=\s*({DECIMAL_NUMBER_PATTERN})",
        re.I,
    )
    ms = list(pat.finditer(text))
    if not ms:
        raise ValueError("Dipole moment block was not found.")
    return tuple(_parse_fortran_float(x) for x in ms[-1].groups())  # type: ignore[return-value]


@dataclass(frozen=True)
class JobHeader:
    """The echoed Link 0 directives, route section, title and charge state."""

    checkpoint: str | None
    processors: int | None
    memory: str | None
    route: str
    title: str
    charge: int
    multiplicity: int


def _unwrap(lines: list[str]) -> str:
    """Rejoin a Gaussian echo that was hard-wrapped at a fixed column.

    The wrap breaks mid-token and indents every continuation by one space, so the
    original text is recovered by dropping that space and concatenating with no
    separator.
    """
    return "".join(line[1:] if line.startswith(" ") else line for line in lines)


def _is_rule(line: str) -> bool:
    return bool(re.fullmatch(r"\s*-{5,}\s*", line))


def parse_route(text_or_path: str | Path) -> str:
    """Return the first route section with its fixed-column wrapping removed."""
    lines = _as_text(text_or_path).splitlines()
    for index, line in enumerate(lines):
        if line.startswith(" #"):
            block = []
            for candidate in lines[index:]:
                if _is_rule(candidate):
                    break
                block.append(candidate)
            return _unwrap(block).strip()
    raise ValueError("No route section was found.")


def parse_title(text_or_path: str | Path) -> str:
    """Return the title card that precedes the symbolic Z-matrix."""
    lines = _as_text(text_or_path).splitlines()
    for index, line in enumerate(lines):
        if line.strip().startswith("Symbolic Z-matrix:"):
            end = index - 1
            while end >= 0 and not _is_rule(lines[end]):
                end -= 1
            start = end - 1
            while start >= 0 and not _is_rule(lines[start]):
                start -= 1
            block = list(lines[start + 1:end])
            if not block:
                raise ValueError("The title card block is empty.")
            return _unwrap(block).strip()
    raise ValueError("No symbolic Z-matrix was found, so the title card cannot be located.")


def parse_charge_multiplicity(text_or_path: str | Path) -> tuple[int, int]:
    text = _as_text(text_or_path)
    match = re.search(r"Charge\s*=\s*(-?\d+)\s+Multiplicity\s*=\s*(\d+)", text)
    if not match:
        raise ValueError("The charge and multiplicity line was not found.")
    return int(match.group(1)), int(match.group(2))


def parse_input_geometry(text_or_path: str | Path) -> list[tuple[str, float, float, float]]:
    """Return the Cartesian geometry echoed in the symbolic Z-matrix, in angstrom."""
    lines = _as_text(text_or_path).splitlines()
    for index, line in enumerate(lines):
        if line.strip().startswith("Symbolic Z-matrix:"):
            atoms: list[tuple[str, float, float, float]] = []
            for candidate in lines[index + 2:]:
                if not candidate.strip():
                    break
                parts = candidate.split()
                if len(parts) < 4:
                    break
                try:
                    atoms.append((parts[0], float(parts[1]), float(parts[2]), float(parts[3])))
                except ValueError:
                    break
            if not atoms:
                raise ValueError("The symbolic Z-matrix carried no Cartesian coordinates.")
            return atoms
    raise ValueError("No symbolic Z-matrix was found.")


def parse_job_header(text_or_path: str | Path) -> JobHeader:
    text = _as_text(text_or_path)
    checkpoint = re.search(r"(?m)^\s*%chk=(\S+)", text)
    processors = re.search(r"(?m)^\s*%nprocshared=(\d+)", text)
    memory = re.search(r"(?m)^\s*%mem=(\S+)", text)
    charge, multiplicity = parse_charge_multiplicity(text)
    return JobHeader(
        checkpoint=checkpoint.group(1) if checkpoint else None,
        processors=int(processors.group(1)) if processors else None,
        memory=memory.group(1) if memory else None,
        route=parse_route(text),
        title=parse_title(text),
        charge=charge,
        multiplicity=multiplicity,
    )


def parse_stoichiometry(text_or_path: str | Path) -> str:
    text = _as_text(text_or_path)
    matches = re.findall(r"(?m)^\s*Stoichiometry\s+(\S+)", text)
    if not matches:
        raise ValueError("No stoichiometry line was found.")
    return matches[0]


def parse_perturbation_frequencies_au(text_or_path: str | Path) -> list[float]:
    """Return the CPHF perturbation frequencies in atomic units."""
    text = _as_text(text_or_path)
    pattern = r"Using perturbation frequencies:\s*((?:\s*" + DECIMAL_NUMBER_PATTERN + r")+)"
    match = re.search(pattern, text)
    if not match:
        raise ValueError("No perturbation-frequency line was found.")
    return [_parse_fortran_float(value) for value in re.findall(DECIMAL_NUMBER_PATTERN, match.group(1))]


def _block_after(text: str, header: str, span: int = PROPERTY_LISTING_SPAN) -> str:
    index = text.find(header)
    if index < 0:
        raise ValueError("Section " + repr(header) + " was not found.")
    start = index + len(header)
    return text[start:start + span]


def _axis_values(block: str, axes: Iterable[str], label: str) -> dict[str, float]:
    values: dict[str, float] = {}
    for axis in axes:
        match = re.search(r"(?m)^\s*" + re.escape(axis) + r"\s+(" + DECIMAL_NUMBER_PATTERN + r")\s+", block)
        if not match:
            raise ValueError("Row " + repr(axis) + " is missing from the " + label + " block.")
        values[axis] = _parse_fortran_float(match.group(1))
    return values


@dataclass(frozen=True)
class StaticPolarizability:
    alpha_iso_au: float
    alpha_aniso_au: float
    alpha_xx_au: float
    alpha_yy_au: float
    alpha_zz_au: float


def parse_static_polarizability(text_or_path: str | Path) -> StaticPolarizability:
    """Parse the Alpha(0;0) table from the input-orientation property block."""
    text = _as_text(text_or_path)
    block = _block_after(text, "Dipole polarizability, Alpha (input orientation)")
    alpha = _block_after(block, "Alpha(0;0):", span=ALPHA_BLOCK_SPAN)
    values = _axis_values(alpha, ("iso", "aniso", "xx", "yy", "zz"), "Alpha(0;0)")
    return StaticPolarizability(
        values["iso"], values["aniso"], values["xx"], values["yy"], values["zz"]
    )


@dataclass(frozen=True)
class StaticHyperpolarizability:
    beta_x_au: float
    beta_y_au: float
    beta_z_au: float
    beta_total_au: float
    beta_total_1e30_esu: float


def parse_static_hyperpolarizability(text_or_path: str | Path) -> StaticHyperpolarizability:
    """Parse the Beta(0;0,0) vector from the input-orientation property block."""
    text = _as_text(text_or_path)
    block = _block_after(text, "First dipole hyperpolarizability, Beta (input orientation)")
    beta = _block_after(block, "Beta(0;0,0):", span=BETA_VECTOR_BLOCK_SPAN)
    values = _axis_values(beta, ("x", "y", "z"), "Beta(0;0,0)")
    total = math.sqrt(sum(value * value for value in values.values()))
    return StaticHyperpolarizability(
        values["x"], values["y"], values["z"], total, total * AU_TO_1E30_ESU
    )


BETA_STATIC_COMPONENT_LABELS: tuple[str, ...] = (
    "xxx",
    "xxy",
    "yxy",
    "yyy",
    "xxz",
    "yxz",
    "yyz",
    "zxz",
    "zyz",
    "zzz",
)
"""The ten rows Gaussian prints under ``Beta(0;0,0)``.

The labels are read literally as index triples. Under full permutation symmetry the
ten triples cover the ten distinct component classes exactly once, so no renaming
table is needed: ``yxy`` is beta_xyy, ``zxz`` is beta_xzz, ``yxz`` is beta_xyz.
"""

BETA_SHG_COMPONENT_LABELS: tuple[str, ...] = (
    "xxx",
    "yxx",
    "zxx",
    "xyx",
    "yyx",
    "zyx",
    "xyy",
    "yyy",
    "zyy",
    "xzx",
    "yzx",
    "zzx",
    "xzy",
    "yzy",
    "zzy",
    "xzz",
    "yzz",
    "zzz",
)
"""The eighteen rows Gaussian prints under ``Beta(-2w;w,w)``.

The first label is the harmonic index and the remaining two are the equal-frequency
input indices, which run over the six unordered pairs. Eighteen rows is the full
count for a tensor symmetric only in its two input indices, so the printed set
determines the SHG tensor without invoking Kleinman symmetry.
"""

BETA_ORIENTATIONS: tuple[str, ...] = ("input", "dipole")


def _hyperpolarizability_section(text: str, orientation: str) -> str:
    """Return the property listing printed in one of the two reported frames.

    Gaussian repeats the hyperpolarizability block for the input orientation and for
    the dipole orientation, and a frequency-dependent job prints several response
    blocks inside each. The section runs from the first header in that frame to the
    horizontal rule that closes the frame's listing.
    """
    if orientation not in BETA_ORIENTATIONS:
        raise ValueError(f"orientation must be one of {BETA_ORIENTATIONS}, not {orientation!r}")
    header = f"First dipole hyperpolarizability, Beta ({orientation} orientation)"
    start = text.find(header)
    if start < 0:
        raise ValueError(f"No Beta block was printed in the {orientation} orientation.")
    rule = re.search(r"(?m)^\s*-{20,}\s*$", text[start:])
    return text[start:start + (rule.start() if rule else len(text) - start)]


def _response_subblock(section: str, header: re.Match[str]) -> str:
    """Return one response block, cut at the next ``Beta(`` header.

    A DCSHG job prints ``Beta(0;0,0)``, ``Beta(-w;w,0)`` and ``Beta(-2w;w,w)`` inside
    the same frame and reuses component labels between them, so an unbounded search
    would read a row from the wrong response.
    """
    start = header.end()
    following = re.search(r"(?m)^\s*Beta\(", section[start:])
    return section[start:start + (following.start() if following else len(section) - start)]


def _component_rows(block: str, labels: Iterable[str], label: str) -> dict[str, float]:
    values: dict[str, float] = {}
    for name in labels:
        match = re.search(r"(?m)^\s*" + name + r"\s+(" + DECIMAL_NUMBER_PATTERN + r")\s+", block)
        if not match:
            raise ValueError(f"Component {name!r} is missing from the {label} block.")
        values[name] = _parse_fortran_float(match.group(1))
    return values


def parse_static_beta_components(
    text_or_path: str | Path, orientation: str = "input"
) -> dict[str, float]:
    """Return the printed ``Beta(0;0,0)`` Cartesian components in atomic units."""
    section = _hyperpolarizability_section(_as_text(text_or_path), orientation)
    header = re.search(r"(?m)^\s*Beta\(0;0,0\):", section)
    if not header:
        raise ValueError(f"No Beta(0;0,0) block in the {orientation} orientation.")
    block = _response_subblock(section, header)
    return _component_rows(block, BETA_STATIC_COMPONENT_LABELS, "Beta(0;0,0)")


def parse_shg_beta_components(
    text_or_path: str | Path,
    wavelength_nm: float | None = None,
    orientation: str = "input",
    tolerance_nm: float = 0.2,
) -> tuple[float, dict[str, float]]:
    """Return the fundamental wavelength and the printed ``Beta(-2w;w,w)`` components.

    Passing ``wavelength_nm`` selects the matching block and raises when the job did
    not compute it, so a run at the wrong frequency cannot be read as the requested one.
    """
    section = _hyperpolarizability_section(_as_text(text_or_path), orientation)
    headers = list(
        re.finditer(r"(?m)^\s*Beta\(-2w;w,w\)\s+w=\s*(%s)\s*nm:" % DECIMAL_NUMBER_PATTERN, section)
    )
    if wavelength_nm is not None:
        headers = [m for m in headers if abs(_parse_fortran_float(m.group(1)) - wavelength_nm) <= tolerance_nm]
    if not headers:
        target = "any wavelength" if wavelength_nm is None else f"{wavelength_nm:g} nm"
        raise ValueError(f"No Beta(-2w;w,w) block for {target} in the {orientation} orientation.")
    header = headers[-1]
    block = _response_subblock(section, header)
    return _parse_fortran_float(header.group(1)), _component_rows(
        block, BETA_SHG_COMPONENT_LABELS, "Beta(-2w;w,w)"
    )


def parse_harmonic_frequencies(text_or_path: str | Path) -> list[float]:
    """Return every harmonic frequency in reciprocal centimetres.

    Gaussian prints imaginary modes as negative numbers, so the sign carries the
    saddle-point information and is preserved here.
    """
    text = _as_text(text_or_path)
    values: list[float] = []
    for match in re.finditer(r"(?m)^\s*Frequencies --\s+(.+)$", text):
        values.extend(_parse_fortran_float(item) for item in re.findall(DECIMAL_NUMBER_PATTERN, match.group(1)))
    if not values:
        raise ValueError("No harmonic frequencies were found.")
    return values


@dataclass(frozen=True)
class OptimizationSummary:
    completed: bool
    steps: int


def parse_optimization_summary(text_or_path: str | Path) -> OptimizationSummary:
    text = _as_text(text_or_path)
    return OptimizationSummary(
        completed="Optimization completed" in text,
        steps=len(re.findall(r"(?m)^\s*Step number\s+\d+", text)),
    )
