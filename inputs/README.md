# Gaussian input files

Every input in `gaussian/` is reconstructed from the Gaussian output it produced. Gaussian echoes the Link 0 directives, the route section, the title card, the charge state and the input geometry of each job, so the input tree is rebuilt by `scripts/05_regenerate_inputs.py` rather than retyped.

## Layout

The tree mirrors `data/raw/`, with a path-safe method slug in place of the basis-set notation:

```
gaussian/optimization/B3PW91_6-31Gdp/M1.gjf
gaussian/frequency/B3PW91_6-31Gdp/M1.gjf
gaussian/static/B3PW91_6-31Gdp/M1.gjf
gaussian/static/CAM-B3LYP_6-31Gdp/M1.gjf
gaussian/static/CAM-B3LYP_6-31plusGdp/M1.gjf
gaussian/static/M06-2X_6-31Gdp/M1.gjf
gaussian/td_dft/CAM-B3LYP_6-31plusGdp/M1.gjf
gaussian/dynamic_shg/1064nm/CAM-B3LYP_6-31plusGdp/M1.gjf
```

Thirty inputs per directory, 240 in total. `input_manifest.csv` records the stage, the level of theory, the route written, the archived output each input was recovered from, and the provenance note.

## Geometries

`geometries/optimized_xyz/` carries the converged structure of the B3PW91/6-31G(d,p) frequency stage, taken from the final standard orientation of `data/raw/frequency/B3PW91_6-31G(d,p)/M*.out`. That stage re-optimizes before computing the Hessian, and it is the structure the static, TD-DFT and SHG jobs were run on: their echoed input geometries agree with it to 10⁻⁵ Å, the printed precision. The measured agreement over the library is 1.5 × 10⁻⁶ Å in global plane RMSD, recorded in `case_studies/07_input_and_geometry_provenance/`.

Twenty-eight of the thirty molecules re-optimized at the tight criterion or tighter: 26 at `Opt=(Tight,MaxCycle=200)`, M12 at the same criterion with `SCF=QC`, and M22 at `Opt=(VeryTight,CalcFC,MaxCycles=512,MaxStep=5)`. M25 and M28 re-optimized at Gaussian's default criterion, `Opt=(MaxCycle=500)`, with `SCF=QC`; their deposited geometries are the converged structures of those jobs, and they are still the structures their own property jobs were started from. `data/raw/file_manifest.csv` records the route of every job.

The preceding plain optimization stage is a different structure. Over the library its global plane RMSD differs from the frequency-stage structure by up to 0.2333 Å, with a median difference of 0.1055 Å, so the deposited geometry is the frequency-stage one, and the geometric descriptors in `data/processed/` are computed from it.

Each regenerated input nevertheless carries the geometry echoed in its own output, so every input reproduces the job that produced it exactly.

## Recorded deviations

1. **`geom=connectivity` is dropped from the optimization inputs.** The keyword makes Gaussian read a bond-order block after the geometry, and that block is not echoed in the output, so it cannot be recovered. The regenerated inputs carry the Cartesian geometry alone, which drives the same optimization. The manifest records the drop for all 29 inputs affected.

2. **Four molecules ran a route of their own.** M22's archived optimization output ran `Opt=(VeryTight,CalcFC,MaxCycles=512,MaxStep=5) Freq` under `SCF=(QC,MaxCycle=512)` rather than the plain `opt` route used for the other 29 molecules, and it ran the same route at the frequency stage. At the frequency stage M12 used `SCF=QC` at the tight criterion, and M25 and M28 used the default criterion with `SCF=QC`. Each regenerated input carries its own molecule's route; the eleven distinct routes in the archive are all recorded in `data/raw/file_manifest.csv`.

## The read-in frequency

The dynamic SHG inputs end with the fundamental frequency that `CPHF=RdFreq` reads, `0.0428226997` a.u., obtained from 45.56335252 / 1064. Gaussian echoes the value it used to six decimals as `0.042823`, which agrees.

## Running a Gaussian input

```bash
g16 < inputs/gaussian/dynamic_shg/1064nm/CAM-B3LYP_6-31plusGdp/M1.gjf > M1.out
```

`slurm_templates/gaussian_single_job.slurm` submits one input; `slurm_templates/submit_all_inputs.sh` walks every stage in dependency order. Both should be adapted to the local cluster module and Gaussian installation.
