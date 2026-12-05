# Objective

## Claim under test

Every deposited Gaussian input is exactly what the parser reconstructs from the output
that job produced, every route the archive ran is recorded in the manifest, and the
deposited geometry is the structure the property jobs were started from rather than the
output of the preceding plain optimization.

## Falsification condition

`run.py` asserts each of the following, and the claim is false if any fails:

- any deposited input differs from the input rebuilt out of its own output;
- any of the thirty SHG inputs lacks the read-in fundamental frequency;
- no input records a dropped route keyword, which would mean the documented deviation
  is not in the manifest;
- a route found in the archive is absent from `data/raw/file_manifest.csv`, which would
  make the manifest an incomplete record of what ran;
- the deposited geometry and the geometry echoed by the property job differ in global
  plane RMSD by as much as the printed coordinate precision of 1e-5 angstrom, which
  would mean the shape descriptors describe a different structure from the response;
- the plain optimization stage and the deposited geometry differ by 0.2 angstrom or
  less in global plane RMSD, in which case the two stages would be interchangeable and
  the choice of stage would not need recording.

## Expectation

All 240 inputs match; the only route deviations are the dropped connectivity keyword
and M22's own optimization route.

## Finding

All 240 deposited inputs are byte-identical to the reconstruction. 29 inputs record the
dropped `geom=connectivity` keyword and all 30 SHG inputs carry 0.0428226997 a.u.

The expectation about the routes was wrong. The archive ran eleven distinct routes, all
eleven recorded in the manifest, and the deviations are not confined to M22. The
optimization stage ran two routes, 29 molecules on the plain `opt` route and M22 on its
own. The frequency stage ran four: 26 molecules at `Opt=(Tight,MaxCycle=200)` with
`SCF=(Tight,XQC)`, M12 at the same convergence with `SCF=QC`, M22 at
`Opt=(VeryTight,CalcFC,...)`, and M25 and M28 at `Opt=(MaxCycle=500)`, which is
Gaussian's default convergence criterion rather than the tight one. The six static,
TD-DFT and SHG levels each ran a single route for all thirty molecules.

The deposited geometry agrees with the geometry echoed by the property job to 1.50e-06
angstrom in global plane RMSD. The plain optimization stage differs from it by 0.2333
angstrom at most, for M30, with a median difference of 0.1055 angstrom.
