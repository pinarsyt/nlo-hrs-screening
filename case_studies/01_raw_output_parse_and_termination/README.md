# 01 Parse of the deposited Gaussian archive

The study reads every one of the 240 Gaussian outputs under `data/raw/`, checks that
each terminated normally and carries the section the pipeline reads from it, and
reports the harmonic-frequency census of the library. It validates claim C1 (every
derived value comes from the deposited outputs, read on every run), claim C2 (all 240
outputs are complete and no molecule sits at a saddle point) and claim C3 (the archive
is 30 molecules across eight stage-and-level combinations).

It is also the scale case for this deliverable: the 240 files are 210.8 MB in total,
the largest single output is 17.3 MB, and the run is the full archive rather than a
sample.

Run it with:

```bash
python case_studies/01_raw_output_parse_and_termination/run.py
```
