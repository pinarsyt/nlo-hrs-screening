# 07 Provenance of the regenerated inputs and of the deposited geometries

The study rebuilds all 240 Gaussian inputs from the outputs they produced and compares
each one against the deposited file in `inputs/gaussian/`, in memory, without writing
into the input tree. It then reports the distinct routes the archive actually ran per
stage, naming the molecules in every minority group, and measures the deposited
geometry against two other frames of the same molecules.

It validates claim C10 (the inputs are reconstructed from the archived outputs rather
than retyped, with recorded deviations, and the SHG inputs carry the read-in
fundamental frequency) and claim C11 (the deposited geometry is the structure the
property jobs were run on, and the preceding plain optimization is a different
structure).

Run it with:

```bash
python case_studies/07_input_and_geometry_provenance/run.py
```
