# 06 Figure output formats and marker sizing

The study redraws all sixteen figures into a temporary directory, counts the files
written per figure, reads the resolution back out of each PNG and the compression tag
out of each TIFF, and records the marker-size argument of every scatter call made while
drawing. The deposited figures under `results/figures/` are not touched.

It validates claim C9 (each figure is written as a 600 dpi PNG, an LZW-compressed TIFF
and editable PDF and SVG versions, and scatter plots use a single marker size so that
point area never encodes a second variable).

Run it with:

```bash
python case_studies/06_figure_output_formats/run.py
```
