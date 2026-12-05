# Objective

## Claim under test

Every figure the pipeline draws is written in all four formats at the stated
resolution and compression, and no scatter plot encodes a variable in the area of its
markers.

## Falsification condition

`run.py` asserts each of the following, and the claim is false if any fails:

- the number of figures written differs from the number of stems declared;
- any figure is missing one of its four formats;
- any PNG is written at a resolution other than 600 dpi;
- any TIFF carries a compression tag other than 5, which is LZW;
- any scatter call passes a per-point array as the marker size, which would let point
  area carry a second variable;
- any scatter call passes no size at all, which would leave the marker at the library
  default rather than at the figure's own constant;
- a scalar marker size reaches a scatter call that is not one of the three named
  constants.

## Expectation

Sixteen figures, four files each, 600 dpi, LZW, and no array-valued marker size.

## Finding

Sixteen stems declared and sixteen written, 64 files in total, none missing. Every PNG
reads back as 600 by 600 dpi and every TIFF carries compression tag 5. Of the 81
scatter calls made while drawing, none passes an array and none omits the size; the
three distinct scalar values are 29 and 38 square points, the single-column and
wide-figure marker constants, and 70 square points, the open ring drawn around a
called-out marker.
