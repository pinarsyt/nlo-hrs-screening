# Objective

## Claim under test

Every number in the repository is parsed from the deposited Gaussian outputs on each
run, and the archive supports that: all 240 outputs terminate normally, each carries
the section its stage is read for, and no molecule in the library has an imaginary
harmonic mode.

## Falsification condition

The claim is false if any of the following holds, and `run.py` asserts each one:

- fewer or more than 240 outputs are found where the level records say they are;
- any output lacks `Normal termination of Gaussian`, or carries `Error termination`;
- any output is missing the section its stage is read for, so the parser raises
  instead of returning a value;
- any molecule has a negative harmonic frequency, which would place it at a saddle
  point rather than a minimum, making its response a response of the wrong structure.

## Expectation

All 240 outputs parse and terminate normally; no imaginary modes.

## Finding

240 of 240 outputs terminate normally and carry their section. The library has no
imaginary mode; the lowest harmonic frequency over the 30 molecules is 0.43 cm-1 and
the highest is 3865.76 cm-1.
