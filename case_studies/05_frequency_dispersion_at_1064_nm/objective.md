# Objective

## Claim under test

The 1064 nm response is computed at the frequency the analysis says it is, at the same
level as the static reference, and resonance enhancement raises the hyper-Rayleigh
amplitude for all but one of the thirty molecules.

## Falsification condition

`run.py` asserts each of the following, and the claim is false if any fails:

- any output reports a fundamental outside 1064 nm plus or minus 0.2 nm, which would
  mean a dispersion factor divides responses computed at different frequencies;
- the number of molecules whose amplitude rises is not 29 of 30;
- the molecule whose amplitude falls is not M4;
- the vector factor rises for every molecule, which would contradict the measured
  exception;
- the static and the 1064 nm amplitude rank the library identically, or the two
  enhancement factors do, either of which would make the frequency-dependent
  calculation redundant.

## Expectation

Both measures are enhanced at the fundamental for nearly every molecule, the amplitude
has one exception, and the enhancement is not uniform.

## Finding

Every output reports the fundamental as 1064.0 nm and echoes the perturbation frequency
as 0.042823 a.u. against the 0.0428226997 a.u. the inputs read in. The vector factor
has a median of 2.868 and runs from 0.934 to 4.588; the amplitude factor has a median
of 2.661 and runs from 0.966 to 3.549. Each measure rises for 29 of the 30 molecules,
but the exception is not the same molecule: the amplitude falls for M4 and the vector
falls for M20. The static order survives the change of frequency with rank agreements
of 0.9422 for the vector and 0.9893 for the amplitude, while the two enhancement
factors agree with each other at only 0.5702.
