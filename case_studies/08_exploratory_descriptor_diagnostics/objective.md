# Objective

## Claim under test

The descriptor diagnostics are exploratory. The ridge fit is a diagnostic of how much
of the response the descriptors account for, not a predictive model, and the pooled
rank associations do not transfer to the individual families.

## Falsification condition

The claim fails in either direction, and `run.py` asserts both edges:

- a leave-one-out Q2 above 0.9 would make the ridge fit a predictive model, and
  describing it as exploratory would be understating it;
- every family-resolved coefficient falling within 0.2 of the pooled coefficient would
  mean the pooled trend describes each family, and the family-resolved table would
  carry no information beyond the pooled row;
- the dipole association never changing sign across families and measures would make
  the per-family breakdown a matter of magnitude only.

## Expectation

The pooled association between the orbital gap and the hyper-Rayleigh amplitude,
rho = -0.930 over the library, holds within each family of ten.

## Finding

It does not. Within the families the same coefficient is -0.370 (p = 0.293), -0.976
(p = 1.47e-06) and -0.564 (p = 0.090), a spread of 0.606 with no sign change. The
dipole association does change sign: pooled it is +0.560 against the amplitude, and
within the third family it is -0.648 (p = 0.043) against the amplitude while remaining
+0.794 (p = 0.006) against the vector contraction.

The ridge fit reproduces the documented diagnostics: leave-one-out MAE 0.52166 log10
units, Q2 0.59888, predicted R2 0.59989, at alpha = 10 on the six standardized
descriptors. The first two principal components of the gap, dipole and optical
descriptors account for 74.2 and 20.4 per cent of the variance.
