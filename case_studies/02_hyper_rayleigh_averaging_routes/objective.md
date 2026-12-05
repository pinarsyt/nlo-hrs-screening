# Objective

## Claim under test

The hyper-Rayleigh amplitude and the depolarization ratio reported in the processed
tables are correct reductions of the printed Cartesian tensor, and the frequency-
dependent tensor keeps the asymmetry the calculation produced instead of being forced
into the Kleinman limit.

## Falsification condition

`run.py` asserts each of the following, and the claim is false if any fails:

- the closed form and the product quadrature disagree by more than 1e-12 relative on
  any of the 150 blocks, which would mean the analytic contraction is wrong;
- the tensor printed in the input orientation and the tensor printed in the dipole
  orientation give amplitudes or ratios differing by more than 1e-4 relative, which
  would mean the component labels were read in the wrong frame;
- the vector Gaussian prints in the same block is not recovered from the component rows
  to 1e-4 of the largest component, which would mean the label-to-index mapping is
  wrong;
- a static tensor departs from full permutation symmetry, or a 1064 nm tensor does not;
- the contraction misses the depolarization ratio of the one-dimensional rod (5), the
  purely dipolar tensor (9) or the planar octupolar tensor (3/2).

## Expectation

The two numerical routes agree to round-off, the two printed frames agree to the
precision of the printed components, and the frequency-dependent tensors are measurably
not Kleinman symmetric.

## Finding

All 150 blocks pass all three checks. Closed form against quadrature: largest relative difference
below 1e-12 (round-off; 1.6e-15 with the pinned NumPy). Input against dipole orientation: 4.596e-06. Printed vector
against reconstruction: 2.179e-05. The static tensors are symmetric to round-off (below
1e-12 of their norm). The 1064 nm tensors depart from full permutation symmetry by between
2.863e-05 and 2.088e-02 of the tensor norm, with a median of 1.655e-03. The three
analytic limits are reproduced to 1e-12.
