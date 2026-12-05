# Objective

## Claim under test

Changing the functional or adding diffuse functions moves the absolute
hyperpolarizability substantially while leaving the order of the library intact, so the
ranked analysis reported at the reference level is not an artefact of that level.

## Falsification condition

`run.py` asserts each of the following, and the claim is false if any fails:

- the median per-molecule ratio between the largest and smallest value across the four
  levels is below 1.5, in which case there is no magnitude sensitivity to reconcile and
  the claim is vacuous;
- any pairwise rank agreement between two levels falls to 0.9 or below, for either
  response measure, in which case a single-level ranking could not be reported;
- any pairwise rank agreement fails to reach p < 1e-10;
- the leading three molecules by amplitude differ in membership between levels.

## Expectation

Magnitudes differ by roughly a factor of two; every pairwise rank agreement stays above
0.9; the leading three are the same three everywhere.

## Finding

The median per-molecule ratio across the four levels is 1.78, with a smallest of 1.26
and a largest of 120.77 for M4. The smallest pairwise rank agreement is 0.9635 for the
vector contraction and 0.9862 for the amplitude, with largest p values of 1.45e-17 and
2.03e-23. The leading three by amplitude are M27, M28 and M12 at every level; their
membership is identical at all four levels and their order differs at one, the
reference level, which interchanges M28 and M12.
