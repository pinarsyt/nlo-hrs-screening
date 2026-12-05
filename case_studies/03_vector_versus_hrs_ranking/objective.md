# Objective

## Claim under test

The two reductions of the same hyperpolarizability tensor, the contracted vector
Gaussian prints and the hyper-Rayleigh amplitude obtained from the full Cartesian
tensor, rank the library differently, in the static limit and at the fundamental alike.

## Falsification condition

`run.py` asserts each of the following, and the claim is false if any fails:

- the two measures lead with the same molecule, in the static limit or at 1064 nm;
- their leading three molecules coincide as a set;
- their rank correlation is 1, which would make the two measures interchangeable as
  orderings;
- no molecule changes rank between the two measures.

## Expectation

The two measures are positively correlated but not perfectly, and the leading
candidates differ.

## Finding

The static shortlists share no member: the vector contraction leads with M25, M24, M26
and the HRS amplitude with M27, M12, M28. At the fundamental the vector leads with the
same three and the amplitude with M27, M28, M12. The rank correlation between the two
measures is 0.7442 in the static limit (p = 2.43e-06) and 0.7758 at 1064 nm
(p = 4.76e-07). The largest static rank shift is M22, which the vector places 18th and
the amplitude 4th, a shift of 14 places.
