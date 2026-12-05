# Interpretation

The three checks fail in different ways, which is why all three are run. Agreement
between the closed form and the quadrature is at the level of double-precision
round-off, 1.6e-15, and tests the contraction; it cannot detect an error shared by both
routes, because both consume the same reconstructed tensor. The orientation check tests
the reconstruction: the amplitude and the ratio are rotational invariants, so the
tensors built from the input-orientation rows and from the dipole-orientation rows must
agree, and they do to 4.6e-06, which is the floor set by the six-figure precision of
the printed components rather than by the arithmetic. The printed-vector check tests the
label-to-index mapping against a number Gaussian computed independently, and its
residual, 2.2e-05 of the largest component, is larger than the other two because that
vector is a sum of nine printed six-figure numbers whose leading terms frequently
cancel. The analytic limits are the only absolute anchor among the four, since they do
not involve the archive at all.

The Kleinman measurement sets the cost of the approximation this analysis declines to
make. The departure of the 1064 nm tensors from full permutation symmetry reaches 2.09
per cent of the tensor norm, with a median of 0.17 per cent. Imposing Kleinman symmetry
on a tensor whose asymmetry is two per cent of its own norm would discard a real part
of the frequency-dependent response for the molecules where the dispersion is largest,
which are the molecules a screening study is most interested in.
