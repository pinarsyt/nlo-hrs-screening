# Interpretation

The two findings are both necessary. A median factor of 1.78 between the largest and
smallest value a molecule takes across the four levels means an absolute
hyperpolarizability quoted from one level is not transferable: the library median runs
from 293 a.u. at the reference level to 480 a.u. at B3PW91/6-31G(d,p), and B3PW91 puts
the largest value in the library at 47756 a.u. against 25227 a.u. at the reference
level. A rank agreement of at least 0.96 over the same four levels means the order is
transferable. A screening study reports the order, so the order is what has to be
stable, and it is.

The exception is informative. M4 takes values differing by a factor of 121 across the
four levels, from 0.12 a.u. to 14.91 a.u. That is not a failure of the calculation; it
is what happens to a near-vanishing response, where the residual is set by how
completely the functional and the basis set cancel contributions that nearly cancel
exactly. The rank of such a molecule is stable, because it is last everywhere, while
its value is not, and a reader quoting the absolute value of a weak responder from one
level would be quoting noise. This is also the molecule whose amplitude falls at the
fundamental in study 05.

The one place the levels disagree about order is the second and third amplitude, which
the three 6-31G(d,p) levels put as M28 then M12 and the reference level, with diffuse
functions, puts as M12 then M28. The membership of the leading three is unaffected.
That is the resolution limit of this comparison: it supports the leading set, not the
internal order within it.
