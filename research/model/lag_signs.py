"""Quartic sign certificate for the two fixed local examples, no rate sweep."""
from fractions import Fraction
from itertools import permutations
from numpy.polynomial import Polynomial as Poly
from relaxation import stability, np, L, DS, CP_DA, CP_V, S, CL


def determinant(m):
    total = Poly([Fraction(0)])
    z = Poly([Fraction(0),Fraction(1)])
    for ids in permutations(range(4)):
        inversions = sum(x>y for j,x in enumerate(ids) for y in ids[j+1:])
        term = Poly([Fraction((-1)**inversions)])
        for i,j in enumerate(ids):
            term *= (z if i==j else 0)-Fraction(m[i,j])
        total += term
    return total.coef[::-1]


def coefficients(case,H):
    # Freeze inputs at their binary64 values. Form the rank-one term exactly.
    base = stability(case,H,np.inf)
    mixed = base.astype(object)
    scale = Fraction(float(L/(CP_DA+CP_V*S+CL*.001)))
    for i,j in np.ndindex(4,4):
        mixed[i,j] = Fraction(float(base[i,j]))
    for i,sign in [(1,-scale),(3,Fraction(1))]:
        mixed[i,1] += sign*Fraction(float(DS))
        mixed[i,3] -= sign
    start = determinant(base)
    stop = determinant(mixed)
    return [Poly([u,v-u]) for u,v in zip(start[1:],stop[1:])]


def certify(case,H):
    a,b,c,d = coefficients(case,H)
    h2 = a*b-c
    h3 = h2*c-a*a*d
    if all(min(p.coef)>0 for p in (a,h2,h3,d)):
        return 'decay'
    if max(d.coef)<0:
        return 'growth'
    return 'inconclusive'


if __name__=='__main__':
    for case,H in [('steady',.15),('wave',.30)]:
        print(case,H,certify(case,H))
