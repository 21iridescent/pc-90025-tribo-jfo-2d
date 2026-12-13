"""Proposed K=6 continuum bounds. See bounds.md for the reduction and credits."""
import hashlib
import json
from fractions import Fraction as Q
from math import comb, isqrt, lcm
from pathlib import Path

S = 10**10
LOW, HIGH = Q(11, 10), Q(23, 10)
EDGES = [LOW + Q(i, 40) for i in range(49)]


def height_rows(left, right):
    """Clear denominators after h=(left+right*z)/(1+z), z >= 0."""
    rows = []
    for i in range(7):
        # Coefficients of z^i in (left+right*z)^j (1+z)^(6-j).
        coeffs = [sum(comb(j, k)*left**(j-k)*right**k*comb(6-j, i-k)
                      for k in range(min(i, j)+1)) for j in (0, 1, 2, 3, 6)]
        scale = lcm(*(v.denominator for v in coeffs))
        rows.append(tuple(int(v*scale) for v in coeffs))
    return rows


def crossing_mass(left, right):
    peak = max(left, min(Q(7, 4), right))
    radius = isqrt(int(10**12*(peak-1)*(Q(5, 2)-peak))) + 1
    return Q(7*10**6*(right-left)*S // (132*radius), S)


def bound(data, mu):
    lam = Q(1, 120)/mu if mu else Q(0)
    alpha, beta, e = (Q(v, 10**7) for v in data["global"])
    g, b, slopes = [[Q(v, 10**7) for v in data[name]] for name in ("g", "b", "slope")]
    A, B = alpha + e + 3*lam, beta + 3*lam
    D, C = A*B - e*e/4, A+B-e
    if min(A, D, C) <= 0 or min(slopes) < 0 or g[0] != 0:
        raise ValueError("Inadmissible multipliers")

    def corner(d, w, T, slope, G, offset, floor, intervals):
        # Coefficients in degrees 0,1,2,3,6 after multiplying the envelopes by h³.
        polys = [(0, -lam*floor, 0, 0, 0)]
        for sign in (-1, 1):
            z = sign*w*slope-offset
            polys.append(((B*d*d-e*d*T+A*(T*T+z*z))/(4*D), A*z*beta/(2*D),
                          A*beta**2/(4*D)-lam, G*(e*T-2*B*d)/(4*D), B*G*G/(4*D)))
            u, v = z+(beta-alpha)*floor/2, (alpha+beta)/2
            polys.append((((d-T)**2+u*u)/(4*C), u*v/(2*C)-lam*floor/2,
                          v*v/(4*C)-lam/2, G*(T-d)/(2*C), G*G/(4*C)))
        integers = []
        for poly in polys:
            scale = lcm(*(x.denominator for x in poly))
            integers.append((*[int(x*scale)*S for x in poly], scale))

        def upper(rows):
            # Round each signed ratio upward, including negative friction bounds.
            return max(-((-p*i-q*j-r*k-s*l-t*m)//(scale*l))
                       for i, j, k, l, m in rows for p, q, r, s, t, scale in integers)

        return [upper(rows) for rows in intervals]

    bins = list(zip(EDGES, EDGES[1:]))
    crossing = [height_rows(Q(1), Q(5, 2))] + [height_rows(l, r) for l, r in bins]
    short = [height_rows(Q(1), HIGH)]
    tall = [height_rows(LOW, Q(5, 2))]
    masses = [crossing_mass(l, r) for l, r in bins]
    total = T = Q(0)
    for i, slope in enumerate(slopes):
        for k in (i, i+1):
            d = Q(k, 100)
            if k == i+1:
                T += slope/100
            cases = [
                (g[k], b[k], Q(1), crossing),
                (g[k]+d/45, b[k]-(Q(1, 300) if mu else 0), Q(1), short),
                (max(d/16, g[k]-d/32), b[k]+Q(1, 40), LOW, tall),
            ]
            estimates = []
            for G, offset, floor, intervals in cases:
                cols = [corner(d, Q(j, 80), T, slope, G, offset, floor, intervals)
                        for j in range(21)]
                average = Q(sum(c[0]*(1 if j in (0, 20) else 2)
                                for j, c in enumerate(cols)), 40)
                if intervals is crossing:
                    for j, mass in enumerate(masses, 1):
                        deficit = max(0, min(c[0]-c[j] for c in cols))
                        average -= mass*deficit
                estimates.append(average)
            total += max(estimates)
    return 120*total/(100*S)


if __name__ == "__main__":
    raw = Path(__file__).with_name("multipliers.json").read_bytes()
    if hashlib.sha256(raw).hexdigest() != "9b7a965cd52c77911385e1e56b91b4027d6d8c011ea7c27632222efaf8fa60d3":
        raise ValueError("Expected the pinned multiplier table from #671")
    table = json.loads(raw)
    load = bound(table["load"], 0)
    friction = bound(table["friction"], Q(183, 500))
    print("Load upper bound", load)
    print("Load minus (500/183) times friction upper bound", friction)
    if load > Q(1574316, 10**6) or friction >= 0:
        raise ArithmeticError("Claimed bounds were not established")
