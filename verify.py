#!/usr/bin/env python3
"""Finite checks for A zero-entropy C^1 diffeomorphism with expanding integral homology. Uses the Python standard library only.

Exact tests of algebra, phase cells, label transport, gains, error bookkeeping.
Float tests of the specified smooth weights and the singular family are marked.
No numerical test proves a topological, smoothness or entropy assertion.
"""
import itertools
import math
from fractions import Fraction as Q

A = ((2, 1), (1, 1))
AM = ((1, -1), (-1, 2))
I = ((1, 0), (0, 1))


def check(ok, msg):
    if not ok:
        raise AssertionError(msg)


def transpose(x):
    return tuple(zip(*x))


def mm(x, y):
    return tuple(tuple(sum(a*b for a, b in zip(row, col))
                       for col in transpose(y)) for row in x)


def trace(x):
    return sum(row[i] for i, row in enumerate(x))


def power(x, n, modulus=None):
    ans = tuple(tuple(int(i == j) for i in range(len(x))) for j in range(len(x)))
    while n:
        if n & 1:
            ans = mm(ans, x)
        x = mm(x, x)
        if modulus:
            ans = tuple(tuple(t % modulus for t in row) for row in ans)
            x = tuple(tuple(t % modulus for t in row) for row in x)
        n //= 2
    return ans


def label(P, n, seed=(3, 5), d=101):
    return tuple(sum(a*b for a, b in zip(row, seed)) % d
                 for row in power(P, n, d))


def blockdiag(items):
    n = sum(map(len, items))
    out = [[0]*n for _ in range(n)]
    i = 0
    for B in items:
        for j, row in enumerate(B):
            out[i+j][i:i+len(B)] = row
        i += len(B)
    return tuple(map(tuple, out))


def polyprod(x, y):
    z = [0]*(len(x)+len(y)-1)
    for i, a in enumerate(x):
        for j, b in enumerate(y):
            z[i+j] += a*b
    return z


def charpoly(x):
    """Newton identities from integer traces, descending coefficients."""
    c, traces, z = [1], [0], x
    for k in range(1, len(x)+1):
        traces.append(trace(z))
        v = -sum(c[i]*traces[k-i] for i in range(k))
        check(v % k == 0, "nonintegral Newton coefficient")
        c.append(v//k)
        z = mm(z, x)
    return c


def homology():
    check(mm(A, AM) == mm(AM, A) == I, "reciprocity")
    for P in (A, AM):
        check(charpoly(P) == [1, -3, 1], "angular characteristic polynomial")
        check(P[0][0]*P[1][1]-P[0][1]*P[1][0] == 1, "torus degree")
    one = ((1,),)
    # Mayer-Vietoris on the caps suspends the two positive torus degrees.
    # Product with the clock, then opposite relative groups.
    W = {0: one, 2: A, 3: one}
    X = [blockdiag([W[j] for j in (i, i-1) if j in W]) for i in range(5)]
    Xinv = [M if i < 2 or i == 4 else
            AM if i == 2 else blockdiag((one, AM)) for i, M in enumerate(X)]
    for T, U in zip(X, Xinv):
        check(mm(T, U) == blockdiag([one]*len(T)), "block inverse")
    all_degrees = X + [()] * 5 + [transpose(U) for U in Xinv[::-1]]
    ranks = list(map(len, all_degrees))
    check(ranks == [1, 1, 2, 3, 1, 0, 0, 0, 0, 0, 1, 3, 2, 1, 1], "ranks")
    check(all_degrees[2] == A and len(all_degrees) == 15, "dimension/degree")
    T = blockdiag(all_degrees)
    predicted = [1]
    for factor in [[1, -1]]*8 + [[1, -3, 1]]*4:
        predicted = polyprod(predicted, factor)
    check(charpoly(T) == predicted, "total characteristic polynomial")
    for n in (1, 2, 3, 7, 19):
        check(sum((-1)**i * trace(power(B, n)) for i, B in enumerate(all_degrees))
              == 0, "clock cancellation in Lefschetz trace")
        check(trace(power(T, n)) == 8 + 4*trace(power(A, n)), "reciprocal traces")
        check(mm(power(A, n), power(AM, n)) == I, "powers")
    print("exact | rank 16, H2 action A, total (x-1)^8 (x^2-3x+1)^4")


def geometry():
    # Numerical constants in the *analytic* tubular radius proof.
    pi_max = Q(22, 7)
    ell = Q(1, 10**6)
    check(6*(2*pi_max)**2 * 9 < 3000, "Hessian constant for the two summands")
    check(6*ell*3000 < Q(4, 3)**2, "immersion and chord margins")
    check(Q(3, 128) < Q(1, 32) and Q(7, 2)/4 < 1, "code size and travel time")
    check(Q(8, 10)/Q(8, 3) < Q(1, 2), "clock derivative with e > 8/3")
    check(Q(15, 4) < 4 and Q(7, 2)-Q(1, 32) > 3, "cap/travel cutoffs")
    print("exact | tube, angular code, read and clock constants")


def cells(breaks):
    """Points and open intervals on R/Z, represented separately."""
    a = sorted({Q(0), Q(1)} | {Q(x) % 1 for x in breaks})
    return sorted(set(a[:-1]) | {(x+y)/2 for x, y in zip(a, a[1:])})


def step(t):
    # True smooth step for floats. Exact combinatorial surrogate for fractions.
    if t <= 0 or t >= 1:
        return 0 if t <= 0 else 1
    if isinstance(t, Q):
        return t
    a = math.exp(-1/t)
    b = math.exp(-1/(1-t))
    return a/(a+b)


def obs(x):
    return step(2*(x+Q(3, 4))) - step(2*(x-Q(1, 4)))


def weights(f):
    return [(j, obs(f+j)) for j in range(-2, 3) if obs(f+j) > 0]


def strengths(f):
    out, enlarged = [], []
    for j in range(-2, 3):
        for i, c in enumerate([Q(-1, 4), Q(1, 4)]):
            d = abs(f+j-c)
            b = step((Q(35, 100)-d)/Q(9, 100))
            z = step((Q(40, 100)-d)/Q(5, 100))
            if z > 0:
                enlarged.append((j, i))
            if b > 0:
                check(z == 1, "read without full auxiliary weight")
                out.append((j, i, b))
    check(len(enlarged) == len(set(i for _, i in enlarged)), "two inputs to one read")
    return out


def phases():
    a = cells([Q(k, 4) for k in (-3, -1, 1, 3)])
    r = cells([Q(k+l*d, 100) for k in (-25, 25) for l in (-1, 1)
               for d in (26, 35, 40)])
    patterns = set()
    count = 0
    for fu, fp, fr in itertools.product(a, a, r):
        early, prep, reads = weights(fu), weights(fp), strengths(fr)
        for samples in (early, prep):
            check(sum(x for _, x in samples) == 1, "translate partition")
            check(len(samples) <= 2 and samples[-1][0]-samples[0][0] <= 1,
                  "observation span")
        check(1 <= len(reads) <= 2 and any(b == 1 for _, _, b in reads), "plateau")
        check(reads[-1][0]-reads[0][0] <= 1, "intervening steps")
        if len(reads) == 2:
            patterns.add((reads[-1][0]-reads[0][0], reads[0][2] == 1, reads[1][2] == 1))
        for P in (A, AM):
            # Different absolute indices exercise both time offsets.
            u0 = 10+early[0][0]
            for jj, _, _ in reads:
                q = 167+jj
                expected = label(P, q-u0)
                contributions = {}
                for pp, beta in prep:
                    p = 85+pp
                    for uu, alpha in early:
                        u = 10+uu
                        n, m = p-u, q-p
                        theta = label(P, n+m, label(P, u-u0))
                        # 1-m at insertion and q-p-1 subsequent gains.
                        key = (theta, 1-m+(q-p-1))
                        contributions[key] = contributions.get(key, 0)+alpha*beta
                check(contributions == {(expected, 0): Q(1)}, "misaligned read")
        count += 1
    check((1, False, True) in patterns and (1, True, False) in patterns
          and (0, True, True) in patterns, "missing overlap types")
    # An asymmetric weak read at 166.445 followed at 167.445 by a full read.
    reads = strengths(Q(445, 1000))
    check([(i, b) for j, i, b in reads] == [(0, Q(1, 2)), (1, 1)], "stress phase")
    check(label(A, 1) == (11, 8) and label(AM, 1) == (99, 7), "label update")
    # Starting precisely at h=0 the ideal half-read ends at h=2, fixed by phi.
    check(4*reads[0][2] == 2 and 2+4*reads[1][2] > Q(7, 2), "polar stress")
    print("exact | %d x %d x %d phase cells = %d triples, both signs, %d overlap types"
          % (len(a), len(a), len(r), count, len(patterns)))
    # Only support, plateau and telescoping identities use the surrogate.
    # Re-evaluate the genuine smooth weights independently.
    for j in range(4097):
        f = j/4097.0
        check(abs(sum(y for _, y in weights(f))-1) < 2e-14, "smooth partition")
        rr = strengths(f)
        check(1 <= len(rr) <= 2 and max(v for _, _, v in rr) == 1, "smooth plateau")
    print("float | smooth weights at 4097 phases")


def estimates():
    # Check coefficients after D=10+d, m=1+t or n=1+t, c0=50+h.
    # Each slack here is multi-affine on the nonnegative orthant.
    def coeffs(f):
        return [f(0, 0), f(1, 0)-f(0, 0), f(0, 1)-f(0, 0),
                f(1, 1)-f(0, 1)-f(1, 0)+f(0, 0)]

    upper = lambda d, t: 200*(10+d)*(2+t) - ((10+d)*(41+t)+100)
    lower = lambda d, t: 200*(10+d)*(2+t) - ((11+d)*(1+t)+2*(10+d)+56)
    margin = lambda d, h: (3*(50+h)-17)*200*(10+d)+100*(50+h)-16
    for f in (upper, lower, margin):
        check(min(coeffs(f)) >= 0 and f(0, 0) > 10, "negative delay slack")
    check(margin(0, 0) == 270984, "worst gain exponent")
    check(Q(1, 2**10)+Q(1, 32) < Q(1, 4), "identity ball")
    check(Q(1, 16)+Q(22, 7*32) < Q(1, 4), "radial integral")
    check(Q(17, 32) < 1 and Q(8, 128) <= Q(1, 8), "range and polar radii")
    # At most three operations after E_0, normalized by C^4 eta.
    check(sum(Q(1, 2**k) for k in range(4)) < 2, "geometric error")
    check(Q(7, 2)-2*Q(2, 128) > 3, "north cap margin")
    check(Q(5, 4)/4 < Q(1, 2) and Q(1, 128)*8 < Q(1, 8), "linear core")
    # Tail of the differentiated majorant at the endpoint ratio 1/2.
    partial = Q(0)
    for m in range(1, 257):
        partial += Q(m+1, 2**(m-1))
        check(partial+Q(2*m+6, 2**m) == 6, "majorant tail")
    for D in (10, 40, 1001):
        J = 200*D
        for n in (71, 100, 101, 1000, 2**40):
            for m in (max(1, (n+J-1)//J-1), J*(n+1)):
                check(n <= J*(m+1) and m <= J*(n+1), "delay endpoints")
                check(n+m+1 <= (J+1)*(m+1), "derivative exponent")
                c0 = n-16
                check(-(4*J+100)*c0+16+m <= -10, "old register")
                for P in (A, AM):
                    check(label(P, n+m) == label(P, m, label(P, n)), "long transport")
    print("exact | delay inequalities, gain exponents, 256 tails, overlap error bound")



def bump(t, centre):
    u = (t-centre)/10.0
    return math.exp(-u*u/(1-u*u)) if abs(u) < 1 else 0.0


def long_delay(xi, log_eta=-24):
    """A projected trajectory on the south side, with r(50+xi)=1.

    Prior heights are the unique iterated inverse heights, so r>3/2
    until this first loss. From 50+xi to the second wait we only need
    log_2(r/delta) until it reaches 0 in the f_1 region. Thereafter d=1
    for the rest of that wait. No need to compute subnormal radii.
    The test value of eta illustrates the clock, not a geometric C bound.
    """
    t, j = 50.0+xi, 50
    log_d = 7-log_eta
    escaped = False
    samples = [(i, i+xi) for i in range(14)]
    while t < 171:
        if 82 < t < 88 or 164 < t < 170:
            samples.append((j, t))
        if t < 60:
            # r <= 1. Stable expression for the clock increment.
            u = (t-50)/10
            speed = -math.expm1(-u*u/(1-u*u))
        elif 120 < t < 140:
            d2 = 1.0 if escaped else 2.0**min(0.0, 2*log_d)
            speed = 1-bump(t, 130)*(1-step(d2))
        else:
            speed = 1.0
        t += speed
        j += 1
        if not escaped:
            # Narrow smooth shoulders on (117,118) and (142,143).
            s = step(t-117.0)*step(143.0-t)
            if s > 0:
                check(log_d < 0, "too large for pole expansion model")
            log_d += 3*s-2
            if 118 <= t <= 140 and log_d >= 0:
                escaped = True
        check(j < 300000, "sample failed to leave the waits")
    check(escaped, "no polar escape in stress case")
    early = [(j, obs(t-10)) for j, t in samples if obs(t-10) > 0]
    prep = [(j, obs(t-85)) for j, t in samples if obs(t-85) > 0]
    reads = [(j, i, step((0.35-abs(t-c))/0.09)) for j, t in samples
             for i, c in enumerate((166.75, 167.25)) if abs(t-c) < 0.35]
    check(abs(sum(b for j, b in early)-1) < 1e-12, "early stress weights")
    check(abs(sum(b for j, b in prep)-1) < 1e-12, "prep stress weights")
    check(len(reads) in (1, 2) and max(b for j, i, b in reads) == 1, "stress read")
    for (u, _), (p, _), (q, _, _) in itertools.product(early, prep, reads):
        D = 10-log_eta
        n, m = p-u, q-p
        check(m <= D*(n+40)+100 and n <= (D+1)*m+2*D+56, "stress comparison")
    return prep[0][0]-early[0][0], reads[0][0]-prep[0][0]


def singular():
    counts = [long_delay(1/2**i) for i in range(1, 9)]
    for (n, m), (n1, m1) in zip(counts, counts[1:]):
        check(n1 > n and m1 > m, "delay sequence")
    print("float | singular family, (n,m) at phases 2^(-1) through 2^(-8):", counts)


def finite_register():
    # Independent stepwise calculation in the linear range using modest
    # rational gains. The very large gain of (17) is tested by exponents.
    for L in (2, 3, 13):
        for m in (2, 3, 11, 67, 151):
            for beta in (Q(0), Q(1, 7), Q(1, 2), Q(1)):
                v = Q(1, L**(m+10))
                x = Q(3, 128)
                for j in range(m):
                    v *= L
                    check(abs(v) < Q(1, 4), "would saturate before input")
                    if j < 2:
                        v += (beta if j == 0 else 1-beta)*x/L**(m-j-1)
                    check(abs(v) < Q(1, 4), "left linear range after input")
                check(v-x == Q(1, L**10), "one-step insertion offset")
    print("exact | 60 stepwise two-write register trajectories")


def main():
    homology()
    geometry()
    phases()
    estimates()
    finite_register()
    singular()
    print("PASS | finite checks only; smooth realization and entropy are analytic")


if __name__ == "__main__":
    main()

