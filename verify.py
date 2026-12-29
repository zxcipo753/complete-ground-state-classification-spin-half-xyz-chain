"""Finite consistency tests for the two-sided spin-half XYZ chain.
The tests do not decide infinite-volume convergence, purity or spectral gaps.
Run with OMP_NUM_THREADS=1 python3 -I -B verify.py.
"""
from fractions import Fraction as Q
import cmath
from itertools import product
from math import (cos, cosh, exp, expm1, fsum, gcd, log, pi, sin, sinh, sqrt,
                  tanh)


def check(value, note):
    if not value:
        raise ArithmeticError(note)


def near(x, y, tol=2e-10):
    check(abs(x-y) <= tol*max(1, abs(x), abs(y)), (x, y))


def trp(a):
    return list(map(list, zip(*a)))


def mm(a, b):
    # integer sparse rows
    out = []
    for r in a:
        v = [0]*len(b[0])
        for i, x in enumerate(r):
            if x:
                for j, y in enumerate(b[i]):
                    if y:
                        v[j] += x*y
        out.append(v)
    return out


def scale(x, a):
    return [[x*y for y in row] for row in a]


def kron(a, b):
    return [[u*v for u in r for v in s] for r in a for s in b]


def trace_power(a, k):
    v = a
    for _ in range(k-1):
        v = mm(v, a)
    return sum(row[i] for i, row in enumerate(v))


def bit(x, i):
    return (x >> i) & 1


def gate(A, B, D):
    # columns (left,down), rows (right,up), both lexicographic
    return [[1, 0, 0, B], [0, D, A, 0], [0, A, D, 0], [B, 0, 0, 1]]


def row(n, g, seam=0):
    r = [[0]*(1 << n) for _ in range(1 << n)]
    for left in (0, 1):
        states = [(left, 0, 0, 1)]
        for i in range(n):
            nxt = []
            for carrier, down, up, value in states:
                for incoming in (0, 1):
                    for out in range(4):
                        e = g[out][2*carrier+incoming]
                        if e:
                            nxt.append((out//2, down+(incoming << i),
                                        up+((out % 2) << i), value*e))
            states = nxt
        for c, d, u, v in states:
            if c == left ^ seam:
                r[u][d] += v
    return r


def critical(t, r):
    # t=tan(l), r=tan(lz); at t=0 the second argument is z
    if t:
        A, B = (t-r)/(t*(1+t*r)), r/t
        D = t*t*A*B
    else:
        A, B, D = 1-r, r, Q(0)
    check(A+B+D == 1, "critical plane")
    den = 1
    for q in (A, B, D):
        den = den*q.denominator//gcd(den, q.denominator)
    return [[int(q*den) for q in line] for line in gate(A, B, D)]


def spin_energy(n, u, p):
    # H_N in (18), integer-scaled. Twist by X acting on one seam end.
    d = u.denominator
    h = [[0]*(1 << n) for _ in range(1 << n)]
    for x in range(1 << n):
        for i in range(n):
            j = (i+1) % n
            sign = 1-2*(bit(x, i) ^ bit(x, j) ^ (p if j == 0 else 0))
            h[x][x] -= d*sign
            h[x ^ (1 << i) ^ (1 << j)][x] -= d-u.numerator*sign
    return h


def swap_jet(n, u, p):
    # Insert the given local first derivatives in units of b, scaled by
    # the denominator of u. The scalar e^{-F} is omitted throughout.
    d = u.denominator
    a = [[0]*(1 << n) for _ in range(1 << n)]
    for x in range(1 << n):
        for h, i, f in product(range(2), range(n), range(2)):
            c, y, coef = h, 0, 1
            for j in range(n):
                v = bit(x, j)
                if j == i:
                    diff = c ^ v
                    coef = (d-u.numerator*(1-2*diff)) if f else -2*d*diff
                    c, v = c ^ f, v ^ f
                y |= c << j
                c = v
            if c == h ^ p:
                a[y][x] += coef
    return a


def ring_tests():
    jets, comm, rot = 0, 0, 0
    for t in map(Q, [0, Q(1, 2), 1, 2]):
        u = (t*t-1)/(t*t+1)
        gates = [critical(t, (t or 1)*frac) for frac in (Q(1, 3), Q(3, 7))]
        for p, n in product((0, 1), (4, 6)):
            a, b = [row(n, g, p) for g in gates]
            gt = [gates[0][1][2], gates[0][0][3], gates[0][1][1]]
            check(trp(a) == row(n, gate_int(*gt, gates[0][0][0]), p),
                  "crossing")
            s = row(n, gate(1, 0, 0), p)
            h = spin_energy(n, u, p)
            ht = [r[:] for r in h]
            for j in range(1 << n):
                ht[j][j] += n*u.denominator
            check(mm(swap_jet(n, u, p), trp(s)) == scale(-1, ht),
                  ("shift-removed insertion for H_{N,p} + N I", n, p, u))
            jets += 1
            for l, r in ((a, b), (a, trp(a)), (b, h), (a, s)):
                check(mm(l, r) == mm(r, l), ("commuting rows", p, n, u))
                comm += 1
        for g in gates:
            check(trace_power(row(4, g), 6) == trace_power(row(6, g), 4),
                  "rotation including non-symmetric row")
            rot += 1
    print("exact: %d shift-removed insertions for H_{N,p} + N I (given local "
          "derivatives in units of b), %d commutators, %d rotations"
          % (jets, comm, rot))


def gate_int(A, B, D, unit):
    return [[unit, 0, 0, A], [0, D, B, 0],
            [0, B, D, 0], [A, 0, 0, unit]]


def midpoint_gauge():
    # Both vertex parities, including the forbidden entries. A negative
    # multiplier flips a bit in the order ++, +-, -+, --.
    for r in (Q(1, 3), Q(1, 2), Q(3, 4)):
        h = (1-r*r)/2
        staggered = gate(h, h, r*r)
        original = [[h, 0, 0, r*r], [0, h, 1, 0],
                    [0, 1, h, 0], [r*r, 0, 0, h]]
        check(2*h+r*r == 1, "critical equality")
        for parity, left, down, right, up in product((0, 1), repeat=5):
            other = 1-parity
            col = 2*(left ^ parity)+(down ^ other)
            row_index = 2*(right ^ other)+(up ^ parity)
            check(staggered[2*right+up][2*left+down] == original[row_index][col],
                  ("midpoint gauge", r, parity, left, down, right, up))
    print("exact: staggered midpoint gauge for three positive critical tuples")


def components(n, pairs):
    parent = list(range(n))

    def head(i):
        while i != parent[i]:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i
    k = n
    for a, b in pairs:
        i, j = head(a), head(b)
        if i != j:
            parent[i] = j
            k -= 1
    return k


def loop_check(n, m):
    # Graph vertices of the medial lattice indexed by (x,y).
    # A face is indexed by its bottom-left corner. Edges are east/north.
    def v(x, y):
        return x % n+n*(y % m)
    size = n*m
    black = {v(x, y) for x in range(n) for y in range(m) if (x+y) % 2 == 0}
    ids = {f: i for i, f in enumerate(sorted(black))}
    pairs, primal = [], []
    for k in range(size):
        x, y = k % n, k//n
        left, right, down, up = v(x-1, y), k, size+v(x, y-1), size+k
        pairs.append([((left, up), (right, down)), ((left, down), (right, up))])
        # Black SW/NE are joined when the turns separate the NW/SE faces.
        if (x+y) % 2 == 0:
            primal.append((0, (ids[v(x-1, y-1)], ids[k])))
        else:
            primal.append((1, (ids[v(x-1, y)], ids[v(x, y-1)])))
    counts, total = [0, 0], 0
    for mask in range(1 << size):
        z, edges = [], []
        for j in range(size):
            f = bit(mask, j)
            z.extend(pairs[j][f])
            if f == primal[j][0]:
                edges.append(primal[j][1])
        loops = components(2*size, z)
        kb = components(len(black), edges)
        twice_g = 2*kb+len(edges)-len(black)-loops
        check(twice_g in (0, 2), ("FK torus genus", mask))
        counts[twice_g//2] += 1
        total += 1 << loops
    check(all(counts), "both genus classes visited")
    pm = critical(Q(0), Q(1, 2))
    check(total == trace_power(row(n, pm), m), "loop trace")
    print("exact: %dx%d turns, genus counts %s, signed-loop sum %d"
          % (n, m, counts, total))


def orbit_tests():
    # Test the open critical interval and the isotropic antiferromagnet.
    tests = 0
    for n in range(2, 11):
        for iso in (False, True):
            alternating = sum(1 << i for i in range(n) if i % 2)
            unseen, labels = set(range(1 << n)), set()
            while unseen:
                v = unseen.pop()
                stack = [v]

                def label(x):
                    return (bin(x ^ alternating).count("1") if iso
                            else bin(x).count("1") % 2)
                tag = label(v)
                check(tag not in labels, "orbit disconnected")
                labels.add(tag)
                while stack:
                    x = stack.pop()
                    check(label(x) == tag, "orbit mixed")
                    tests += 1
                    for j in range(n-1):
                        if iso and bit(x, j) != bit(x, j+1):
                            continue
                        y = x ^ (3 << j)
                        if y in unseen:
                            unseen.remove(y)
                            stack.append(y)
            check(len(labels) == (n+1 if iso else 2), "orbit count")
    print("exact: elementary-move orbit labels on %d words" % tests)


def tightness_tests():
    # The two summands flip j with amplitudes +Z_{j+1}Z_{j+2} and
    # -Z_{j-1}Z_{j+1}. For each singleton hull and background sign
    # there is exactly one changed word, so the column has one entry.
    for n in (5, 7, 9):
        for j in range(n):
            def spin(w, i):
                return 1-2*bit(w, i % n)

            def amplitudes(w):
                return (spin(w, j+1)*spin(w, j+2), -spin(w, j-1)*spin(w, j+1))

            columns = {1: amplitudes(0), -1: amplitudes((1 << n)-1)}
            for sign, entries in columns.items():
                check(all(entries) and sum(entries) == 0,
                      ("signed constant column", n, j, sign))
            for w in range(1 << n):
                for sign in (1, -1):
                    guard = spin(w, j-1) == sign
                    col = guard and spin(w, j) == sign
                    adj = guard and spin(w, j) == -sign
                    check(col+adj == int(guard), "column and adjoint")
                for amp, const in zip(amplitudes(w), columns[spin(w, j-1)]):
                    residual = amp-const
                    if residual:
                        for x in (w, w ^ (1 << j)):
                            check(len({spin(x, i) for i in range(j-2, j+3)}) == 2,
                                  "local two-sided compression")
        for w in range(1 << n):
            for p in (0, 1):
                s = ((w << 1) % (1 << n)) | (bit(w, n-1) ^ p)
                def count(x):
                    return sum(bit(x, i) ^ bit(x, (i+1) % n) ^
                               (p if i == n-1 else 0) for i in range(n))
                check(count(w) == count(s) and count(w) % 2 == p, "seam shift")
            diff = bit(w, 0) ^ bit(w, n-1)
            copy = w ^ (((1 << n)-1) if diff else 0)
            both = w | (copy << n)
            wc = sum(bit(both, i) ^ bit(both, (i+1) % (2*n)) for i in range(2*n))
            check(wc == 2*sum(bit(w, i) ^ bit(w, i+1) for i in range(n-1)),
                  "two joined copies")
    print("exact: signed singleton column cancellation, guards and residual "
          "support, shifted seams, matched joins")


def projection_tests():
    eye = [[1, 0], [0, 1]]
    for t in [Q(0), Q(1, 4), Q(1, 2), Q(3, 4)]:
        z, x, h = 1+t*t, 2*t, 1-t*t
        m = [[0]*4 for _ in range(4)]
        m[1][1], m[1][2], m[2][1], m[2][2] = z+h, -x, -x, z-h
        p = scale(1/(2*z), m)
        check(mm(p, p) == p, "rank-one block")
        a, b = kron(p, eye), kron(eye, p)
        check(mm(mm(a, b), a) == scale((x/(2*z))**2, a), "overlap")
        if t == Q(1, 2):
            check(scale(8, m)[1][1:3] == [16, -8] and
                  scale(8, m)[2][1:3] == [-8, 4], "Pauli conversion")
    # rational endpoint and exact test of the gate reflection
    # sign at the two orientations
    for d, u, l, r in product((0, 1), repeat=4):
        entry = critical(Q(0), Q(1, 2))[2*r+u][2*l+d]
        check(entry == (l == u and r == d)+(l == d and r == u), "two turns")
        if entry:
            check(l+r == u+d, "staggered flux")
    print("exact: kink projectors, scale and rational endpoint flux")


def elimination():
    # Equations (9) and (11), including M^2=-1 at the flip seam.
    for p in (0, 1):
        m2 = (-1)**p

        def M(v):
            return (v[1], m2*v[0])

        def lin(*terms):
            return tuple(sum(a*w[i] for a, w in terms) for i in (0, 1))

        for k in range(1, 19):
            A = [Q(i+k, i+2) for i in range(3)]
            B = [m2*Q(i+2*k+1, i+1) for i in range(3)]
            L = [Q(i-k, 4+i) for i in range(3)]
            V = {-1: (Q(2), Q(3)), 0: (Q(k), Q(4))}
            for i in range(3):
                V[i+1] = lin((m2*L[i]/A[i], M(V[i])), (-B[i]/A[i], V[i-1]))
            check(lin((L[0]*L[1]-m2*A[0]*B[1], V[0])) ==
                  lin((B[0]*L[1], M(V[-1])), (m2*A[0]*A[1], V[2])), "(9)")
            left = L[0]*L[1]*L[2]-m2*(L[0]*A[1]*B[2]+L[2]*B[1]*A[0])
            check(lin((left, V[1])) ==
                  lin((m2*L[0]*A[1]*A[2], V[3]), (m2*L[2]*B[1]*B[0], V[-1])), "(11)")
    print("exact: both scalar eliminations in 36 vector recurrences")


def correction_and_localization():
    # Take R=d=diag(1,0) in Section 11.5. The real examples use fractions.
    # The complex example uses only exactly representable dyadic entries.
    projector = [[1, 0], [0, 0]]

    def minus(a, b):
        return [[x-y for x, y in zip(ra, rb)] for ra, rb in zip(a, b)]

    def adjoint(a):
        return [[x.conjugate() for x in row] for row in trp(a)]

    def positive(a):
        u, v = a[0][0].real, a[1][1].real
        return (a == adjoint(a) and u >= 0 and v >= 0
                and u*v >= a[0][1].real**2+a[0][1].imag**2)

    def check_coupling(st, ss, nonreal=False):
        # st and ss are the two positive square roots.
        tau, sigma = mm(st, st), mm(ss, ss)
        x = mm(mm(ss, projector), st)
        a = minus(sigma, mm(x, adjoint(x)))
        d = minus(tau, mm(adjoint(x), x))
        mass = (a[0][0]+a[1][1]).real
        check(positive(a) and positive(d) and mass == d[0][0]+d[1][1],
              "positive residuals")
        vec = [z for row in x for z in row]
        pure = [[z*w.conjugate() for w in vec] for z in vec]

        def complete(copy_residual):
            if not mass:
                return pure
            residual = scale(1/mass, kron(a, copy_residual))
            return [[pure[i][j]+residual[i][j] for j in range(4)] for i in range(4)]

        def copy_marginal(joint):
            return [[sum(joint[2*t+i][2*t+j] for t in range(2))
                     for j in range(2)] for i in range(2)]

        joint = complete(trp(d))
        for i, j in product(range(2), repeat=2):
            check(sum(joint[2*i+t][2*j+t] for t in range(2)) == sigma[i][j],
                  "target marginal")
        check(copy_marginal(joint) == trp(tau), "transposed copy marginal")
        if nonreal:
            check(d != trp(d) and copy_marginal(complete(d)) != trp(tau),
                  "untransposed D must give the wrong copy marginal")
        return mass

    for n in (6, 13, 45, 100):
        r, s = Q(1, n), Q(2, n)
        c, b = (1-s*s)/(1+s*s), 2*s/(1+s*s)
        st = [[(1-r*r)/(1+r*r), 0], [0, 2*r/(1+r*r)]]
        rot = [[c, -b], [b, c]]
        ss = mm(mm(rot, st), trp(rot))
        check(0 < check_coupling(st, ss) <= 24*r*r, "shrinking correction")
    # The projector onto (1,i)/sqrt(2) is its own positive square root.
    tau = [[0.5, -0.5j], [0.5j, 0.5]]
    check(check_coupling(tau, projector, nonreal=True) == 0.5, "complex mass")
    check(check_coupling(projector, projector) == 0, "zero residual mass")
    print("exact: four real noncommuting pairs, complex copy transpose "
          "and zero-mass correction")

    # The rational partition of unity corresponding to a diagonal filter.
    for n in (4, 6):
        h = spin_energy(n, Q(-1, 2), 0)
        t = [Q(bin(j).count('1'), n) for j in range(1 << n)]
        g = [(1-x*x)/(1+x*x) for x in t]
        f = [2*x/(1+x*x) for x in t]
        for i, j in product(range(1 << n), repeat=2):
            if h[i][j]:
                val = h[i][j]*(f[i]*f[j]+g[i]*g[j]-1)
                check(2*val == -h[i][j]*((f[i]-f[j])**2+(g[i]-g[j])**2),
                      "double commutator")
    print("exact: filter identity")


def ell_E(t, P):
    q = exp(-2*P)
    e = 2*q**0.25*cmath.sinh(t)
    for j in range(1, 60):
        for v in (cmath.exp(2*t), cmath.exp(-2*t)):
            e *= (1-v*q**(2*j))/(1-v*q**(2*j-1))
    return e


def edge_products():
    def LP(p, x):
        v = 1.
        for _ in range(100):
            v *= (1+x)/(1-x)
            x *= p
        return v

    def ratio(P, y, t):
        q, x = exp(-2*P), exp(-y)
        return (LP(q, q*x*cmath.exp(t))*LP(q, q/x*cmath.exp(-t)) /
                (LP(x*x, x**3*cmath.exp(t))*LP(x*x, x*cmath.exp(-t))))

    for P, y in [(1.5, .55), (3., 2.), (3., 1.5), (4., 3.)]:
        c = ell_E(y, P)
        near(c*ell_E(P-y, P), 1)
        for v in (.23, 1.2, 3.7):
            t = 1j*v
            near(ratio(P, y, -t)/ratio(P, y, t),
                 (c-ell_E(t, P))/(c+ell_E(t, P)))
            near(ratio(P, y, t+1j*pi)*ratio(P, y, t), 1)
            near(ratio(P, y, t), ratio(P, y, 2*y-t))
            l, m, j = .15*y, .67*y, .13*y+t
            a, b, d, e, f, g = (ell_E(z, P) for z in (l, m, j, l+m+j, l+j, m+j))
            near(f*g*(1+a*b*d*e), a*b+d*e)
        pol = LP(exp(-2*P), exp(-2*P))**2/LP(exp(-2*y), exp(-2*y))**2
        near(pol, ratio(P, y, y))
    print("numeric: elliptic addition, reflected polarization and reciprocal shift")


def massive_tests():
    # Compare the Fourier and product formulas of Sections 4-6 with
    # an independent image sum for the Green functions.
    def logh(u, v, P):
        t = u % P
        k = round((u-t)/P)
        value = k*k*P+2*k*t+t
        for m in range(1, 70):
            for z in (exp(-2*((m-1)*P+t)), exp(-2*(m*P-t))):
                value += log(1+z*z-2*z*cos(2*v))/2
        return value

    def J(u, v, P, y):
        t = u % P
        k = round((u-t)/P)
        return (k*k*P+2*k*t+t-fsum(
            cos(2*j*v)*(exp(-2*j*t)+exp(-2*j*(P-t))) /
            (j*cosh(j*y)*(1-exp(-2*j*P))) for j in range(1, 130)))/2

    def green(x, v, y):
        if 2*abs(x) >= y:
            return 0.
        c = cos(pi*x/y)
        return fsum(log((cosh(pi*(v+i*pi)/y)+c) /
                        (cosh(pi*(v+i*pi)/y)-c))/2 for i in range(-24, 25))

    def G(x, v, P, y):
        return green((x+P/2) % P-P/2, v, y)

    def energy(y, a, v):
        return 2+4*fsum(cos(2*j*v)*(exp(-2*j*a)+exp(-2*j*(y-a))) /
                        (1+exp(-2*j*y)) for j in range(1, 400))

    count = 0
    for y, d in [(3., 1.), (2., 1.7), (2., 2.), (2., 3.), (1.3, 1.),
                 (3., 6.), (3., .4), (.95, .85)]:
        P, g = y+d, y/2
        for v in (.37, 1.12, pi/2):
            for u in (.12*g, .49*g, .78*g, 1.25*g, 1.65*g, 2.17*g):
                a = logh(g+u, v, P)-logh(g-u, v, P)+J(y-u, v, P, y)-J(y+u, v, P, y)
                near(a, G(u-g, v, P, y)-G(u+g, v, P, y))
                count += 1
            if d < y:
                a = (d/2+min(d, g))/2
                D1 = green(d-a, v, y)-green(a, v, y)
                D2 = green(d-a, v, y)-green(2*d-a, v, y)
                check(D2 > D1 > 0, "three-equation strict deficit")
            a = min(g, d/2)
            inverse_sum = fsum(((2*pi/y)/cmath.cosh(pi*(v+n*pi+1j*(g-a))/y)).real
                               for n in range(-22, 23))
            near(energy(y, a, v), inverse_sum)
        if d == y:
            # X0=2c0, Z0=E'(y), s=1, c=1 on the free massive line.
            q = exp(-4*y)
            c0 = 2*exp(-y)
            for j in range(1, 40):
                c0 *= ((1-q**(2*j))/(1-q**(2*j-1)))**2

            def f(t):
                return t/(1-t)
            Z = 1/tanh(y)+fsum(2*(
                -f(exp(-8*j*y+2*y))+f(exp(-8*j*y-2*y))
                +f(exp(-4*(2*j-1)*y+2*y))-f(exp(-4*(2*j-1)*y-2*y)))
                for j in range(1, 40))
            near(2*energy(y, g, pi/2), 4*(Z-2*c0))
    print("numeric: %d scale differences, strip deficits, packet kernel, free scale" % count)


def critical_normalization():
    # Quadrature is a consistency test, not a rigorous enclosure.
    def derivative(r, a):
        if r == 0:
            return 0.
        x = exp(-2*r)
        y = 0 if a is None else exp(-2*a*r)
        return 2*(x-y)**2*(-expm1(-2*r))/(x*(1-y*y)*(1+x))

    for a, b, expected in [(None, .5, 1-4*log(2)), (2, pi/4, -4/pi),
                           (3, pi/(3*sqrt(3)), -1.5)]:
        parts = 8192
        step = 24/parts
        slope = step/3*fsum(derivative(j*step, a)*(
            1 if j in (0, parts) else 4 if j % 2 else 2)
            for j in range(parts+1))
        near(-1-slope/b, expected, 3e-9)
    print("numeric: bulk energy from F'(0) by quadrature at u=-1, u=0 and u=-1/2")


def auxiliary_test():
    # Contract the original unnormalized row on actual height columns, testing
    # the vector equation prior to diagonalization (I and X closing carriers).
    tested = 0
    for P, y in [(2.1, .78), (1.85, 1.17), (2.4, 1.2)]:
        q = exp(-2*P)

        def BH(v):
            a, b = 1+0j, 2*q**.25*cmath.sinh(v)
            for k in range(1, 15):
                a *= 1-q**(2*k)
                b *= 1-q**(2*k)
                for sign in (-1, 1):
                    e = cmath.exp(2*v*sign)
                    a *= 1-q**(2*k-1)*e
                    b *= 1-q**(2*k)*e
            return a, b

        def h(v):
            x, z = BH(v)
            return x*z

        for t in (.36*y+.25j, .105j):
            a, b, c = [ell_E(u, P) for u in (y-t, t, y)]
            d = a*b*c
            sigma = BH(y)[0]*BH(t)[0]*BH(y-t)[0]/BH(0.)[0]
            g = scale(sigma, [[a, 0, 0, d], [0, b, c, 0],
                              [0, c, b, 0], [d, 0, 0, a]])
            for n, p in product((2, 4, 6), (0, 1)):
                mat = row(n, g, p)
                for steps in product((-1, 1), repeat=n):
                    m = sum(steps)
                    if not p and m:
                        continue
                    v0 = (P-m*y)/2 if p else .17+.14j

                    def vec(s):
                        v = v0
                        values = [cmath.exp(p*m/2*(s-y/2))]
                        for j, delta in enumerate(steps):
                            a0, b0 = BH(v+delta*(y-s))
                            values = ([x*a0 for x in values] +
                                      [x*(-1)**(j+1)*b0 for x in values])
                            v += delta*y
                        return values

                    center, plus, minus = vec(t), vec(t+y), vec(t-y)
                    lhs = [sum(x*v for x, v in zip(r, center)) for r in mat]
                    alpha, beta = h(y-t)**n, (-1)**p*h(t)**n
                    rhs = [(-1)**bin(i).count("1")*(alpha*x+beta*z)
                           for i, (x, z) in enumerate(zip(plus, minus))]
                    size = max(max(map(abs, lhs)), max(map(abs, rhs)))
                    check(size > 1e-30 and max(abs(x-z) for x, z in zip(lhs, rhs))
                          < 3e-9*size, ("height column", P, y, t, n, p, steps))
                    tested += 1
    print("numeric: %d original-row height columns with both seams" % tested)


def torus_kernel_check():
    # Laplacian of the explicit periodic kernel away from its pole, and
    # matching across both seams. The plane limit is tested separately.
    def K(x, v, a, T):
        return (log(abs((a/pi)*cmath.sin(pi*(x+1j*v)/a)))-pi*v*v/(a*T) +
                fsum(log(abs(1-cmath.exp((-2*pi*abs(v+j*T)+2j*pi*x)/a)))
                     for j in range(-12, 13) if j))

    for A, T in ((1.2, 5), (2, 8), (6, 21)):
        for x, v in ((.31, -.65), (.18, .7), (.29, T/2)):
            mid = K(x, v, A, T)
            near(mid, K(x+A, v, A, T))
            # The raw chart with quadratic term -pi*v^2/(A*T) extends
            # to -T<v<T. Compare its two valid neighboring representatives.
            other = v-T if v > 0 else v+T
            check(abs(v) < T and abs(other) < T, "chart overlap")
            near(mid, K(x, other, A, T))
            r = .0004
            lap = (K(x+r, v, A, T)+K(x-r, v, A, T)+K(x, v+r, A, T)
                   + K(x, v-r, A, T)-4*mid)/(r*r)
            near(lap, -2*pi/(A*T), 3e-6)
    near(K(.3, .4, 1e6, 1e8), log(.5))
    print("numeric: torus-kernel seams, Laplacian and decompactification")


if __name__ == "__main__":
    ring_tests()
    midpoint_gauge()
    loop_check(2, 4)
    loop_check(4, 4)
    orbit_tests()
    projection_tests()
    elimination()
    tightness_tests()
    correction_and_localization()
    edge_products()
    massive_tests()
    critical_normalization()
    auxiliary_test()
    torus_kernel_check()
    print("PASS (finite consistency checks only)")
