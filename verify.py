"""Finite consistency tests for the two-sided spin-half XYZ chain.
The tests do not decide infinite-volume convergence, purity or spectral gaps.
Run with python3 -I -B -W error verify.py.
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
    # H_N in the rotated Pauli convention, integer-scaled. Twist by X acting on one seam end.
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
            flip = (1 << n)-1
            check(all(a[i][j] == a[flip ^ i][flip ^ j]
                      for i, j in product(range(1 << n), repeat=2)),
                  "total reversal on both seams")
            if p == 0:
                mirror = [sum(bit(i, k) << (n-k-1) for k in range(n))
                          for i in range(1 << n)]
                check(all(a[i][j] == a[mirror[j]][mirror[i]]
                          for i, j in product(range(1 << n), repeat=2)),
                      "periodic reflection transposes the row")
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
    check((jets, comm, rot) == (16, 64, 8), "ring test totals")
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
    expected = {(2, 4): ([191, 65], 1344), (4, 4): ([45107, 20429], 573696)}
    check((counts, total) == expected[n, m], "genus counts and signed-loop sum")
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
    check(tests == 4088, "move-orbit count")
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
            walls = [bit(w, i) ^ bit(w, (i+1) % n) for i in range(n)]
            for r in range((n-2)//2+1):
                windows = sum(any(walls[(i+j) % n] for j in range(-r, r+1))
                              for i in range(n))
                check(windows <= (2*r+1)*sum(walls), "wall density on windows")
            diff = bit(w, 0) ^ bit(w, n-1)
            copy = w ^ (((1 << n)-1) if diff else 0)
            both = w | (copy << n)
            wc = sum(bit(both, i) ^ bit(both, (i+1) % (2*n)) for i in range(2*n))
            check(wc == 2*sum(bit(w, i) ^ bit(w, i+1) for i in range(n-1)),
                  "two joined copies")
    print("exact: signed singleton column cancellation, guards and residual "
          "support, wall windows, shifted seams, matched joins")


def classification_tests():
    # Exercise all sign choices, ties of the two largest magnitudes,
    # and the zero rule. Labels here are the six rows of Theorem 1.1.
    seen = set()
    for triple in product(range(-3, 4), repeat=3):
        jy, jx, jz = sorted(triple, key=abs)
        R = abs(jz)
        if not R:
            check(triple == (0, 0, 0), "zero interaction")
            continue
        sx, sz = (-1 if j < 0 else 1 for j in (jx, jz))
        x, y = Q(sx*jx, R), Q(sx*sz*jy, R)
        check(1 >= x >= abs(y) and R**3*x*y == jx*jy*jz, "signed axes")
        regions = (1 > x > abs(y), 0 < x < 1 and y == -x,
                   0 < x < 1 and y == x, x == y == 0,
                   x == 1 and -1 <= y < 1, x == y == 1)
        check(sum(regions) == 1, "classification partition")
        label = regions.index(True)+1
        seen.add(label)
        if label == 1:
            c2, C0 = (x+y)/(x-y), 2/(x-y)
            check((C0*C0-1-c2*c2)/c2 > 2, "elliptic root")
            check((c2 > 1) == (y > 0) and (c2 == 1) == (y == 0),
                  "bound pair and free line")
        elif label == 2:
            check(1/x > 1 and R**2-(R*x)**2 > 0, "trigonometric scale")
        elif label in (3, 4, 6):
            # Fourier symbol of the one-spin hopping operator, in Pauli units.
            check(2*(2*R-2*abs(jx)) == 4*R*(1-x), "wall and isotropic gaps")
        else:
            check(0 < 1-y <= 2, "critical flip, including u=-1")
    check(seen == set(range(1, 7)), "all six parameter rows")
    print("exact: signed coupling reduction, six regions and zero interaction")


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
        check(4*z*(1-x/z) == 4*(z-x) > 0, "easy-axis Pauli gap")
        if t == 0:
            check(4*(z-x) == 4*z, "Ising gap")
        if t == Q(1, 2):
            check(scale(4, m)[1][1:3] == [8, -4] and
                  scale(4, m)[2][1:3] == [-4, 2], "half-Hamiltonian")
            check(2*4*(z-x) == 2 and 4*4*(z-x) == 4, "example thresholds")
            check((z-h)/x == t and (1-t*t)/(1+t*t) == Q(3, 5), "wall profile")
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
    cases = 0
    # Two- and three-step elimination, including M^2=-1 at the flip seam.
    for p in (0, 1):
        m2 = (-1)**p

        def M(v):
            return (v[1], m2*v[0])

        def lin(*terms):
            return tuple(sum(a*w[i] for a, w in terms) for i in (0, 1))

        for k in range(1, 19):
            cases += 1
            A = [Q(i+k, i+2) for i in range(3)]
            B = [m2*Q(i+2*k+1, i+1) for i in range(3)]
            L = [Q(i-k, 4+i) for i in range(3)]
            V = {-1: (Q(2), Q(3)), 0: (Q(k), Q(4))}
            for i in range(3):
                V[i+1] = lin((m2*L[i]/A[i], M(V[i])), (-B[i]/A[i], V[i-1]))
            check(lin((L[0]*L[1]-m2*A[0]*B[1], V[0])) ==
                  lin((B[0]*L[1], M(V[-1])), (m2*A[0]*A[1], V[2])), "two-step elimination")
            left = L[0]*L[1]*L[2]-m2*(L[0]*A[1]*B[2]+L[2]*B[1]*A[0])
            check(lin((left, V[1])) ==
                  lin((m2*L[0]*A[1]*A[2], V[3]), (m2*L[2]*B[1]*B[0], V[-1])), "three-step elimination")
    check(cases == 36, "elimination count")
    print("exact: both scalar eliminations in %d vector recurrences" % cases)


def correction_tests():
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


def cut_tests():
    # A common length-one cut with two retained labels. Compare direct
    # four-spin overlaps with the products after regrouping the labels.
    d = [Q(3, 5), Q(4, 5)]
    eye = [[int(i == j) for j in range(4)] for i in range(4)]

    def rotate(pairs):
        u = [r[:] for r in eye]
        for i, j in pairs:
            row_i, row_j = u[i], u[j]
            u[i] = [d[0]*x-d[1]*y for x, y in zip(row_i, row_j)]
            u[j] = [d[1]*x+d[0]*y for x, y in zip(row_i, row_j)]
        check(mm(trp(u), u) == eye, "orthogonal cut truncation")
        return u

    left = rotate([(0, 3), (0, 1), (1, 2)])
    right = rotate([(1, 2), (2, 3), (1, 3)])
    regular = mm(trp(kron(left, eye)), kron(eye, right))
    total = 0
    for s in range(2):
        def X(i, h, a):
            return d[i]*left[2*a+h][2*i+s]

        def Y(j, l, b):
            return d[l]*right[2*j+b][2*s+l]

        for arr in X, Y:
            check(sum(arr(*idx)**2 for idx in product(range(2), repeat=3)) == 1,
                  "Bessel equality at full rank")
        for i, h, a, j, l, b in product(range(2), repeat=6):
            e = regular[8*i+4*s+2*j+b][8*a+4*h+2*s+l]
            check(d[i]*d[l]*e == X(i, h, a)*Y(j, l, b), "regular end")
            rev = trp(regular)[8*a+4*i+2*s+j][8*h+4*s+2*l+b]
            check(d[h]*d[j]*rev == X(h, i, a)*Y(l, j, b), "crossed end")
            total += 2
    check(total == 256, "end-overlap count")
    print("exact: %d weighted end overlaps in the two bracketings" % total)


def gram_tests():
    # At l=0 the unnormalized row has polynomial entries. Expand
    # by multiplying the affine gates, integrate each Gram entry exactly
    # on [1/3,2/3], and test all pivots. There is no uniform bound here.
    for n in (2, 4):
        size = 1 << n
        coeff = [[[0]*size for _ in range(size)] for _ in range(n+1)]
        g0, g1 = gate(1, 0, 0), gate(0, 1, 0)
        delta = [[x-y for x, y in zip(r, s)] for r, s in zip(g1, g0)]
        for start, word in product(range(2), range(size)):
            states = [(start, 0, 0, 1)]
            for i in range(n):
                nxt = []
                for c, u, k, val in states:
                    for power, g in enumerate((g0, delta)):
                        for end in range(4):
                            entry = g[end][2*c+bit(word, i)]
                            if entry:
                                nxt.append((end//2, u+(end % 2 << i),
                                            k+power, val*entry))
                states = nxt
            for c, u, k, val in states:
                if c == start:
                    coeff[k][u][word] += val
        check(coeff[0] == row(n, g0), "constant coefficient is the shift")
        check([[sum(2**(n-k)*a[i][j] for k, a in enumerate(coeff))
                for j in range(size)] for i in range(size)]
              == row(n, critical(Q(0), Q(1, 2))), "Gram midpoint row")
        moments = [Q(2**(i+1)-1, (i+1)*3**i) for i in range(2*n+1)]
        gram = [[Q(0)]*size for _ in range(size)]
        for i, a in enumerate(coeff):
            for j, b in enumerate(coeff):
                term = mm(trp(a), b)
                for h, k in product(range(size), repeat=2):
                    gram[h][k] += moments[i+j]*term[h][k]
        check(gram == trp(gram), "symmetric Gram matrix")
        for j in range(size):
            check(gram[j][j] > 0, "strictly positive integrated pivot")
            for i in range(j+1, size):
                multiplier = gram[i][j]/gram[j][j]
                for k in range(j+1, size):
                    gram[i][k] -= multiplier*gram[j][k]
    print("exact: integrated polynomial row Gram matrices at widths 2 and 4")


def midpoint_bond_tests():
    # Positive D<h^2. Check both expansions, the self-dual weights,
    # the conditional sign rule and the derivative used in the tilt.
    for D in Q(1, 25), Q(1, 9), Q(1, 6):
        h = (1-D)/2
        a = h-D
        c = 2*(a+D)/(a+2*D)
        check(a*a-2*D*D == h*h-D > 0, "negative four-spin branch")
        check(c == 2*(1-D)/(1+D) and 2 < c*c < 4, "circuit range")
        weights = [[a, 2*D], [2*D, 2*a]]
        for b, w in product((0, 1), repeat=2):
            check(D+a*(b+w)+2*D*b*w == [[D, h], [h, 1]][b][w],
                  "crossed bonds")
            check(2**(b+w)*weights[1-b][1-w] == 2*weights[b][w],
                  "simultaneous duality")
            check(sum(weights[i][j] for i in range(b+1) for j in range(w+1))
                  == [[a, a+2*D], [a+2*D, 3*a+4*D]][b][w], "spin weights")
            present = w/c
            absent = b*((1-w)/c+(1-1/c)*w)
            check(present+absent == [[0, 1/c], [1/c, 1]][b][w],
                  "six-vertex conditional expansion")
        # Four nonperimeter spokes on a 2-by-2 black plaquette square.
        # The center is the only free black spin. The white dual is a cycle.
        for spins in product((0, 1), repeat=4):
            equal = [int(spins[i] == spins[i-1]) for i in range(4)]
            totals = [0, 0]
            for bonds in product((0, 1), repeat=4):
                pair = []
                for b in (0, 1):
                    value = Q(1)
                    for w, opened in zip(equal, bonds):
                        value *= w/c if opened else b*((1-w)/c+(1-1/c)*w)
                    totals[b] += value
                    pair.append(value)
                # A complete circuit frees the center. A missing edge
                # forces it to the boundary sign.
                check(pair[0] == (pair[1] if all(bonds) else 0),
                      "wired center given white bonds")
            check(totals[0] == (1/c)**4*all(equal) and
                  totals[1] == (1/c)**(4-sum(equal)), "free white signs")
        # Two layer-symmetric edge distributions with common product mean.
        laws = [[a, 2*D, 2*D, 2*a], [a/2, 2*D, 2*D, 5*a/2]]
        derivatives, means = [], []
        for law in laws:
            z, num, dz, dn = 0, 0, 0, 0
            for (s, t), mass in zip(product((-1, 1), repeat=2), law):
                z += mass
                num += mass*s*t
                dz += mass*(s+t)
                dn += mass*s*t*(s+t)
            derivatives.append((dn*z-num*dz)/z**2)
            means.append((num/z, dz/z))
        check(means[0][0] == means[1][0] < 1 and
              derivatives[1]-derivatives[0] ==
              (1-means[0][0])*(means[1][1]-means[0][1]) != 0,
              "tilted product derivative")
    print("exact: crossed bonds, six-vertex sign expansion and local tilt")


def defect_tests():
    # With m=5, beta=3i and alpha=2, the alternating sum controls mixing.
    m, alpha = Q(5), Q(2)
    for profile, spectrum, coefficient in (
            ([1], (8, 2), Q(8)), ([Q(1, 2)]*2, (5, 5), Q(25, 8)),
            ([4, -1], (30, 0), Q(225, 2)), ([-1], (-2, -8), None)):
        diag = m*sum(profile)
        mix = 3*abs(sum((-1)**i*c for i, c in enumerate(profile)))
        upper, lower = spectrum
        check(upper+lower == 2*diag and upper*lower == diag**2-mix**2,
              "two-channel trace and determinant")
        check((upper**2/(4*alpha) if upper > 0 else None) == coefficient,
              "quadratic coefficient")
    # A vanishing leading value does not decide the exact root test.
    for sign in (-1, 0, 1):
        t = Q(1, 10)
        r = sign*t*t/(2-t)  # alpha=1, mu(r)=sign*t+r
        check(2*r == t*(sign*t+r) and (0 < r < 1) == (sign > 0),
              "strict threshold and singular leading matrix")
    print("exact: bond profiles and singular threshold tests")


def dispersion_tests():
    # Theta constants at nome exp(-gamma); use the complementary nome
    # for the bound-pair factor. Compute the phase from the Fourier sum.
    def theta2(q):
        return 2*fsum(q**((n+.5)**2) for n in range(50))

    def theta3(q):
        return 1+2*fsum(q**(n*n) for n in range(1, 50))

    def theta4(q, v):
        return 1+2*fsum((-1)**n*q**(n*n)*cos(2*n*v) for n in range(1, 50))

    def sn(q, v):
        theta1 = 2*fsum((-1)**n*q**((n+.5)**2)*sin((2*n+1)*v)
                         for n in range(50))
        return theta3(q)*theta1/(theta2(q)*theta4(q, v))

    for gamma in (1., 1.6, 2., 3.):
        q = exp(-gamma)
        K = pi*theta3(q)**2/2
        kappa = (theta2(q)/theta3(q))**2
        kp = (theta4(q, 0)/theta3(q))**2
        near(kp**2+kappa**2, 1)
        # s=1, so m=2M and the bulk gap is 2D_*.
        m = 4*K*kp/pi
        # Differentiate the Fourier series at v=pi/2, where p'=m/2.
        curvature = -16*fsum((-1)**j*j*j/cosh(j*gamma) for j in range(1, 120))
        near(curvature/(2*(m/2)**2), m*kappa**2/(2*kp**2))
        for period in range(1, 9):
            for theta in (0, 1):  # multiples of pi
                roots = sum((theta+2*j) % period == 0 for j in range(period))
                order = 2*roots
                expected = (2 if period % 2 else (4 if theta == 0 else 0))
                check(order == expected, "folded determinant order")
        for v in (0., .27, pi/2, 2.5, pi):
            p = pi/2+v+fsum(sin(2*j*v)/(j*cosh(j*gamma)) for j in range(1, 120))
            e = 2+4*fsum(cos(2*j*v)/cosh(j*gamma) for j in range(1, 120))
            near(e, m*sqrt(1+(kappa*sin(p)/kp)**2))
            if v == pi/2:
                near(p, pi)
                near(e, m)
        for d in (.4*gamma, .9*gamma, gamma, 2*gamma, float("inf")):
            a = min(gamma/2, d/2)
            gap = 2*(2+4*fsum((-1)**j*(exp(-2*j*a)+exp(-2*j*(gamma-a))) /
                              (1+exp(-2*j*gamma)) for j in range(1, 320)))
            ratio = sn(exp(-pi*pi/gamma), pi*d/(2*gamma)) if d < gamma else 1
            near(gap, 2*m*ratio)
            if d < gamma:
                check(0 < gap < 2*m, "isolated pair")
                # Integrate B_gamma(d/2,v) on the two phase arcs.
                def phase(v):
                    return 2*v+2*fsum(sin(2*j*v)*(exp(-j*d)+exp(-j*(2*gamma-d))) /
                                      (j*(1+exp(-2*j*gamma))) for j in range(1, 120))
                near(phase(pi/2), pi)
                near(phase(pi), 2*pi)
                check(0 < phase(.7) < pi < phase(pi-.7) < 2*pi, "pair phase arcs")
            else:
                near(gap, 2*m)
    for u, l, velocity in [(-1, 0, 2*pi), (-.5, pi/6, 3*sqrt(3)), (0, pi/4, 4)]:
        b = l/sin(2*l) if l else .5
        near(-cos(2*l), u)
        near(pi/b, velocity)
    print("numeric: Jacobi dispersion, both bulk thresholds and critical velocities")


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
    check(count == 144, "scale test count")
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
                    # Shifting the argument by P acts by total XZ up to
                    # a common scalar. The i*pi shift acts by total Z.
                    flip = (1 << n)-1
                    for shift in (P, 1j*pi):
                        shifted = vec(t+shift)
                        factor = exp(n*(P/2+t.real-y/2)) if shift == P else 1
                        expected = [(-1)**bin(i).count("1")*factor*
                                    center[flip ^ i if shift == P else i]
                                    for i in range(1 << n)]
                        j = max(range(1 << n), key=lambda i: abs(expected[i]))
                        phase = shifted[j]/expected[j]
                        near(abs(phase), 1, 3e-9)
                        check(max(abs(x-phase*z) for x, z in zip(shifted, expected))
                              <= 3e-9*abs(expected[j]), "height-word shift")
                    tested += 1
    check(tested == 672, "height-column count")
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
    classification_tests()
    projection_tests()
    elimination()
    tightness_tests()
    correction_tests()
    cut_tests()
    gram_tests()
    midpoint_bond_tests()
    defect_tests()
    dispersion_tests()
    edge_products()
    massive_tests()
    critical_normalization()
    auxiliary_test()
    torus_kernel_check()
    print("PASS (finite consistency checks only)")
