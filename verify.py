"""Finite checks for the type A rank threshold in characteristic two.

Requires Python 3.8 or later, standard library only. Dynkin strings are
converted to equal-degree GL weights before testing dominance or linkage.
A bit in position j denotes coordinate j, counting from zero at the right.
"""

from collections import Counter
from functools import lru_cache
from itertools import accumulate, combinations, combinations_with_replacement, product
from pathlib import Path

if not __debug__:
    raise SystemExit("Enable Python assertions.")

# Dominance and affine orbits.


def lift(x, degree=None):
    v = tuple(accumulate(x[::-1], initial=0))[::-1]
    if degree is None:
        return v
    c, r = divmod(degree - sum(v), len(v))
    assert r == 0
    return tuple(t + c for t in v)


def dyn(w):
    return tuple(i - j for i, j in zip(w, w[1:]))


def interval(x, a, p):
    top = lift(x)
    n = len(top)
    low = lift(a, sum(top))
    caps = list(accumulate(top))
    floor = list(accumulate(low))
    residues = Counter(t % p for t in top)

    def walk(w, used):
        i = len(w)
        if i == n:
            yield w
            return
        free = sum(top) - used
        minimum = max(floor[i] - used, (free + n - i - 1) // (n - i))
        maximum = min(caps[i] - used, w[-1] if w else top[0])
        for rem in residues:
            if not residues[rem]:
                continue
            residues[rem] -= 1
            for v in range(maximum - (maximum - rem) % p, minimum - 1, -p):
                yield from walk(w + (v,), used + v)
            residues[rem] += 1

    return sorted(walk((), 0), reverse=True)


def rootmove(w, i, j, t):
    z = list(w)
    z[i] += t
    z[j] -= t
    return tuple(z)


def convex(top, w):
    return sum(w) == sum(top) and all(
        u <= v for u, v in zip(accumulate(sorted(w, reverse=True)), accumulate(top))
    )


# Weight spaces and root operators over the binary field.


def bits(x):
    while x:
        t = x & -x
        yield t
        x ^= t


def rank(rows):
    piv = {}
    for u in rows:
        while u:
            j = u.bit_length()
            if j not in piv:
                piv[j] = u
                break
            u ^= piv[j]
    return len(piv)


def transpose(rows, width):
    cols = [0] * width
    for j, u in enumerate(rows):
        flag = 1 << j
        for b in bits(u):
            cols[b.bit_length() - 1] |= flag
    return cols


def xor_sum(seq):
    v = 0
    for t in seq:
        v ^= t
    return v


class Exterior:
    """Tensor of fundamental modules, with an orthonormal column basis."""

    def __init__(self, x):
        self.top = lift(x)
        self.n = len(self.top)
        self.c = [i + 1 for i, r in enumerate(x) for _ in range(r)]
        self.R = list(combinations(range(self.n), 2))

    def basis(self, w):
        @lru_cache(None)
        def rec(w, h):
            t = len(self.c) - h
            if min(w) < 0 or max(w) > t:
                return ()
            if not t:
                return (0,)
            forced = [i for i, v in enumerate(w) if v == t]
            maybe = [i for i, v in enumerate(w) if 0 < v < t]
            k = self.c[h] - len(forced)
            if k < 0:
                return ()
            out = []
            for extra in combinations(maybe, k):
                z = list(w)
                flag = 0
                for i in forced + list(extra):
                    z[i] -= 1
                    flag |= 1 << (self.n * h + i)
                out.extend(flag | tail for tail in rec(tuple(z), h + 1))
            return tuple(out)

        out = rec(w, 0)
        rec.cache_clear()
        return out

    def act(self, i, j, m, k=1):
        n = self.n
        swaps = [
            (1 << (i + n * c)) | (1 << (j + n * c))
            for c in range(len(self.c))
            if (m >> (j + n * c)) & 1 and not (m >> (i + n * c)) & 1
        ]
        return (m ^ sum(q) for q in combinations(swaps, k))

    def form(self, w, base, rows):
        return rows

    def clear(self):
        pass


def parity(terms):
    a = set()
    for t in terms:
        if t in a:
            a.remove(t)
        else:
            a.add(t)
    return tuple(a)


class Steinberg:
    """St at 2. A monomial is a mask of PBW generators in increasing order.
    Calculations use Lie brackets in the restricted enveloping algebra.
    """

    def __init__(self, n):
        self.n = n
        self.top = tuple(range(n - 1, -1, -1))
        self.R = list(combinations(range(n), 2))
        self.flag = {(j, i): 1 << r for r, (i, j) in enumerate(self.R)}
        self.mask = [
            sum(1 << r for r, z in enumerate(self.R) if i in z) for i in range(n)
        ]

    def basis(self, w):
        @lru_cache(None)
        def rec(z):
            b = len(z)
            if not b:
                return (0,)
            if min(z) < 0 or max(z) >= b:
                return ()
            out = []
            i = self.n - b
            for sel in combinations(range(1, b), b - 1 - z[0]):
                a = list(z)
                flag = 0
                for j in sel:
                    a[j] -= 1
                    flag |= self.flag[j + i, i]
                out.extend(flag | u for u in rec(tuple(a[1:])))
            return tuple(out)

        out = rec(w)
        rec.cache_clear()
        return out

    def cartan(self, i, j, m):
        return (j - i + bin(m & (self.mask[i] ^ self.mask[j])).count("1")) % 2

    @lru_cache(maxsize=100000)
    def root(self, i, j, m):
        # X=E_ij. Move X to the right through the first Y=E_ba.
        if i > j:
            u = self.flag[i, j]
            if not m or u < m & -m:
                return (m | u,)
            if u == m & -m:
                return ()
        elif not m:
            return ()
        first = m & -m
        a, b = self.R[first.bit_length() - 1]
        s = m ^ first
        v = []
        for t in self.root(i, j, s):
            v.extend(self.root(b, a, t))
        if j == b and i == a:
            if self.cartan(i, j, s):
                v.append(s)
        elif j == b:
            v.extend(self.root(i, a, s))
        elif i == a:
            v.extend(self.root(b, j, s))
        return parity(v)

    @lru_cache(maxsize=20000)
    def divided(self, i, m, k):
        if not k:
            return (m,)
        if k == 1:
            return self.root(i, i + 1, m)
        if not m:
            return ()
        j = i + 1
        first = m & -m
        a, b = self.R[first.bit_length() - 1]
        s = m ^ first
        v = []
        for t in self.divided(i, s, k):
            v.extend(self.root(b, a, t))
        if (a, b) == (i, j):
            if (self.cartan(i, j, s) + k - 1) % 2:
                v.extend(self.divided(i, s, k - 1))
        elif j == b or i == a:
            for t in self.divided(i, s, k - 1):
                v.extend(self.root(i, a, t) if j == b else self.root(b, j, t))
        return parity(v)

    def act(self, i, j, m, k=1):
        if k == 1:
            return self.root(i, j, m)
        assert j == i + 1
        return self.divided(i, m, k)

    def clear(self):
        self.root.cache_clear()
        self.divided.cache_clear()

    def form(self, w, base, rows):
        # One row per lowering word. Evaluate its transpose at the top.
        out = [0] * len(base)

        def rec(words, vals):
            if not vals:
                return
            children = {}
            for t, l in words:
                if not t:
                    assert len(words) == 1 and set(vals) <= {0}
                    out[l] = vals.get(0, 0)
                    return
                b = t & -t
                children.setdefault(b, []).append((t ^ b, l))
            for b, group in children.items():
                i, j = self.R[b.bit_length() - 1]
                nxt = {}
                for m, v in vals.items():
                    if v:
                        for u in self.root(i, j, m):
                            nxt[u] = nxt.get(u, 0) ^ v
                rec(group, nxt)

        rec([(m, j) for j, m in enumerate(base)], dict(zip(base, rows)))
        return out


def apply(M, base, rows, dest, i, j, k=1):
    ix = {m: t for t, m in enumerate(dest)}
    out = [0] * len(dest)
    for m, u in zip(base, rows):
        if u:
            for a in M.act(i, j, m, k):
                out[ix[a]] ^= u
    return out


def raw(M, y):
    w = lift(y, sum(M.top))
    B = M.basis(w)
    unit = [1 << j for j in range(len(B))]
    D = unit
    K = []
    for i, j in M.R:
        z = rootmove(w, i, j, 1)
        if convex(M.top, z):
            A = M.basis(z)
            E = apply(M, B, D, A, i, j)
            FE = apply(M, A, E, B, j, i)
            D = [u ^ v for u, v in zip(D, FE)]
        if j == i + 1:
            k = 2
            while convex(M.top, rootmove(w, i, j, k)):
                K.extend(apply(M, B, unit, M.basis(rootmove(w, i, j, k)), i, j, k))
                k *= 2
    Z = M.form(w, B, D)
    assert rank(D) == rank(Z)
    return w, B, D, K, Z


def lower(M, w, B, Z):
    out = []
    for i in range(M.n - 1):
        k = 2
        while convex(M.top, rootmove(w, i + 1, i, k)):
            C = M.basis(rootmove(w, i + 1, i, k))
            ix = {m: t for t, m in enumerate(B)}
            out.extend(xor_sum(Z[ix[u]] for u in M.act(i, i + 1, m, k)) for m in C)
            k *= 2
    return out


def ranks(M, y, detailed=False):
    w, B, _, K, Z = raw(M, y)
    d = len(B)
    k = rank(K)
    r = rank(Z)
    h = rank(Z + K) - k
    assert transpose(Z, d) == Z
    if k and r > h:
        border = [z | (t << d) for z, t in zip(Z, transpose(K, d))]
        g = rank(K + border) - 2 * k
    else:
        # Z symmetric. If row K and row Z are disjoint,
        # restriction to ker K on either side preserves rank.
        g = r
    f = rank(lower(M, w, B, Z)) if detailed else None
    M.clear()
    return d, k, r, h, g, f


def certificate(K, Z, FZ):
    """Find a separating functional and a primal vector in ker(FD)."""
    piv = {}
    for u in FZ:
        while u:
            b = u & -u
            if b not in piv:
                piv[b] = u
                break
            u ^= piv[b]

    def mod_f(u):
        while u:
            b = u & -u
            if b not in piv:
                return b
            u ^= piv[b]
        return 0

    # Discover a relation alpha K + gamma Z = 0 with alpha K outside row FD.
    L = {}
    for j, u in enumerate(K + Z):
        c = 1 << j
        while u:
            b = u & -u
            if b not in L:
                L[b] = u, c
                break
            r, d = L[b]
            u ^= r
            c ^= d
        if u or j < len(K):
            continue
        alpha = c & ((1 << len(K)) - 1)
        gamma = c >> len(K)
        ell = xor_sum(K[b.bit_length() - 1] for b in bits(alpha))
        if not mod_f(ell):
            continue
        assert ell == xor_sum(Z[b.bit_length() - 1] for b in bits(gamma))
        v = mod_f(ell)
        for b in sorted(piv, reverse=True):
            if bin(v & piv[b]).count("1") % 2:
                v |= b
        assert bin(v & ell).count("1") % 2
        assert all(bin(v & row).count("1") % 2 == 0 for row in FZ)
        return v, alpha, gamma, ell
    raise ValueError("no zero-shift witness")


def projected_ranks(K, Z):
    """Check the bordered rank calculation using elimination on the two arguments.

    Reduce rows modulo row(K), pivoting at the least significant bit.
    This is right multiplication by an idempotent R with image ker K.
    The two matrices below are ZR and (ZR)^t R.
    """
    pivots = {}
    for u in K:
        while u:
            b = u & -u
            if b not in pivots:
                pivots[b] = u
                break
            u ^= pivots[b]
    ordered = sorted(pivots.items())

    def reduce_rows(rows):
        result = []
        for u in rows:
            for b, v in ordered:
                if u & b:
                    u ^= v
            result.append(u)
        return result

    right = reduce_rows(Z)
    both = reduce_rows(transpose(right, len(Z)))
    return len(pivots), rank(right), rank(both)


# Finite intervals and subtraction of the lower tilting summands.


def tag(w):
    return "".join(map(str, w))


def digits(s):
    return tuple(map(int, s))


@lru_cache(None)
def all_parts(n, width, total):
    # Independent finite check, used only at N=7,8.
    return tuple(
        w[::-1]
        for w in combinations_with_replacement(range(width + 1), n)
        if sum(w) == total
    )


def check_interval(x, a, labels):
    t = lift(x)
    residues = sorted(u % 2 for u in t)
    q = lift(a, sum(t))
    brute = {
        dyn(w)
        for w in all_parts(len(t), t[0], sum(t))
        if sorted(i % 2 for i in w) == residues and convex(t, w) and convex(w, q)
    }
    assert brute == set(labels) and len(labels) == len(brute)


def below(x):
    n = len(x) + 1
    t = lift(x)
    low = tuple(int(i == sum(t) % n) for i in range(1, n))
    L = [dyn(w) for w in interval(x, low, 2)]
    check_interval(x, low, L)
    return L


def low(y):
    return tuple(i % 2 for i in y)


def high(y):
    return tuple(i // 2 for i in y)


def residue_correction(y, z):
    # T(z) at y, z>y in the possible twist pairs for SL7.
    if y == z:
        return 1
    assert len(y) == len(z) == 6
    i, j = [k + 1 for k, u in enumerate(z) if u]
    assert sum(z) == 2 and (i == 1 or j == 6)
    if j == 6:
        assert y == tuple(int(t == i - 1) for t in range(1, 7))
        size = 8 - i
    else:
        assert y == tuple(int(t == j + 1) for t in range(1, 7))
        size = j + 1
    return size - size % 2


def sl7():
    n = 7
    res = []
    pairs = set()
    count = 0
    for x in product(range(2), repeat=n - 1):
        if x > x[::-1]:
            continue
        count += 1
        lab = below(x)
        assert x in lab and len(lab) == len(set(lab))
        M = Steinberg(n) if min(x) == 1 else Exterior(x)
        A = {}
        for y in lab:
            if y == x:
                continue
            d, k, r, h, g, _ = ranks(M, y)
            A[y] = (d, k, r, h, g)
        for y, (d, k, r, h, g) in A.items():
            expected = g
            for z in A:
                if y == z or low(y) != low(z):
                    continue
                u, v = high(y), high(z)
                if not convex(lift(v), lift(u, sum(lift(v)))):
                    continue
                pairs.add((tag(u), tag(v)))
                expected += residue_correction(u, v) * A[z][-1]
            assert r == expected, (x, y, A[y], expected)
            res.append((tag(x), tag(y), d, k, r, h, g, expected - g))
    assert max(t[2] for t in res) == 6394
    assert (count, len(res), sum(bool(q[-1]) for q in res)) == (36, 102, 7)
    assert pairs == {
        ("000000", "100001"),
        ("000001", "100010"),
        ("000010", "100100"),
        ("010000", "001001"),
        ("100000", "010001"),
    }
    print("SL7:", count, "tops,", len(res), "proper comparisons, 7 nonzero corrections")
    return "x\ty\tdimension\tk\tr\th\tg\ttwist\n" + "".join(
        "\t".join(map(str, q)) + "\n" for q in res
    )


def sl8():
    x = (1,) * 7
    a = digits("0011100")
    b = digits("2011102")
    M = Steinberg(8)
    w, B, D, K, Z = raw(M, a)
    FZ = lower(M, w, B, Z)
    d = len(B)
    assert Z == transpose(Z, d) and rank(D) == rank(Z)
    k = rank(K)
    r = rank(Z)
    h = rank(Z + K) - k
    border = [z | (c << d) for z, c in zip(Z, transpose(K, d))]
    g = rank(K + border) - 2 * k
    f = rank(FZ)
    assert (d, len(K), len(FZ), k, r, h, g, f) == (
        3824,
        2260,
        6244,
        1948,
        132,
        103,
        98,
        28,
    )
    assert projected_ranks(K, Z) == (k, h, g)
    cert = certificate(K, Z, FZ)
    M.clear()
    assert ranks(M, b) == (16, 0, 4, 4, 4, None)
    assert r - h - f == 1 and r - g - 8 * 4 == 2
    print(
        "SL8: d,k,r,h,g,f =",
        d,
        k,
        r,
        h,
        g,
        f,
        "defect",
        r - h - f,
        "extra",
        r - g - 8 * 4,
    )
    lower_a = {tag(y) for y in below(a)}
    assert lower_a == {"0011100", "0101010", "1001001", "0001000"}
    for z in below(a):
        for y in below(z):
            assert tag(y) in lower_a
            _, kk, rr, hh, gg, _ = ranks(Exterior(z), y)
            assert kk == 0 and rr == gg
    labels = {dyn(w) for w in interval(x, a, 2)}
    check_interval(x, a, labels)
    assert len(labels) == 53
    assert {y for y in labels if low(y) == a} == {a, b}
    assert {y for y in below(x) if low(y) == a} == {a, b}
    # Check extension across the one additional boundary node.
    c = (0, 2, 3, 3, 3, 3, 3, 2, 0, 0)
    ext = tuple(1 - 2 * c[i] + c[i - 1] + c[i + 1] for i in range(1, 9))
    assert ext == a + (3,) and high(ext) == (0,) * 7 + (1,)
    assert tuple(1 - k for k in low(ext)[::-1]) == digits("01100011")
    restricted = {tag(y) for y in labels if max(y) < 2} - {tag(x), tag(a)}
    assert restricted == {"0111110", "1011101", "1101011"}
    for s, dims in [
        ("0111110", (1789, 9, 769)),
        ("1011101", (105, 0, 66)),
        ("1101011", (9, 0, 9)),
    ]:
        dd, kk, rr, _, gg, _ = ranks(Exterior(digits(s)), a)
        assert (dd, kk, rr) == dims and rr == gg
    upper = {dyn(w) for w in interval(x, b, 2)}
    check_interval(x, b, upper)
    assert {tag(z) for z in upper} == {
        "1111111",
        "1120102",
        "1201021",
        "2003002",
        "2010211",
        "2011102",
    }
    for z in upper - {x, b}:
        assert sum(low(z)) <= sum(a) and high(z) != digits("1000001")
    return "".join(
        name + " " + format(v, "x") + "\n"
        for name, v in zip(("v", "alpha", "gamma", "ell"), cert)
    )


if __name__ == "__main__":
    base = Path(__file__).resolve().parent
    assert ranks(Steinberg(4), digits("010"), True) == (4, 0, 2, 2, 2, 0)
    assert sl8() == (base / "sl8_certificate.txt").read_text()
    assert sl7() == (base / "sl7.tsv").read_text()
    print("PASS: finite checks in characteristic 2")
