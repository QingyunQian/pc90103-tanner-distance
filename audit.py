"""Independent row construction, rank and logical checks for PC-90103."""

from itertools import product
from pathlib import Path

# Encode x -> s*x+t modulo 5, moving the labels in the question to 0,...,4.
ELEMENTS = sorted(product((1, -1), range(5)),
                  key=lambda g: [(g[0]*j + g[1]) % 5 for j in range(5)])
A = [(1, 0), (1, 0), (-1, 0), (-1, 0), (1, 4), (-1, 4), (-1, 4), (1, 3)]
B = [(1, 0), (-1, 0), (1, 4), (-1, 4), (-1, 3), (1, 1)]
# Columns of the local binary matrices, with row zero in the least significant bit.
HA = [1, 2, 4, 8, 14, 13, 11, 7]
GA = [14, 13, 11, 7, 1, 2, 4, 8]
HB = [1, 2, 4, 6, 5, 3]
GB = [6, 5, 3, 1, 2, 4]
P = [0, 1, 4, 5, 2, 3]


def then(x, y):
    return (x[0]*y[0], (y[0]*x[1]+y[1]) % 5)


def construct():
    # Literal row action of the two permutation matrices in the pinned Julia source.
    hx, hz = [0] * 240, [0] * 240
    for i, a in enumerate(A):
        for j, (s, t) in enumerate(B):
            inverse_b = s, (-s*t) % 5
            for r, g in enumerate(ELEMENTS):
                left = then(a, g)
                right = then(g, inverse_b)
                both = then(left, inverse_b)
                for u, v in product(range(4), range(3)):
                    def put(h, layer, locator, ca, cb):
                        if (ca >> u) & (cb >> v) & 1:
                            q = 60*i + 10*j + ELEMENTS.index(locator)
                            h[120*layer + 12*r + 3*u + v] |= 1 << q
                    put(hx, 0, g, HA[i], GB[j])
                    put(hx, 1, both, HA[i], GB[P[j]])
                    put(hz, 0, right, GA[i], HB[P[j]])
                    put(hz, 1, left, GA[i], HB[j])
    return hx, hz


def rref(rows):
    a = list(rows)
    pivots = []
    for j in range(480):
        i = len(pivots)
        k = next((k for k in range(i, len(a)) if (a[k] >> j) & 1), None)
        if k is None:
            continue
        a[k], a[i] = a[i], a[k]
        for k in range(len(a)):
            if k != i and (a[k] >> j) & 1:
                a[k] ^= a[i]
        pivots.append(j)
    return dict(zip(pivots, a))


def detectors(stabs, checks):
    # Complete the syndrome rows to a basis of the orthogonal complement of stabs.
    a, span = rref(stabs), rref(checks)
    assert len(a) == len(span) == 236
    extra = []
    for j in range(480):
        if j in a:
            continue
        v = (1 << j) | sum(((r >> j) & 1) << i for i, r in a.items())
        for i in sorted(span):
            if (v >> i) & 1:
                v ^= span[i]
        if v:
            extra.append(v)
            span[(v & -v).bit_length()-1] = v
    assert len(extra) == 8 and len(rref(checks + extra)) == 244
    assert all(bin(v & row).count("1") % 2 == 0 for row in stabs for v in checks + extra)
    return extra


def edges(matrix):
    out = []
    for q in range(480):
        vals = []
        for layer in range(2):
            col = sum(((matrix[120*layer + i] >> q) & 1) << i for i in range(120))
            node = (col.bit_length()-1)//12
            assert node >= 0 and col & ((1 << (12*node))-1) == 0
            vals.append((node, col >> (12*node)))
        out.append((vals[0][0], vals[1][0], vals[0][1], vals[1][1]))
    return out


def main():
    if not __debug__:
        raise RuntimeError("Do not disable assertions")
    x, z = construct()
    canonical = "".join("%d %d %d %d\n" % e for e in edges(x) + edges(z))
    assert canonical == Path("checks.txt").read_text(encoding="ascii")
    print("Independent row/column constructions match")
    with open("audit.txt", "w", encoding="ascii") as f:
        for label, stabs, checks in [("X", x, z), ("Z", z, x)]:
            extra = detectors(stabs, checks)
            for q, entry in enumerate(edges(checks)):
                bits = sum(((r >> q) & 1) << i for i, r in enumerate(extra))
                print(*entry, bits, file=f)
            print(label, "syndrome rank 236, with detectors 244")
            support = list(map(int, Path(label+".txt").read_text(encoding="ascii").split()))
            assert len(support) == len(set(support)) == 21
            assert all(0 <= q < 480 for q in support)
            w = sum(1 << q for q in support)
            assert not any(bin(r & w).count("1") & 1 for r in checks)
            assert len(rref(stabs + [w])) == 237
            assert any(bin(v & w).count("1") & 1 for v in extra)
            print(label, "weight 21, syndrome zero, augmented stabilizer rank 237")


if __name__ == "__main__":
    main()
