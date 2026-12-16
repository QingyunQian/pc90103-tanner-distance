"""Reconstruct the PC-90103 matrices in a documented qubit order. Python 3.9+."""

from itertools import product
from pathlib import Path

HA = ("10000111", "01001011", "00101101", "00011110")
GA = ("01111000", "10110100", "11010010", "11100001")
HB = ("100011", "010101", "001110")
GB = ("011100", "101010", "110001")
P = (0, 1, 4, 5, 2, 3)
ID = (1, 2, 3, 4, 5)


def cycles(*parts):
    out = list(ID)
    for c in parts:
        for i, j in zip(c, c[1:] + c[:1]):
            out[i - 1] = j
    return tuple(out)


def mul(x, y):
    """OSCAR acts on the right. Apply x first, then y."""
    return tuple(y[i - 1] for i in x)


def inv(x):
    return tuple(x.index(i) + 1 for i in ID)


F = cycles((2, 5), (3, 4))
R = cycles((1, 5, 4, 3, 2))
T = cycles((1, 5), (2, 4))
A = (ID, ID, F, F, R, T, T, cycles((1, 4, 2, 5, 3)))
B = (ID, F, R, T, cycles((1, 4), (2, 3)), inv(R))
GROUP = sorted(set(A + B + tuple(mul(a, b) for a in A for b in B)))


def tensor(left, right, i, j):
    return sum(1 << (3 * r + t) for r, a in enumerate(left)
               for t, b in enumerate(right) if a[i] == b[j] == "1")


def generate():
    assert len(GROUP) == 10
    assert all(mul(a, b) in GROUP for a, b in product(GROUP, repeat=2))
    hx, hz = [], []
    for a, b in product(range(8), range(6)):
        for g in GROUP:
            l = mul(inv(A[a]), g)
            r = mul(g, B[b])
            hx.append((GROUP.index(g), GROUP.index(mul(l, B[b])),
                       tensor(HA, GB, a, b), tensor(HA, GB, a, P[b])))
            hz.append((GROUP.index(r), GROUP.index(l),
                       tensor(GA, HB, a, P[b]), tensor(GA, HB, a, b)))
    return hx, hz


def rows(edges):
    out = [0] * 240
    for q, (u, v, a, b) in enumerate(edges):
        for i in range(12):
            if (a >> i) & 1:
                out[12 * u + i] |= 1 << q
            if (b >> i) & 1:
                out[120 + 12 * v + i] |= 1 << q
    return out


def basis(words):
    pivots = {}
    for v in words:
        while v:
            i = v.bit_length() - 1
            if i not in pivots:
                pivots[i] = v
                break
            v ^= pivots[i]
    return pivots


def main():
    if not __debug__:
        raise RuntimeError("Do not disable assertions")
    hx, hz = generate()
    x, z = rows(hx), rows(hz)
    print("Group elements in coordinate order:", *("".join(map(str, g)) for g in GROUP))
    print("Binary ranks:", len(basis(x)), len(basis(z)))
    assert len(basis(x)) + len(basis(z)) == 472
    assert all(bin(r & s).count("1") % 2 == 0 for r in x for s in z)
    for h in (x, z):
        assert len(h) == 240 and {bin(r).count("1") for r in h} == {12}
    print("CSS orthogonality OK, n = 480, k = 8, row weights = 12")
    with Path("checks.txt").open("w", encoding="ascii") as out:
        for edge in hx + hz:
            print(*edge, file=out)


if __name__ == "__main__":
    main()
