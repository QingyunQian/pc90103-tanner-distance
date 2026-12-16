"""Optional audit of the two pinned Julia files. This reads data only."""

import ast
import hashlib
import re
import sys
from pathlib import Path

from instance import A, B, GA, GB, HA, HB, P, cycles


def read(path, digest):
    data = Path(path).read_bytes()
    assert hashlib.sha256(data).hexdigest() == digest
    return data.decode("utf-8")


def main():
    if not __debug__:
        raise RuntimeError("Do not disable assertions")
    source = read(sys.argv[1], "987fa879352a5872e96259d1a083a53cbcdc5d7bcba1ed7fd82a131edc1483be")
    read(sys.argv[2], "e42e10f6f3014cf020e95b53396a383199266ba568ba253ab40e77bf92cc744b")
    case = source.split("cases = [", 1)[1].split("dx = ", 1)[0]
    for label, matrix in (("H844", HA), ("G844", GA), ("H633", HB), ("G633", GB)):
        block = source.split(label + " = [", 1)[1].split("]", 1)[0]
        assert tuple("".join(row.split()) for row in block.strip().split(";")) == matrix
    for field, expected in [("A", A), ("B", B)]:
        raw = re.search(r"\b" + field + r" = (\[.*?\])", case, re.DOTALL).group(1)
        assert tuple(cycles(*spec) for spec in ast.literal_eval(raw)) == expected
    assert "p1 = 1:8" in case and "group = (10, 1)" in case
    p = ast.literal_eval(re.search(r"p2 = (\[.*?\])", case).group(1))
    assert tuple(j-1 for j in p) == P
    assert "ca = :c844" in case and "cb = :c633" in case
    print("Pinned source hashes, case-1 local matrices, multisets and permutations OK")


if __name__ == "__main__":
    main()
