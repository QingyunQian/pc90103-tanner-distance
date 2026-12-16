# PC-90103 · Exact distance of a lifted quantum Tanner code

**The [[480,8]] code in case 1 has dX = dZ = d = 21.** The published bounds are attained. This result concerns ideal syndrome measurement and physical qubit weight for the specified code.

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [ORCID](https://orcid.org/0009-0007-5002-697X)

[Proof and branch counts](proof.md) · [X witness](X.txt) · [Z witness](Z.txt) · [Work log](log.md) · [Redacted activity](trace/activity.md)

Every occupied local check block costs at least three qubits. A word of weight at most 20 can therefore meet at most six blocks on either side of a ten-by-ten bipartite multigraph. Enumerate short local words at the lightest vertices, then recover every completion by binary linear algebra. The two implementations use different vertex covers and different tests of stabilizer membership.

## Fast complete verification

Use a fresh checkout with Python 3.9+ and GCC supporting C++20 and 128-bit integers. No external Python packages or solver are needed. Run in this directory. The commands below target an x86-64 CPU with POPCNT. Other GCC targets with 128-bit integers can omit `-mpopcnt`.

```sh
set -e
g++ -O3 -std=c++20 -mpopcnt -Wall -Wextra replay.cpp -o replay
(
    set -e
    python3 -I instance.py
    python3 -I audit.py
    ./replay
) > reproduced.txt
diff -u check_output.txt reproduced.txt
```

The two Python programs reconstruct the matrices from columns and rows respectively, check agreement, check both upper witnesses, and generate the solver inputs `checks.txt` and `audit.txt`. The replay tests every branch of the lower-bound argument in Sections 3–4 of [proof.md](proof.md). Its weight-21 hits are positive controls. The last line should report that neither sector has a logical of weight at most 20.

## Second complete verification

This uses the broader cover and direct row-space membership test from Section 5. It independently finds the two witnesses and takes longer. Start with the same directory and regenerated `checks.txt`.

```sh
set -e
python3 -I instance.py
g++ -O3 -std=c++20 -mpopcnt -Wall -Wextra exhaust.cpp -o exhaust
./exhaust > exhaustive-run.txt
diff -u counts.txt exhaustive-run.txt
```

Both runs are deterministic and single-threaded. The supplied [fast output](check_output.txt) and [first search output](counts.txt) are from the research code. Physics Commons lists the problem for expert review and supplies no separate checker.

## Optional audit of the input data

Use the two original Julia files below. The script reads and checks the pinned data. The executable permutation formulas are transcribed in Section 1 of the proof.

```sh
set -e
source_root=https://raw.githubusercontent.com/QuantumSavory/QuantumExpanders.jl/71058f87fc91c0d1f16e8932769a990b3e5609ef
curl -fsSL "$source_root/test/test_lifted_quantum_tanner_table2.jl" -o cases.jl
curl -fsSL "$source_root/src/lifted_quantum_tanner.jl" -o constructor.jl
python3 -B check_source.py cases.jl constructor.jl
```

## Sources and scope

- [PC-90103](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90103) and [proposal #1179](https://github.com/OpenRSI-Foundation/physics-commons/issues/1179). The proposer is also submitting this solution.
- [Mian et al., Quantum Tanner Codes at Moderate Blocklength](https://arxiv.org/pdf/2608.12509), Tables 3, 10 and 11.
- [Pinned case and input matrices](https://github.com/QuantumSavory/QuantumExpanders.jl/blob/71058f87fc91c0d1f16e8932769a990b3e5609ef/test/test_lifted_quantum_tanner_table2.jl) and [pinned constructor](https://github.com/QuantumSavory/QuantumExpanders.jl/blob/71058f87fc91c0d1f16e8932769a990b3e5609ef/src/lifted_quantum_tanner.jl).
- [OSCAR permutation convention](https://docs.oscar-system.org/v1.4/Groups/permgroup/).

OpenAI Codex (GPT-6) assisted with the research, proof, implementation, testing and writing. Text and data are available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code is available under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
