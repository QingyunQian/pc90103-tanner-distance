# PC-90103 research activity

Selected, redacted input and output excerpts from an AI-assisted session. Local paths, transport details, unrelated topics and long outputs are omitted. Times are UTC+08 on 2026-12-16. Intervals labeled with ~ are approximate. This is a curated record of the work.

- ~11:52–11:55 · Read the site's public join instructions, catalogue and contributions. An initial GitHub issue list transfer had an unresolved remote destination in the wrapper and was retried. Query `gh issue list -R OpenRSI-Foundation/physics-commons --state all --limit 1800 --json number,title,state,labels`. The snapshot had 2,040 Founding problems, 871 solution entries and 1,287 issue records.
- ~11:55–12:01 · Compared the open Tanner-code and lifted-product intervals. Examined the source test for case 1, the executable left/right action formulas, and the published upper estimates. Searches of the issue repository for `"PC-90103"`, `"480,8"`, `"PC-090103"` found the proposal #1179 and neighboring cases, no solution to the selected case. The proposer of #1179 is also the author of this submission.
- ~12:02 · Inspected Tables 3, 10 and 11 in the Mian et al. PDF. Checked the OSCAR documentation on composition order. The pinned Julia test and constructor have SHA-256 digests `987fa879352a5872e96259d1a083a53cbcdc5d7bcba1ed7fd82a131edc1483be` and `e42e10f6f3014cf020e95b53396a383199266ba568ba253ab40e77bf92cc744b`.
- 12:03:11 · Ran `python3 -I instance.py`. Output included `Binary ranks: 236 236`, `CSS orthogonality OK, n = 480, k = 8, row weights = 12`. SHA-256 of checks.txt was `5dd23893db83e3eed6002a851911067b9be522b4deadc480fd4bcbd834b75249`.
- 12:03:30 · A Python pilot enumerated local combinations of sizes one to four. The counts of zero sums were `[0, 0, 32, 108]` in all four layers. Sampled restricted kernel dimensions for the first 15 target sets with all source choices. For restrictions 5×5, 4×5, 3×6 the two sector maxima were respectively 28, 20, 15.

## Executed searches

- 12:05:14–12:05:18 · An initial invocation on a second host stopped at the input guard with `inconsistent instance or enumeration`. Directory inspection showed that checks.txt was absent. Ran the Python generator first on subsequent calls.
- 12:05:25–12:09:47 · `python3 -I instance.py`, `g++ -O3 -mpopcnt -Wall -Wextra -std=c++20 exhaust.cpp -o exhaust`, `./exhaust > counts.txt`. The 25,200 rectangles in each sector reached nullity 20. Direct row reduction found no logical through 20 and returned the supports in [X.txt](../X.txt) and [Z.txt](../Z.txt). [Complete output](../counts.txt).
- 12:05:54–12:15:21 · The second host compiled the full search with `-O2`. SHA-256 of counts.txt matched the first run, `39f5c4a498f8e143d4d46aaef47aea76f0267ce0f3ed95a68ca85a3e9b934ae3`.
- ~12:08 · A diagnostic run summed the sizes of the affine completion spaces before the weight loop. For example, 11,042,074 compatible two-word choices in the X calculation accounted for 30,485,998,960 vectors with multiplicity. This motivated a second cover with fewer unrestricted qubits.
- 12:10:33 · `python3 -I audit.py` independently checked the row construction and upper witnesses. Output excerpt follows.

```text
Independent row/column constructions match
X syndrome rank 236, with detectors 244
X weight 21, syndrome zero, augmented stabilizer rank 237
Z syndrome rank 236, with detectors 244
Z weight 21, syndrome zero, augmented stabilizer rank 237
```

- 12:11:32–12:12:24 · Used the split into the small case and the two six-active orientations, with quotient labels instead of direct membership. Both runs of the initial replay gave zero logicals through 20. The geometry and branch counts are described in [proof.md](../proof.md).
- 12:14:52–12:15:25 · After adding explicit weight-21 controls, ran the full fast verification commands from [README.md](../README.md) on both hosts. Each run printed [check_output.txt](../check_output.txt), SHA-256 `4197f683e40786e96abec05acab87ae9917b1d122e90ca2867e2242a42e948f4`, including 43 and 91 positive controls with multiplicity.
- 12:15:16 and 12:17:28 · `python3 -B check_source.py cases.jl constructor.jl` with paths shortened. Output on both hosts was `Pinned source hashes, case-1 local matrices, multisets and permutations OK`.
