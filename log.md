# Research log for PC-90103

All times below are on 2026-12-16 in UTC+08. Early intervals are approximate. The [activity record](trace/activity.md) lists selected queries, commands and outputs.

## 11:52–12:01 · Selection and source checks

Cross-checked the Physics Commons catalogue with the solutions index and GitHub issues including closed issues. Compared several unresolved code-distance instances. Chose the 480-qubit code because its check equations split into two sets of ten local blocks, each of rank 12. Read the source paper and the exact Julia test and constructor from the problem. The constructor's sparse row and column assignments fix the permutation convention. The paper also has a different 480-qubit case. The requested second permutation is [1,2,5,6,3,4].

## 12:02–12:04 · Local weight structure

A Python reconstruction gave ranks 236 and 236. A local check block has no word of weight one or two, 32 of weight three and 108 of weight four. Thus a support of total weight at most 20 touches at most six vertices per side. A preliminary sample of 15 sets of target vertices found nullities up to 28 on five-by-five restrictions. Direct enumeration on all such rectangles could waste substantial work. With three unrestricted source vertices and six target vertices the sample maximum was 15. The plan is to enumerate low-weight words on the remaining source vertices, then solve for the unrestricted ones by linear algebra.

## 12:04–12:10 · First exhaustive search

Used three unrestricted sources, six allowed targets and local short-word lists of weight at most five. The whole search tests stabilizer membership by binary row reduction. A first invocation on the second host failed its input check because checks.txt had not yet been generated there. Ran instance.py before the next invocation. A separate workload diagnostic counted branch multiplicities with the final vector loop omitted. That diagnostic was never used as an exclusion.

The full run on the first host found weight-21 witnesses in both sectors. All lower weights gave zero logicals. The largest dimension of a restricted nullspace was 20. The full counters are in [counts.txt](counts.txt).

## 12:10–12:16 · Independent proof and positive controls

Rebuilt the checks from rows using signed affine maps mod five, then verified the two witnesses by rank increase. Used an eight-bit test for the logical quotient and split the support cover into the small and six-active cases. This avoids using direct stabilizer reduction in the independent verifier and reduces the largest restricted nullity to 15. The two-host replay agreed. Added the weight-21 positive controls, which reported 43 and 91 hits with multiplicity in the two small cases. The complete first search also finished on the second host with identical counters. The [fast transcript](check_output.txt) is the reviewer-facing check.

The optional source-data audit compared the Julia input files to the input in instance.py. It checks both file digests, local binary matrices, repeated generators, group identifier and permutations. Both runs use the explicit Julia formulas translated into Python. Neither requires executing the Julia package.

## Reproduction

Use the commands in [README.md](README.md). The proof is specific to the supplied case. No completeness claim is made about the list of weight-21 words.
