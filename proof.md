# Exact distance of the 480-qubit lifted Tanner code in PC-90103

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [ORCID](https://orcid.org/0009-0007-5002-697X)

**Theorem.** For case 1 of the [specified generator](https://github.com/QuantumSavory/QuantumExpanders.jl/blob/71058f87fc91c0d1f16e8932769a990b3e5609ef/test/test_lifted_quantum_tanner_table2.jl#L72-L99), the two CSS distances are

$$
d_X=d_Z=21.
$$

This gives $d=21$ for [PC-90103](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90103). It closes the gap between an upper estimate and an exact distance for this specific code. The proof is a finite exhaustive computation with two different covers of the low-weight supports. It does not assume sector equivalence.

## 1. Identify the instance

[Mian et al.](https://arxiv.org/pdf/2608.12509) report estimates in Table 3 and the data in Tables 10 and 11. Their paper includes another 480-qubit entry. Here the first permutation is the identity and the second has one-based image list $(1,2,5,6,3,4)$.

Use the [pinned local matrices and generating multisets](https://github.com/QuantumSavory/QuantumExpanders.jl/blob/71058f87fc91c0d1f16e8932769a990b3e5609ef/test/test_lifted_quantum_tanner_table2.jl#L22-L99). Write the two multisets as $(a_i)$ and $(b_j)$ and use $P$ for the second permutation. Use [OSCAR's left-to-right product](https://docs.oscar-system.org/v1.4/Groups/permgroup/) so $(xy)(i)=y(x(i))$. The zero-based index of qubit $(i,j,g)$ is

$$
q=60i+10j+\operatorname{index}(g),\qquad 0\le i<8,\quad 0\le j<6.
$$

Order the ten elements of $D_{10}$ lexicographically by their images of $1,\ldots,5$.

~~~text
12345 15432 21543 23451 32154 34512 43215 45123 51234 54321
~~~

Changing the iteration order in Julia only relabels coordinates and check rows. Given the Julia order, send our $q$ to the same $(i,j,g)$ in that order.

The [executable permutation assignments](https://github.com/QuantumSavory/QuantumExpanders.jl/blob/71058f87fc91c0d1f16e8932769a990b3e5609ef/src/lifted_quantum_tanner.jl#L40-L70) put the ones of the two translations at row $u$, column $a_i u$ and row $u$, column $u b_j^{-1}$ respectively. The [two block rows](https://github.com/QuantumSavory/QuantumExpanders.jl/blob/71058f87fc91c0d1f16e8932769a990b3e5609ef/src/lifted_quantum_tanner.jl#L145-L160) and the [permuted local codes](https://github.com/QuantumSavory/QuantumExpanders.jl/blob/71058f87fc91c0d1f16e8932769a990b3e5609ef/src/lifted_quantum_tanner.jl#L330-L340) therefore give the following table. Subscripts select columns, with $H_A,G_A,H_B,G_B$ the four local matrices.

| Checks | Left vertex | Left column | Right vertex | Right column |
|---|---|---|---|---|
| $H_X$ | $g$ | $H_{A,i}\otimes G_{B,j}$ | $a_i^{-1}g b_j$ | $H_{A,i}\otimes G_{B,P(j)}$ |
| $H_Z$ | $g b_j$ | $G_{A,i}\otimes H_{B,P(j)}$ | $a_i^{-1}g$ | $G_{A,i}\otimes H_{B,j}$ |

Each vertex has twelve syndrome coordinates. For local row indices $r,t$, put the bit in position $3r+t$. The check rows are grouped by layer, vertex and local row. This is a row permutation of the Kronecker order.

[instance.py](instance.py) constructs columns from the table. [audit.py](audit.py) independently constructs rows by applying the original translation matrices with group elements represented as affine maps modulo five. Their outputs match entry for entry. The checks have 240 rows each of weight twelve and binary ranks 236 each, and $H_X H_Z^T=0$. Thus $480-236-236=8$. An optional [source audit](check_source.py) verifies the pinned file digests and compares the first case's numerical data to the column implementation. The reproduction uses the formulas in the Julia files. It does not need a Julia runtime.

## 2. Two upper bounds

The following supports use the zero-based order above.

~~~text
X  42 44 104 105 164 165 342 345 402 405 423 426 429 433 436 449 450 456 460 470 473
Z  50 53 110 111 170 171 351 353 411 413 420 426 433 440 449 450 453 459 466 469 476
~~~

For each support, [audit.py](audit.py) checks 21 distinct indices, zero syndrome against the opposite checks, and rank 237 after appending the word to its own rank-236 stabilizer rows. This proves both upper bounds independently of the lower-bound computation.

## 3. Why the small-support search is exhaustive

Fix either sector. For the X search put $H=H_Z$, $S=H_X$, and interchange them for Z. The problem is to exclude $v$ of weight at most 20 with $Hv^T=0$ and $v\notin\operatorname{row}S$.

View each qubit as an edge between the two vertices in its row of the table. Keep parallel edges distinct. Every vertex has 48 incident edges, one for each pair $(i,j)$, since the group translations are bijections. The syndrome at a vertex is the sum over $\mathbb F_2$ of its selected local columns. Those 48 columns are all nonzero and distinct. Indeed the two lists of tensor factors each have nonzero distinct columns, and over $\mathbb F_2$ equal nonzero simple tensors have identical factors. Both searches check this minimum-weight condition directly as well.

Consequently each occupied vertex has at least three incident selected edges. The degree sum on **each** side equals the physical weight. At weight at most 20 there are at most six occupied vertices per side. The following cases cover every word.

### Case A. At most five occupied vertices on both sides

Pad the right support to any five vertices. On the left choose the three largest occupied degrees, padding with unused vertices if necessary. Call this three-element set $U$ and leave its edges to the five chosen targets unrestricted.

- With at most three occupied left vertices no additional local word is needed.
- With four, the smallest degree is at most $\lfloor20/4\rfloor=5$.
- With five, the two smallest degrees are both at most four. Otherwise the degree sum is at least $3+4\cdot5=23$.

Enumerate all $\binom{10}{5}\binom{10}{3}=30\,240$ choices. Outside $U$ take either no word, one nonempty local zero-syndrome word of weight at most five, or two such words on distinct vertices of weight at most four each. Use only edges reaching the chosen right set. This covers Case A even if some of the padded vertices stay empty.

### Case B. Six occupied vertices on at least one side

Orient such a side as the source. With six active sources, four or more must have degree exactly three. Otherwise the degree sum would be at least $3\cdot3+3\cdot4=21$. Select four degree-three sources, leaving two unrestricted sources. Pad the target support to six vertices.

For each of $\binom{10}{6}\binom{10}{2}=9\,450$ choices, enumerate the four distinct outside sources and a weight-three zero-syndrome local word on each, reaching the chosen targets. Run this case in both orientations. The orientation switch in [replay.cpp](replay.cpp) swaps both endpoints **and** their local columns, thus simply permuting rows of the same syndrome system.

## 4. Exact completion and the logical test

For any choice above, let $F$ be all unrestricted edges and $w$ the outside words together. Their supports are disjoint from $F$. Every completion is a solution of

$$
H_F x^T=H w^T.
$$

Local outside words already solve their source equations. The two remaining layers occupy at most eight blocks and hence 96 syndrome bits. The solver checks that the unrestricted bits fit its 128-bit mask. Build an echelon basis of the columns on $F$ while tracking the associated qubit subsets. A dependent column gives a null vector with its own new bit set. These vectors are independent, and there is one for each nonpivot column, so they span $\ker H_F$.

Reducing the right hand side produces a residual and a particular subset. Reduction against a fixed ordered echelon basis is linear, so the program reduces each short word once and adds the results by XOR. A nonzero residual forbids a completion. For a zero residual all completions are the particular subset plus **every** combination of null vectors. Their weights are the outside cost plus the population count on $F$.

For the logical test, extend the 236-dimensional row space of $H$ to a basis of $(\operatorname{row} S)^\perp$ of dimension $480-236=244$. [audit.py](audit.py) constructs the eight extra vectors and verifies orthogonality and rank. For $Hv^T=0$, zero pairing with all eight is equivalent to membership in $\operatorname{row}S$ by double orthogonal complementation. The eight pairings are carried through elimination as eight bits. This checks the whole logical quotient, including arbitrary sums of logical representatives.

## 5. Results and independent enumeration

The complete [fast replay output](check_output.txt) gives these counts. Each vector is counted with its branch multiplicity, including zero where appropriate.

| Logical sector | Case | Systems | Largest nullity | Compatible outside choices | Vectors | Logical weight ≤20 |
|---|---|---:|---:|---:|---:|---:|
| X | A | 30,240 | 15 | 4,167,212 | 777,138,747 | 0 |
| X | B, left | 9,450 | 3 | 916,691 | 1,552,206 | 0 |
| X | B, right | 9,450 | 4 | 902,975 | 2,171,540 | 0 |
| Z | A | 30,240 | 15 | 4,297,757 | 586,209,842 | 0 |
| Z | B, left | 9,450 | 4 | 912,492 | 2,233,296 | 0 |
| Z | B, right | 9,450 | 4 | 907,617 | 1,561,271 | 0 |

The implementation also detects weight-21 logicals as a positive control. The cover is exhaustive only through 20, so the counts at 21 do not enumerate distinct minimum logicals.

A separate [first search](exhaust.cpp) always takes three unrestricted sources and six targets. Cases with five or fewer sources follow the Case A rule with one more target allowed. With six active sources the three smallest degrees must all equal three, since even the third smallest being four would require at least $2\cdot3+4\cdot4=22$ edges. Thus it suffices to add the choice of three outside weight-three words. This search works with all 240 syndrome rows, enumerates nullspace combinations in Gray order and checks membership by direct stabilizer reduction. Its [complete counters](counts.txt) likewise show zero logicals through 20 and supply the witnesses in Section 2.

The two covers contain 1,370,866,902 and 64,235,425,293 candidate occurrences respectively. Neither result uses random trials, a time limit, a lower bound taken from an earlier search or an X/Z symmetry assumption. Together with the rank-increasing witnesses this proves the theorem. $\square$
