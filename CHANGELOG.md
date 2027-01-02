# Changelog

## Unreleased (1 January 2027)

The seventeen papers under `papers/` (chapters 1 to 17) give the affiliation of Ruqing Chen as
"Independent Researcher, Montreal, Québec, Canada" in place of GUT Geoservice Inc. Only the author
block of each paper changes, together with its recompiled PDF: every PDF has the same number of
pages as before, and its text differs from the previous build in that one line. No statement,
number, script or transcript is touched. The bound volume prints no affiliation and is unchanged.
The copies archived on Zenodo keep the affiliation they were issued with (version 2.1.0,
DOI 10.5281/zenodo.25676722; the paper of chapter 12, DOI 10.5281/zenodo.22950095).

## 2.1.0 (27 December 2026)

DOI 10.5281/zenodo.25676722.

This version works through the list of known issues of 2.0.0 and the rest of the review
made for that release, chapter by chapter. Every item was checked against the text and, where
it is a number, recomputed, before anything was changed. The bound volume has 171 pages.

Three corrections change numbers or statements that a reader may have used:

- the mod-7 nullities of *E. coli* in chapter 6 (a faulty routine; table below);
- the connected-count routine of chapter 8 ignored contents that are their own reverse
  complement. The headline count 909 103 210 at `k` = 10 is not affected, because φX174 has
  no such content there, and it is recomputed from scratch in the build of this version;
- the hardness result of chapter 10 is for even `k`, and the hardness of counting box points
  is no longer claimed.

### Chapters 1 to 4

- Theorem on a single repeat (ch. 1): the hypothesis now says that the word occurs exactly `r`
  times and that its `k`-mers are distinct; without this the statement was false. The same
  repair is made to the clean hypothesis of chapter 3.
- Chapter 3 no longer calls the connector digraph `D_w` the skeleton: `D_w` can itself contain
  chains. Loops are kept and count in the out-degree, in chapters 1, 3 and 4.
- Chapter 2: the remark on long reads tested the constraint "the tree arc is the last exit",
  which is not what a spanning read gives; it now says so. A computed example shows that the
  directed chip distance is not symmetric.
- Chapter 4: the proposition on detachments prints its witness graph and all nine groups
  (`Z/25` occurs twice), with a proof. The negative results are stated as what is proved: there
  is no presentation by rotation classes of pairwise patterns. The base-pointed case is open.
- The tower remark of chapter 1: `G_{k+1}` is a quotient of the traversed part of the line
  digraph, not a spanning subgraph.
- Ukkonen and Pevzner are cited where interleaved repeats are discussed.

### Chapters 5, 7 and 8

- Theorem on merging (ch. 5) is restated with the clean hypothesis on both strands, with a
  full proof. The linking form does not depend on a sink (see chapter 6).
- Chapter 7: new lemma, `d(T)` divides every multiplicity, so one content of multiplicity one
  makes every reconstruction aperiodic and the lattice sum is the count itself. The script
  prints that this holds for φX174 at `k` = 9 to 13.
- The rows for `k` = 13 in chapters 7 and 8 were wrong. With the convention now stated for a
  sequence with no repeated `k`-mer they read rank 1, two box points, `#DS` = 2.
- Chapter 7: "never free on vertices and contents at once" was backwards.
- **Chapter 8, `count_connected`.** The routine ignored self-reverse-complementary contents.
  Against a point-by-point determinant test it was wrong on 217 of 561 random sequences that
  have such contents and right on all 529 that have none; corrected, it agrees on all 1090.
  At `k` = 11 the count 218 is unchanged and the peak state count is 100, not 136.
- Chapter 8: the unproved statement that `ec(D_10)` bounds `#DS` from above is removed;
  pathwidth is stated up to an additive constant; the explanation of the wide genome order by
  interleaving is marked as a heuristic; an unsupported sentence about *E. coli* is removed.

### Chapter 6

- **The mod-7 nullities of *E. coli* were wrong and are recomputed.** The sparse elimination
  routine `nullity_mod_p` required its pivot column to be the index of an unused pivot row and
  dropped a non-zero row, uncounted, when no such column was left. It therefore overestimated
  the nullity. The routine is rewritten with rows and columns kept apart, and a new check (S)
  compares it with dense Gaussian elimination on 600 random signed multigraphs at `p` = 2, 3, 7
  (1800 comparisons, no disagreement). The corrected values:

  | `k` | signed quotient, 2.0.0 | corrected | one strand, 2.0.0 | corrected |
  |---:|---:|---:|---:|---:|
  | 31 | 7441 | 4921 | 3496 | 92 |
  | 51 | 6581 | 4351 | 3201 | 126 |
  | 75 | 5864 | 3815 | 2996 | 170 |

  The table of the chapter gains the number of vertices interior to the 7-divisible subgraph
  (4877, 4326, 3792), which by the lemma on `p`-divisible subgraphs is a lower bound for the
  nullity. The sentence that the single-strand figures are "roughly half" is replaced: they
  are a fiftieth to a twentieth. The one-strand quantity is now defined in the text: the
  nullity of the Laplacian of the undirected shadow of `G_k`.
- The linking form is defined in the presentation without a sink,
  `K(D_k) = Z^V_0 / Δ^T Z^V`, with proofs that it is well defined and symmetric. The formula of
  2.0.0 used the inverse of the full Laplacian, which is singular.
- The general clause of the theorem on the `p`-rank gain is restated as an equality of
  nullities, with the interior vertices removed from the smaller graph; as stated in 2.0.0 the
  two matrices were congruent and the gain was zero.
- The theorem on the anti-automorphism: the condition is that the adjacency matrix is not
  symmetric, and "over any ring" is removed. The statement that a signed chain does not split
  is now attributed to the table that shows it, not to the theorem. Three sentences that
  claimed more than the theorem proves are reworded.
- The orders at `k` = 9 have 121 and 199 digits, not 124 and 205. The battery has ten checks.
  Bidirected graphs are credited to Edmonds and their identification with oriented signed
  graphs to Zaslavsky.
- `bidirected_sandpile.py`: 10/10. The *E. coli* check now takes seconds instead of minutes.

### Chapters 9 and 10

- Chapter 9: the proposition on the Grassmann polynomial is true for its top-degree component
  only, and is restated so. **The exactness of `#DS(φX174, 10)`** rested on an unproved bound;
  it now rests on a lemma that is proved: the half-sum is at most 8.6 · 10^27, far below the
  product of the five primes, about 2^155. The value 31 925 753 246 212 is unchanged.
- Chapter 10: the corollary is `#P`-hardness of `#DS` for even `k`, in the worst case, with
  `k` of order `log |S|`; for fixed `k` the lattice sum is polynomial. The lemma that makes the
  reduction deterministic has a complete proof. Hardness of counting the box points is not
  claimed: it would follow from hardness of counting Eulerian orientations of 4-regular
  graphs, which the chapter does not prove. The title no longer says "no closed formula".
- Chapter 9 cites Berezin, Caracciolo et al. and Abdesselam, and has a scope section.

### Chapters 11 and 12

- Chapter 11: the inversion lattice is all of the anti-invariant lattice when the double cover
  is connected, not always. The proof uses walks and strong connectivity, now stated. The
  exceptional case of the closure computation is settled by computation.
- **Chapter 12, the DNA proposition.** A strand-invariant local encoder depends only on the
  double-stranded spectrum if it is additive; without that hypothesis the statement was false,
  and a counterexample is given. The fibre of φX174 belongs to window 11, not 10.
- Chapter 12, numbers and labels: "up to 15% of positions" is 20%; the zinc-finger statistic
  is for C2H2 proteins, the annotation has no KRAB field; the first and last `(k−1)`-mers
  coincide for 452, 28 and 1 proteins at `k` = 2, 3, 4; "every local encoder separates the
  proteome" is replaced by a true statement. Four sentences about non-local models that went
  beyond the evidence are softened or removed. The download date of the proteome and the
  treatment of duplicates and of selenocysteine are stated. A limitations paragraph is added.
- These corrections to chapter 12 apply equally to the separately published paper,
  doi:10.5281/zenodo.22950095, which is not changed by this release.

### Chapters 13 and 14

- Chapter 13: the corollary comparing with `Hom(π₁, S_p)` used the wrong cycle rank; it is
  `1 + Σ(n_s − 1)`, the comparison is a strict inequality for `p ≥ 2`, and the example is
  6^7 = 279 936, not 6^3. Two copy-number shapes missing from the list are added. The
  proposition on covers says what its proof shows.
- Chapter 14: the strain groups of orders 38 and 84 depend on the pool; the strain alone gives
  `Z/4`. The two computations agree on 24 pools, not 28. The rank increments decrease from the
  fifth strain on, not the third. A remark after the definition says what the recombination
  group counts: it is non-zero for substitutions with no recombination at all.

### Chapters 15 to 17

- Chapter 15: every number in the section on the ribosomal operons and insertion sequences is
  now one that the script prints; several were not. The balance check runs on every vertex.
- Chapter 16: the theorem counts field operations for an elimination order of bounded width.
  The elimination is linear for each prime; a new corollary gives the cost of the integer,
  quadratic, and the script recombines one instance by the Chinese remainder theorem. At the
  sizes of the scaling table only residues modulo two primes are computed, and the text says
  so. The title is changed accordingly.
- Chapter 17: the reduced Laplacian of the "BEST identity" is triangular, so the identity is a
  product formula; it is stated and proved as one. The proposition on vertices is proved for
  real weights and stated as verified for integer weights.

### Throughout

- Narrative about how the chapters came to be written ("the specification of this chapter",
  "what was asked") is replaced by statements a reader can follow.
- Seven references are added. They were entered from memory and their DOIs have not been
  checked against Crossref, unlike the other entries of the bibliography.
- Script check totals: chapter 6, 9 → 10; chapter 9, 7 → 8; chapter 12, 5 → 6; chapter 16,
  6 → 7. Reference transcripts are regenerated wherever a script changed.

### Not done

- The standalone papers in `papers/` are still the texts of version 1.0.0. The chapters of
  the bound volume supersede them.
- Literature that the review asked for and that is not yet in the bibliography: on phasing
  and pan-genome graphs (chapters 13 and 14), on sparse elimination and on isoform
  quantification (chapters 16 and 17), and on sandpile groups of random graphs (chapter 3).
- Exact group orders for the *E. coli* skeletons at `k` = 75, 51, 31 (chapter 15); a real
  variation graph in chapter 16 and a real gene model in chapter 17; worked examples and
  figures in the chapters that have none.
- "Half-edge" in chapter 6 is used as in version 1; the review questioned the term.

## 2.0.0 (27 December 2026)

Released on GitHub as tag `v2.0.0` only; it was not deposited on Zenodo. Superseded by 2.1.0.

Version 2 corrects how the single-strand chapters count sequences. The bound volume,
`monograph/AG_monograph.pdf`, has 160 pages (version 1.0.0: 154).

### Correction: Eulerian circuits are not sequences (chapters 1, 2, 3 and 15)

The de Bruijn graph `G_k` has the `k`-mers as vertices and the `(k+1)`-mers as arcs. Its
Eulerian circuits spell the circular sequences with the same `(k+1)`-mer spectrum, and the
BEST theorem counts circuits in which parallel arcs are distinguished. Version 1 called the
BEST count `|K| · ∏(d⁺−1)!` the number of sequences with the same `k`-mer spectrum. That is
wrong in two ways: the spectrum is that of the `(k+1)`-mers, and the number of sequences is the
BEST count divided by `∏ m(e)!` over the `(k+1)`-mers `e` of multiplicity `m(e)`.

- **Chapter 1.** The definitions, the counting convention and the decomposition proposition are
  restated, with a proof. The two sequences with equal degree data have 4 and 256 Eulerian
  circuits and 1 and 16 sequences (version 1: "4 and 256 reconstructions"). A single repeat of
  multiplicity `r` has `(r−1)!` sequences at every `k`; two repeats have 1, 1 and 2 (disjoint,
  nested, interleaved). The table for φX174 gains the number of sequences: 4 305 354 316, 33, 2
  and 1 at `k` = 10, 11, 12, 13.
- **Chapter 2.** The sandpile group acts on circuits with labelled arcs. It acts on sequences
  only where no `(k+1)`-mer is repeated, which is the case of φX174 at `k` = 12. "The 12-mer
  spectrum" of version 1 is the spectrum at `k` = 12, the 13-mers.
- **Chapter 3.** New corollary: for clean repeats the number of sequences is
  `|K(D_w)| · ∏(r_i−1)!`, independent of `k`. The length-driven summand of the group is
  cancelled exactly by the divisor and was never an ambiguity of the sequence. A chain step
  made of different unitigs is not cancelled; φX174 at `k` = 12 is the example, and the table
  no longer labels its `Z/2` length-driven.
- **Chapter 15.** *E. coli* K-12 at `k` = 150 has 10^20735 Eulerian circuits and 10^38.88
  sequences with its 151-mer spectrum (version 1 gave the first number as the number of
  sequences). At `k` = 31 it has 10^336.33. A new section and table give the computation.

The papers in `papers/` for these four chapters (Bio 1, 2, 3 and 5) are the version 1 texts and
still contain the error. The chapters of the bound volume supersede them.

### Smaller corrections

- Chapter 2: the single-repeat example has `K = (Z/3)^3`, not `(Z/3)^2`; the battery has eight
  checks, not seven.
- Chapter 3: the connector digraph `D_w` keeps its loops; six of the seven large factors of the
  φX174 skeleton group are prime, and the seventh is 6561 = 3^8.
- Chapter 15: `G_150` has 4 594 348 vertices (4 641 652 is the number of arcs); the φX174
  cross-check lists `k` = 12, 11, 10, 9 in that order.
- Figure 1, panel c: the arborescences `T_b` and `T_d` were attached to each other's sequence.

### Figures

The five overview figures of `figures/` are now in the bound volume, in chapters 2, 8, 10, 12
and 16.

### Scripts and reference transcripts

- `dbg_sandpile.py` (chapter 1): new check (S), four rows, 34/34.
- `repeat_splitting.py` (chapter 3) and `ecoli_sandpile.py` (chapter 15) print the numbers of
  circuits and of sequences; the checks are unchanged, 7/7 and 6/6.
- `code/generate_figures.py`: figures 1 to 3 regenerated.

### Known issues, not corrected in this version

A review of the whole volume for this release reported the following. They are open in 2.0.0;
each will be checked and corrected in a later version.

- **Chapter 6.** The mod-7 nullities for *E. coli* (7441, 6581, 5864, and 3496, 3201, 2996 on
  one strand) come from a sparse elimination routine, `nullity_mod_p`, that can overestimate
  the nullity. The values have not been recomputed and should not be relied on. The formula
  for the linking form uses the inverse of a singular Laplacian and needs a sink-free
  presentation.
- **Chapter 7.** The rows for `k` = 13 of the rank table, and of the corresponding table of
  chapter 8, should read rank 1 and `#DS` = 2. The lattice-sum theorem counts periodic
  reconstructions with weight `1/d(T)`; the later chapters quote it unweighted, which is
  correct for the instances treated but is not stated.
- **Chapter 9.** The proposition identifying the Grassmann polynomial with a determinant holds
  for its top-degree coefficient only. The bound `#DS ≤ ec(D_k)` used to justify the exactness
  of the modular computation of `#DS(φX174, 10)` is not proved; the number itself is
  cross-checked by the independent methods described in the chapter.
- **Chapter 10.** Hardness of counting the box points is attributed to a result on graphs of
  unbounded degree, while the construction realises degrees 2 and 4 only. The lemma that makes
  the reduction deterministic is proved in sketch.
- **Chapter 12.** The proposition on strand-invariant DNA encoders needs the hypothesis that
  the encoder is additive (sum- or mean-pooled). The word length of the double-stranded fibre
  is `k` + 1 = 11, not 10. "Up to 15% of positions" should be 20%, and the zinc-finger
  statistic is for C2H2 proteins, not KRAB proteins.
- **Chapter 13.** The corollary comparing the count with `Hom(π₁, S_p)` uses the wrong cycle
  rank, and its exception clause does not hold. The list of copy-number shapes omits two.
- **Chapter 14.** The orders 38 and 84 of the strain groups depend on the pool and are not
  what separate sequencing would give. The number of pools on which the two computations are
  said to agree, 28, does not match the transcript.
- **Chapter 16.** The elimination is linear per prime; the large determinants are computed
  modulo two primes and are not recombined to integers.
- **Chapter 17.** The reduced Laplacian of the BEST identity is triangular, so the identity is
  an elementary product formula. The integer half of the vertex proposition is not proved.
- **Papers.** The papers of chapters 1, 2, 3 and 15 have not been corrected (see above).

## 1.0.0 (24 September 2026)

First release: the bound volume (17 chapters, 154 pages) and the 17 papers with their
verification scripts, reference transcripts and input data. DOI 10.5281/zenodo.22943487.
