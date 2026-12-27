# Changelog

## 2.0.0 (27 December 2026)

DOI 10.5281/zenodo.25676722.

Version 2 adds the bound volume and corrects how the single-strand chapters count sequences.

### The bound volume

`monograph/AG_monograph.pdf` is new in this release: the 17 chapters with a preface, an
epilogue, a guide to the verification scripts and a build record, with unified notation,
numbering, cross-references and bibliography. Version 1.0.0 contained the papers, the
contents page and the title page only.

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

First release: the 17 papers with their verification scripts, reference transcripts and input
data, the contents page and the title page. DOI 10.5281/zenodo.22943487.
