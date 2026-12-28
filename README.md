# Algebraic Genomics

### The Combinatorics of Sequence Reconstruction and Representation

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25676722.svg)](https://doi.org/10.5281/zenodo.25676722)
[![Code: MIT](https://img.shields.io/badge/code-MIT-blue.svg)](LICENSE)
[![Texts: CC BY 4.0](https://img.shields.io/badge/texts%20%26%20data-CC%20BY%204.0-lightgrey.svg)](LICENSE-CC-BY-4.0.md)
[![Python 3.12 tested](https://img.shields.io/badge/python-3.12%20tested-informational.svg)](requirements.txt)

**Ruqing Chen** · monograph, Papers Bio 1–19 · archived on Zenodo, DOI
[10.5281/zenodo.25676722](https://doi.org/10.5281/zenodo.25676722) · version 2.1.0, released 27 December 2026
([what changed](CHANGELOG.md))

> Exact Eulerian reconstruction, double-stranded spectral fibres, sandpile groups, and the
> computational complexity of sequence space.

A genome's *k*-mer data determine it only up to a **fibre**: the set of sequences with the same data.
For one strand the fibre is spelled by the Eulerian circuits of a de Bruijn graph. Their number is the
BEST determinant, which factors into a local part and a global part, the order of the sandpile group;
the number of sequences is that count divided by the multiplicities of the repeated words, and
the sandpile group splits along the repeats (Part I). For two strands the fibre is a union of such sets
over the points of a lattice in a box. Its size is a lattice sum of determinants. We compute it exactly
for φX174 at *k* = 10, **#DS = 31 925 753 246 212**, and prove that for even *k* the problem is
**#P-hard**, so no polynomial-time formula is correct on all inputs unless FP = #P (Part II). The fibre is traversed by explicit moves. These are chips on one
strand, and transpositions and inversion flips on two. The same fibres are exactly what local sequence
encoders cannot see (Part III). Where the problem is tractable it is so for a reason that can be named:
bounded frontier or elimination width, repeat-only compaction, or linear structure (Part IV).

Every chapter ships with a **verification script that reproduces its numbers exactly**, and one command
rebuilds and re-checks the whole monograph.

---

## Figures

| | |
|---|---|
| ![Fig 1](figures/fig1_sandpile_torsor.png) **1 · Part I.** Two interleaved repeats: the sandpile group ℤ/2 acts on the two reconstructions by one rotor-routing chip. | ![Fig 2](figures/fig2_double_cover.png) **2 · Part II.** φX174 double cover *D*₁₂ with the involution ρ and its palindromic vertex; frontier width 26 (greedy) vs 62 (genome order) at *k* = 10. |
| ![Fig 3](figures/fig3_sharpP_reduction.png) **3 · Part II.** #DS = 2ε(*G*): palindromic vertices turn box points into Eulerian orientations, hence #P-hardness. | ![Fig 4](figures/fig4_spectral_fibre.png) **4 · Part III.** ZNF91 and a fibre-mate: same 25-spectrum, identical 68-dim PseAAC and CNN output, permuted zinc fingers. |
| ![Fig 5](figures/fig5_snarl_schur.png) **5 · Part IV.** Snarl elimination is a Schur (Kron) reduction; the snarl order runs in linear time. | |

All figures are regenerated, and every number in them re-checked, by `python code/generate_figures.py`.

---

## Chapter matrix

Folders are numbered by **monograph chapter**, `Ch01` to `Ch17`, without gaps. The paper's own series
number stays in the folder name (`Ch10_Bio_19_…`), because the papers cite one another by it. Bio 15,
16 and 18 were specified and then withdrawn before being written, so those numbers are retired, not
missing. Chapter 12 is joint work with Zhengyi Chen and carries no Bio number; the paper is published separately, [doi:10.5281/zenodo.22950095](https://doi.org/10.5281/zenodo.22950095), with its own repository [spectral-fibres](https://github.com/Ruqing1963/spectral-fibres).

Checks = the chapter script's own battery (`TOTAL a/b passed` in its reference transcript).
*quick*: runs in `build_all.py --quick`; *full*: only in `--full`.

| ch. | Part | paper | folder | core result | checks |
|---:|:---:|---|---|---|:---:|
| 1 | I | Bio 1 (XIV) | [`Ch01_Bio_01_Critical_Groups`](papers/Ch01_Bio_01_Critical_Groups) | BEST = local factor × \|𝒦(G_k)\|; equal degree data can give 4 vs 256 Eulerian circuits and 1 vs 16 sequences; interleaving adds ℤ/2 | 34/34 quick |
| 2 | I | Bio 2 (XV) | [`Ch02_Bio_02_Rotor_Routing`](papers/Ch02_Bio_02_Rotor_Routing) | 𝒦 acts simply transitively by rotor-routing; φX174 at *k*=12: 𝒦 = ℤ/2, two reconstructions one chip apart | 8/8 quick |
| 3 | I | Bio 3 (XVI) | [`Ch03_Bio_03_Repeat_Splitting`](papers/Ch03_Bio_03_Repeat_Splitting) | 𝒦 ≅ ⊕(ℤ/r_c)^(ℓ_c−1) ⊕ 𝒦(Sk); two-copy skeleton = coker(A+I) of the interlace matrix | 7/7 quick |
| 4 | I | Bio 4 (XVII) | [`Ch04_Bio_04_Multicopy_Repeats`](papers/Ch04_Bio_04_Multicopy_Repeats) | three-copy repeats have no pairwise presentation (ℤ/3 vs ℤ/4) | 4/4 quick |
| 5 | II | Bio 6 (XIX) | [`Ch05_Bio_06_RC_Double_Cover`](papers/Ch05_Bio_06_RC_Double_Cover) | reverse-complement double cover *D_k*: balanced, connected iff an inverted repeat ≥ *k* | 6/6 quick |
| 6 | II | Bio 7 (XX) | [`Ch06_Bio_07_Signed_Quotient`](papers/Ch06_Bio_07_Signed_Quotient) | *D_k*/ρ is a signed graph; ρ is an anti-automorphism, giving a linking form | 10/10 full |
| 7 | II | Bio 8 (XXI) | [`Ch07_Bio_08_DS_Lattice_Sum`](papers/Ch07_Bio_08_DS_Lattice_Sum) | #DS as a lattice sum over Λ⁻; φX174: #DS = 10 (*k*=12), 864 (*k*=11) | 9/9 + 4/4 quick |
| 8 | II | Bio 12 (XXV) | [`Ch08_Bio_12_Frontier_Elimination`](papers/Ch08_Bio_12_Frontier_Elimination) | frontier elimination: 2 481 687 900 box points at *k*=10, width 26, 50 758 states | 8/8 quick |
| 9 | II | Bio 13 (XXVI) | [`Ch09_Bio_13_Fermionic_Partition`](papers/Ch09_Bio_13_Fermionic_Partition) | Berezin-integral form; **#DS(φX174, 10) = 31 925 753 246 212**, with a proved bound that makes the modular count exact | 8/8 + 4/4 quick |
| 10 | II | Bio 19 (XXXII) | [`Ch10_Bio_19_SharpP_Hardness`](papers/Ch10_Bio_19_SharpP_Hardness) | #DS = 2ε(G) for palindromic genomes ⇒ #P-hard | 5/5 quick |
| 11 | III | Bio 17 (XXX) | [`Ch11_Bio_17_Inversions_Fibre`](papers/Ch11_Bio_17_Inversions_Fibre) | flips + transpositions + rc generate DS(S,k) (conjecture; proved on Bio 19's class); Tate dichotomy | 6/6 quick |
| 12 | III | Chen & Chen | [`Ch12_Spectral_Fibres`](papers/Ch12_Spectral_Fibres) | local encoders are constant on fibres; median κ = 5 over the human proteome; PseAAC and CNN collisions | 6/6 full |
| 13 | III | Bio 9 (XXII) | [`Ch13_Bio_09_Polyploid_Phasing`](papers/Ch13_Bio_09_Polyploid_Phasing) | polyploid phasing as a *p*-fold decomposition of a balanced flow | 6/6 quick |
| 14 | III | Bio 10 (XXIII) | [`Ch14_Bio_10_Pangenome_Sheaf`](papers/Ch14_Bio_10_Pangenome_Sheaf) | the pan-genome sheaf is a direct sum; information in Rec = Z₁(G)/ΣZ₁(Gᵢ) | 5/5 quick + 3/3 full |
| 15 | IV | Bio 5 (XVIII) | [`Ch15_Bio_05_Ecoli_Decomposition`](papers/Ch15_Bio_05_Ecoli_Decomposition) | *E. coli* K-12 at *k*=150: 23 933 branch vertices → 115-vertex skeleton in seconds; 10^20735 Eulerian circuits, 10^38.9 sequences | 6/6 quick |
| 16 | IV | Bio 14 (XXVII) | [`Ch16_Bio_14_Snarl_Schur`](papers/Ch16_Bio_14_Snarl_Schur) | snarl elimination = Schur complement; linear per prime, quadratic for the integer; front 8 | 7/7 quick |
| 17 | IV | Bio 11 (XXIV) | [`Ch17_Bio_11_Isoform_Polytope`](papers/Ch17_Bio_11_Isoform_Polytope) | isoform decomposition polytope, dim Θ = #paths − (\|E\|−\|V\|+2); product formula for its integer points | 7/7 quick |

Bio 15, 16 and 18 were specified and dropped (see `monograph/AG_contents.pdf`, “Dropped”). The
Spectral Fibres paper is joint work with Zhengyi Chen (Guilin Medical University).

<details>
<summary><b>Key takeaways</b></summary>

1. **Ambiguity is a group, up to labels.** The number of Eulerian circuits is not fixed by branch
   statistics; its global part is the order of the sandpile group, which splits along the repeats.
   The number of sequences is the number of circuits divided by the multiplicities of the repeated
   words, and the length-driven part of the group cancels exactly (Bio 1–4).
2. **Chips are moves.** One chip of the sandpile group is an explicit rearrangement between two
   candidate genomes (Bio 2).
3. **Two strands need a lattice sum.** The reverse-complement involution is an anti-automorphism, so
   there is no quotient sandpile group; #DS is a sum of determinants over lattice points (Bio 6–8).
4. **Exact at scale, hard in general.** Frontier elimination and fermionic evaluation give
   #DS(φX174, 10) exactly (Bio 12–13), but #DS is #P-hard for even *k* (Bio 19).
5. **Fibres are blind spots.** Any encoder local of order *k* cannot separate a protein from its
   fibre-mates (Chen & Chen).
6. **Tractability has named reasons.** Bounded frontier, bounded elimination width and repeat-only
   compaction make the computations feasible on real genomes (Bio 5, 11, 14).
</details>

---

## Quickstart

```bash
git clone https://github.com/Ruqing1963/algebraic-genomics.git
cd algebraic-genomics
pip install -r requirements.txt          # numpy, sympy, numba, matplotlib, networkx; pdflatex for the papers

python build_all.py --quick              # compile all papers, run the fast checks and the figures (~30-40 min)
python build_all.py --full               # every computation, e.g. the k=10 connected count (~4 h)
python build_all.py --only Bio_13,Bio_19 # selected chapters
python code/generate_figures.py          # the five overview figures only
```

`build_all.py` compiles each paper twice with `pdflatex`, runs its scripts, and compares the pass
line with the saved reference transcript. Reference transcripts are never modified: they are
snapshotted before a run and restored afterwards. Results go to `build_report.txt` and `_build/logs/`.

## Repository layout

```
├── README.md  LICENSE (MIT)  LICENSE-CC-BY-4.0.md  CITATION.cff  requirements.txt
├── build_all.py  Makefile       one-click build and verification (--quick / --full)
├── CHANGELOG.md                 what changed between releases
├── monograph/                   AG_monograph.tex/.pdf (the bound volume) and chapters/, AG_contents.tex/.pdf
├── papers/<chapter>/            paper .tex/.pdf, verification script(s), reference transcript(s), input data
├── lib/pgl3_building.py         shared support module (from Paper 10 of the series)
├── code/generate_figures.py     the five overview figures
├── data/                        phiX174.fasta, tables/key_results.csv (index of the large data files)
└── figures/                     fig1–fig5 as PDF (vector) and PNG (300 dpi)
```

The bound volume is `monograph/AG_monograph.pdf`. Its chapters, `monograph/chapters/chNN.tex`, were
converted from the papers and then corrected, some of them substantially. Where a chapter and its
paper differ, the chapter is the current text; the papers in `papers/` are the texts of version 1.0.0
(see [`CHANGELOG.md`](CHANGELOG.md)).

## Citation

```bibtex
@book{Chen2026AlgebraicGenomics,
  author    = {Chen, Ruqing},
  title     = {Algebraic Genomics: The Combinatorics of Sequence Reconstruction and Representation},
  publisher = {Zenodo},
  year      = {2026},
  doi       = {10.5281/zenodo.25676722},
  url       = {https://doi.org/10.5281/zenodo.25676722}
}
```

GitHub's “Cite this repository” button reads [`CITATION.cff`](CITATION.cff).

## License

Code: [MIT](LICENSE). Papers, figures and derived data: [CC BY 4.0](LICENSE-CC-BY-4.0.md).
Third-party genome and proteome data keep their original terms (NCBI, UniProt); see
[`LICENSE-CC-BY-4.0.md`](LICENSE-CC-BY-4.0.md).
