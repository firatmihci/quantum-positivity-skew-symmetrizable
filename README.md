# Partial results on positivity of quantum cluster monomials for skew-symmetrizable exchange matrices

**Fırat Mıhcı** · Independent Researcher  
**AI contributions** · OpenAI Codex (folding and prime-power notes) · Anthropic Claude (remaining arguments, computations, manuscript)

[Read the paper (PDF)](Mihci-Quantum-Positivity.pdf) · [LaTeX source](main.tex) · [Programs](code/) · [Logs](code/logs/) · [Research notes](notes/)

This repository contains partial results on [ProofAtlas 459](https://www.proofatlas.ai/open-problems/): positivity of quantum cluster monomials for skew-symmetrizable quantum cluster algebras. **The problem remains open.** Nothing here proves the full statement. This is a research preprint for review. No claim of priority or peer acceptance is made.

The paper is compiled with `tectonic main.tex`. It uses only standard LaTeX packages.

## What the question asks

A quantum cluster algebra in the sense of Berenstein and Zelevinsky starts from an exchange matrix and a compatible skew-symmetric form. Mutation produces infinitely many seeds, each with its own quantum torus. Every cluster variable is a Laurent polynomial in every seed, with coefficients in Z[q^(±1/2)]. The question asks whether these coefficients are always nonnegative, for every cluster monomial and every seed, when the exchange matrix is only skew-symmetrizable. For skew-symmetric exchange matrices this is Davison's theorem (Annals of Mathematics, 2018). For skew-symmetrizable matrices it is open. A known difficulty is that quantum scattering diagrams and quantum theta functions of skew-symmetrizable seeds can have negative coefficients, so any proof has to use something special about cluster monomials.

## Main results in plain words

* **Rank two with frozen variables.** When the principal part of the exchange matrix is invertible, frozen rows can be removed without changing positivity (Lemma 3.1). Combined with Rupel's refereed rank-two theorem, every rank-two quantum cluster pattern with any compatible frozen rows is positive (Corollary 3.2).
* **A derivation calculus.** Along a rank-two chain of seeds, three consecutive positive seeds plus a simple sign condition give positivity on the whole chain (Theorem 5.2; the lemmas come from Tang's rank-three preprint and are re-proved here). Consequences, using refereed inputs only:
  * every quantum cluster variable is positive in every seed at tree distance at most 4 from a seed containing it, in any rank (Corollary 5.4);
  * in rank three, for mutation-cyclic exchange matrices, every quantum cluster monomial is positive in every seed, with any compatible frozen part (Theorem 5.7). The argument is Tang's together with Rupel's; the new step is that Tang's unrefereed input is replaced by Lemma 3.1.
* **Span and vertex lemmas.** If a cluster variable is a combination of cluster monomials of a rank-two chain, its coefficients can be read in individual seeds (Lemma 6.1). Vertices of Newton polytopes of quantum cluster variables always have coefficient 1 (Lemma 6.2). Together they give a stronger calculus (Theorem 6.4).
* **A natural strategy fails.** The geodesic version of Tang's induction cannot be used in general: eight explicit counterexamples in ranks four and five, three of them skew-symmetric (Theorem 7.3).
* **Scattering.** The first quantum scattering correction between two walls of incomparable widths acts positively exactly on the exponents in a numerical semigroup (Proposition 8.2).
* **Folding.** Row gcds of an exchange matrix do not change under mutation, so the divisibility hypothesis of the folding argument in the notes is a property of the whole mutation class (Lemma 9.1).
* **Where it stops.** Exact computations show cluster variables with "imaginary components" along wild rank-two chains with incomparable widths 2 and 3 (Proposition 11.1). There the method does not apply, and we do not know how to handle them.

## Dependencies

| Result (paper numbering; label in the notes) | Unconditional | Refereed inputs | Unrefereed inputs |
| --- | --- | --- | --- |
| Lemmas 2.1, 2.2, 4.1 to 4.3 (C, A), 6.2 (V), 9.1 (G); Proposition 8.2 (Prop. 1) | yes (Berenstein–Zelevinsky only, or nothing) | | none |
| Lemma 3.1 (B) | yes (Berenstein–Zelevinsky) | | none |
| Corollary 3.2 (B), Lemma 4.4 (D), Theorem 5.2 (4′) | | Rupel 2019; finite exact computation | none |
| Corollary 5.4 (4′.1), Proposition 5.6 (E), Theorem 5.7 (R3), Corollary 5.8 | | as above | none (Tang's Prop. 4.1 is re-proved) |
| Lemma 6.1 (F), Theorem 6.4 (F′) | | as above, plus Cao–Li 2020 | none |
| Theorem 7.3 ((SC*) is false) | exact computation | | none |
| Certified pairs, Proposition 11.1 | exact computation | | none |
| Folding corollary (notes/folding.md) | | Davison 2018 | none, but the projection argument was not re-verified for the paper |
| Prime-power theorem (notes/prime.md), double-string packets (notes/general.md, Theorem 2) | | | Tang, hexagon 2611.00279v3 and 2610.00201v4 |
| Mutation-acyclic case, rank-three acyclic case | | | Tang, hexagon 2609.00124v4, arXiv:2609.30387v1 |
| Proposition F2 of notes/general3.md | omitted: one step of its proof is only sketched | | |
| The full question | **open** | | |

## Status and priority

As of 13 December 2026, nobody claims the full skew-symmetrizable statement. Searches of arXiv, Hexagon, Zenodo, GitHub and the ProofAtlas record were made three times that day and are recorded in [notes/general.md](notes/general.md) §0, [notes/general2.md](notes/general2.md) §1 and [notes/general3.md](notes/general3.md) §4, with their limits (for example, arXiv submissions not yet announced are invisible). The ProofAtlas record lists the problem as open.

Partial claims by others: Tang claims positivity for mutation-acyclic patterns and in rank three, in preprints that are not refereed. Tang's preprint on finite quantum theta functions proves positivity of highest coefficients only. Theorem 5.7 overlaps with Tang's rank-three claim; its mathematics is Tang's and Rupel's, and only the removal of the unrefereed input is new. Lemma 3.1 and Lemma 6.2 are short and may be known; we did not find them in the sources we checked.

## Reproducing the computations

All programs are plain Python 3 with exact integer or rational arithmetic and no third-party packages. Run them from the `code/` folder; each writes to standard output. The recorded logs are in `code/logs/`. Runtimes are those of the original runs on a shared machine.

```sh
cd code
# Theorem 7.3: the eight (SC*) counterexamples, exact (about 1 second)
python3 sc15.py > logs/sc15.log
# Corollary 3.2 finite types (first five lines) and a random check of Lemma 3.1 (several minutes)
python3 qr2.py 80 5 > logs/qr2.log
# Proposition 8.2 checks (Parts 1, 1b) and the double-string checks of Section 12 (about 7 minutes)
python3 general.py 5 > logs/general.log
# Derivation calculus (Section 10 (d))
python3 sc17.py 6 K4 > logs/sc17_K4_R6.log
python3 sc16run.py 8 2e6 --optimistic K4 "Markov + 0->3, 1" "oriented 4-cycle with all" "Markov D=2 + vertex D=3, 0->3->1" "cyclic D=(2,3,6) + 3 (D_3=1)" > logs/sc16_opt_R8.log
python3 sc16run.py 8 2e6 --optimistic --rank3 K4 "Markov D=2 + vertex D=3, 0->3->1" > logs/sc16_opt_rank3_R8.log
python3 sc18.py 6 > logs/sc18.log
python3 sc18.py 7 > logs/sc18_R7.log
python3 sc19.py 6 "rank 5: Markov D=2" 0 03430 --from-T > logs/sc19_rank5.log
# sc19.log is the concatenation of the following runs (line 1 to line 7 of Table 1, in log order):
python3 sc19.py 6 "Markov + 0->3, 1" 0 10310 --from-T
python3 sc19.py 6 "K4" 0 30130 --from-T
python3 sc19.py 6 "Markov D=2 + vertex D=3, 0->3" 0 20302 --from-T
python3 sc19.py 6 "Markov D=2 + vertex D=3, 0->3->1" 0 30130 --from-T
python3 sc19.py 6 "cyclic D=(2,3,6) + 3 (D_3=1)" 0 30103 --from-T
python3 sc19.py 6 "cycle D=(2,3,1) + 3, D=(2,3,1,1)" 0 02120 --from-T
python3 sc19.py 6 "oriented 4-cycle with all" 0 01210 --from-T
# Span-vertex calculus (Section 10 (e)); the first two take several minutes in total
python3 r3closure.py 5 6 "" > logs/r3closure_all_R5v.log
python3 r3extra.py 5 > logs/r3extra_R5.log
python3 r3qcert.py K4 5 0 "(0,3,1,0,3)" > logs/r3qcert_K4_03103.log
python3 r3qcert.py "Markov D=2 + vertex D=3, 0->3->1" 5 0 "(0,3,1,0,3)" > logs/r3qcert_M23_03103.log
python3 r3qcert.py "acyclic linear" 5 2 "(2,1,0,1,2)" > logs/r3qcert_acyc231.log
python3 r3qcertall.py 5 "acyclic linear" > logs/r3qcertall_acyclin_R5.log          # about 30 minutes
python3 r3spanstat.py 4 "Markov D=2 + vertex D=3" "cyclic D=(2,3,6) +" "rank 5: Markov D=2" "D=(2,3,5,1)" "cycle D=(2,3,1) +" "triple 3-cycle" "wild (2,3)" "acyclic" "K4" "valued 3-cycle" > logs/r3spanstat_R4.log
python3 r3recheck.py logs/r3spanstat_R4.log 4 > logs/r3recheck_R4.log
python3 r3direct.py > logs/r3direct.log                                            # stopped by hand at the third case
# The obstruction (Section 11)
python3 r3rank3imag.py 4 > logs/r3rank3imag.log
python3 r3rank5.py > logs/r3rank5.log
python3 r3rank5pos.py 4 > logs/r3rank5pos.log
python3 r3imag.py 5 > logs/r3imag.log
python3 r3imag2.py 5 > logs/r3imag2.log
```

| Log | Supports |
| --- | --- |
| `sc15.log` | Theorem 7.3 and Table 1 |
| `qr2.log` | finite-type input of Corollary 3.2; numerical check of Lemma 3.1 |
| `general.log` | Section 10 (a) for Proposition 8.2; Section 12 item 3 |
| `sc17_K4_R6.log`, `sc16_opt_R8.log`, `sc16_opt_rank3_R8.log`, `sc18.log`, `sc18_R7.log` | Section 10 (d) (i) to (iii) |
| `sc19.log`, `sc19_rank5.log` | Section 10 (d) (iv): certified derivations for lines 1, 6, 8 of Table 1 |
| `r3closure_all_R5v.log`, `r3extra_R5.log`, `r3spanstat_R4.log`, `r3recheck_R4.log` | Section 10 (e), classical screen |
| `r3qcert_*.log`, `r3qcertall_acyclin_R5.log`, `r3direct.log` | Section 10 (e), exact quantum certificates and direct checks |
| `r3rank3imag.log`, `r3rank5.log`, `r3rank5pos.log`, `r3imag.log`, `r3imag2.log` | Section 11 |

Notes on the recorded logs:

* The commands were reconstructed from the scripts' usage lines and the log headers. On 13 December 2026 the outputs of `sc15.py`, `r3rank5.py`, `r3rank3imag.py 4`, `sc19.py` (first case and the rank-five case) and the finite-type part of `qr2.py` were regenerated from this folder and agree with the logs. The regenerated `r3qcert.py` output for the acyclic class has one additional summary line ("by distance from S0"), printed by a later version of `r3closure2.py`.
* Some logs carry a line added by hand or by the shell: `r3rank3imag.log`, `r3rank5pos.log` and `r3direct.log` note runs stopped for time, and `r3imag.log` ends with the shell's exit-code line (the run was started with the default bound 6 and stopped after the seeds at distance 5).
* `sc16_opt_R8.log` stops during the last class (only `x_0` and `x_1` of the (2,3,6) class are complete). `sc18_R7.log` covers the first three classes only.
* In the original `sc19.log`, the last entry used the wrong class because the prefix "rank 5" matched the first rank-five class; `sc19_rank5.log` supersedes it.
* The span–vertex closure (`r3closure.py`, `r3closure2.py`) screens residuals modulo the prime 2^61 − 1 at random points; it is not a proof. The certificates (`r3qcert.py`, `r3qcertall.py`) and `sc15.py`, `sc19.py` are exact.

## Contributions

Fırat Mıhcı directed the project and requested the checks and priority searches. OpenAI Codex obtained the folding and prime-power results ([notes/folding.md](notes/folding.md), [notes/prime.md](notes/prime.md)). Anthropic Claude developed the remaining arguments and computations ([notes/general.md](notes/general.md), [notes/general2.md](notes/general2.md), [notes/general3.md](notes/general3.md) and the programs in `code/`), checked the cited sources and drafted the manuscript. The AI credit here records the development process. The manuscript credits the tools in a disclosure and identifies the human author separately.

## Files

* `main.tex`: the preprint.
* `README.md`: this file.
* `notes/`: the research notes of the project, unchanged copies: `folding.md`, `prime.md` (OpenAI Codex), `general.md`, `general2.md`, `general3.md` (rounds one to three). Their relative links point to files of the original working folder, some of which are not included here.
* `code/`: the programs that produce the cited logs and the modules they import: `atoms.py`, `qfrac.py`, `general.py`; `qr2.py`; `sc12.py` (test classes and tropical certificates), `sc15.py`, `sc16.py`, `sc16run.py`, `sc17.py`, `sc18.py`, `sc19.py`; `r3span.py`, `r3span2.py`, `r3closure.py`, `r3closure2.py`, `r3extra.py`, `r3q.py`, `r3qspan.py`, `r3qcert.py`, `r3qcertall.py`, `r3spanstat.py`, `r3recheck.py`, `r3direct.py`, `r3rank3imag.py`, `r3rank5.py`, `r3rank5pos.py`, `r3imag.py`, `r3imag2.py`.
* `code/logs/`: the 24 recorded logs listed above.

Earlier exploratory scripts of the project (for example `sc.py` to `sc14.py`, `r3star.py`, `r3target.py`, the unfinished `r3rank5q.py`), their logs and backups are not included, because the paper does not use them.
