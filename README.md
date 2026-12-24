# Quantum Laurent positivity for prime-power symmetrizers and partial results in the general case

**Fırat Mıhcı**, Mihci AI Studios LLC. 25 December 2026.

[Read the paper (PDF)](Mihci-Quantum-Positivity.pdf) · [LaTeX source](main.tex) · [Programs](code/) · [Logs](code/logs/) · [Folding note](notes/folding.md)

**Status.** This is a preprint. It has not been refereed. It has been checked only by AI systems; no human expert has checked it. No claim of priority is made. **The general problem remains open.**

**AI disclosure.** Fırat Mıhcı selected the problem, set the direction of the work and its mathematical architecture, and directed the verification, which was carried out by AI audits and exact computations. OpenAI Codex and GPT-6.3 Astra obtained the results of Sections 3 to 7 of the paper; OpenAI Codex wrote the folding note. Anthropic Claude audited and re-derived the arguments of Sections 3 to 7 (the folding argument was not re-verified for this paper), developed the arguments of Sections 8 to 16, ran the computations and wrote the manuscript.

The paper is compiled with `tectonic main.tex`. It uses only standard LaTeX packages.

## The question

A quantum cluster algebra in the sense of Berenstein and Zelevinsky starts from an exchange matrix and a compatible skew-symmetric form. Mutation produces seeds, each with its own quantum torus, and every cluster variable is a Laurent polynomial in every seed, with coefficients in Z[q^(±1/2)]. The question, listed as [ProofAtlas 459](https://www.proofatlas.ai/open-problems/), is whether these coefficients are always nonnegative, for every cluster monomial and every seed. For skew-symmetric exchange matrices this is Davison's theorem. For skew-symmetrizable matrices it is open. Quantum theta functions of skew-symmetrizable seeds can have negative coefficients, so a proof for all matrices has to use something special about cluster monomials.

## Main results in plain words

* **One prime (Theorem 1.1).** If all entries of the symmetrizer are d_i = c·p^(s_i) for one prime p, then all quantum theta series and all quantum cluster monomials have nonnegative coefficients in every seed. Any rank, any compatible frozen part, no acyclicity assumption.
* **Some cases with two primes (Theorem 1.2, Corollary 7.3).** If d_j divides every entry of DB and the numbers lcm(d_i, d_j) are powers of one prime up to a common factor, then all cluster variables in direction j are positive in every seed. Example: D = (2,2,3,3) with b_34 even, for the variables of width 2.
* **General symmetrizers, partial results.** Positivity in rank two with arbitrary compatible frozen rows (Corollary 8.2), in any rank at tree distance at most 4 from a seed containing the variable (Corollary 10.4), and in rank three for mutation-cyclic matrices (Theorem 10.7).
* **A natural strategy fails.** The geodesic version of Tang's induction cannot be used in general: eight explicit counterexamples in ranks four and five (Theorem 12.3).
* **Where it stops.** Proposition 13.1 gives the exact sign rule for the first scattering correction between walls of incomparable widths, and Section 16 describes the remaining obstruction.

## Overlap with other work

Several recent unrefereed preprints by Q. Tang are close to this paper; Section 1.2 of the paper lists them in detail.

* The two-alphabet Schur positivity (Theorem 5.1) is in Hexagon [2610.00587](https://hexagonmath.org/pdf/2610.00587v1), Theorem 2.1, and [2611.00279](https://hexagonmath.org/pdf/2611.00279v3), Theorem 6.5.
* Mutation invariance and "cluster monomials are theta functions" (Section 4) are in Hexagon [2610.00201](https://hexagonmath.org/pdf/2610.00201v4).
* The string lemma (Lemma 6.1) and the rank-two case overlap with [arXiv:2609.37452](https://arxiv.org/abs/2609.37452).
* Tang claims positivity for all mutation-acyclic patterns ([Zenodo 22999702](https://zenodo.org/records/22999702)) and in rank three ([arXiv:2609.30387](https://arxiv.org/abs/2609.30387)). The argument for Theorem 10.7 is Tang's; only the removal of the unrefereed input is new.

For p = 2 there is also overlap with M. Huang's theorems for quantum cluster algebras from orbifolds ([arXiv:1810.04359](https://arxiv.org/abs/1810.04359), [arXiv:2406.03362](https://arxiv.org/abs/2406.03362)). If all d_i are equal, Theorem 1.1 is a theorem of Davison and Mandel. None of the unrefereed preprints is used as an input. In searches of arXiv, Hexagon and Zenodo on 13 and 25 December 2026 we did not find the one-prime statement in arbitrary rank including mutation-cyclic classes, nor a claim of the full skew-symmetrizable statement. Such searches can miss recent or unindexed work.

## Dependencies

| Result | External inputs (all refereed) |
| --- | --- |
| Theorem 4.4 (cluster monomials are theta functions) | Berenstein and Zelevinsky; Mandel, J. London Math. Soc. 2021 |
| Theorem 5.1 (two alphabets) | Davison and Meinhardt, Invent. Math. 2020; Meinhardt and Reineke, J. reine angew. Math. 2019 |
| Theorems 1.1, 1.2, 7.1, Corollaries 7.3, 7.4 | the above |
| Lemma 8.1, Lemmas 9.1 to 9.3, 11.2, 14.1, Proposition 13.1 | Berenstein and Zelevinsky only, or nothing |
| Corollary 8.2, Lemma 9.4, Theorem 10.2, Corollaries 10.4 and 10.8, Theorem 10.7 | Rupel 2019; finite exact computation |
| Lemma 11.1, Theorem 11.4 | as above, and Cao and Li 2020 |
| Theorem 12.3, certified pairs, Proposition 16.1 | exact computation |
| Folding ([notes/folding.md](notes/folding.md)) | Davison 2018; the argument was not re-verified for the paper and is not used in it |

Table 2 of the paper says which inputs were read, and in what form.

## Reproducing the computations

All programs are plain Python 3 with exact integer or rational arithmetic and no third-party packages. Run them from the `code/` folder; each writes to standard output. The recorded logs are in `code/logs/`. Runtimes are those of the original runs on a shared machine. The checks of the main theorems are not used in any proof.

```sh
cd code
# Main theorems: checks of Theorem 5.1, Lemma 6.1, Proposition 6.2, Theorems 1.1, 1.2 and 4.4 (under one minute in total)
for k in 1 2 3; do python3 pp_schur.py $k 5; done > logs/pp_schur.log
python3 pp_local.py > logs/pp_local.log
python3 pp_cluster.py > logs/pp_cluster.log
python3 pp_theta.py > logs/pp_theta.log
# Theorem 12.3: the eight (SC*) counterexamples, exact (about 1 second)
python3 sc15.py > logs/sc15.log
# Corollary 8.2 finite types (first five lines) and a random check of Lemma 8.1 (several minutes)
python3 qr2.py 80 5 > logs/qr2.log
# Proposition 13.1 checks (Parts 1, 1b); the other parts of this program are not used in the paper (about 7 minutes)
python3 general.py 5 > logs/general.log
# Derivation calculus (Section 15 (d))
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
# Span-vertex calculus (Section 15 (e)); the first two take several minutes in total
python3 r3closure.py 5 6 "" > logs/r3closure_all_R5v.log
python3 r3extra.py 5 > logs/r3extra_R5.log
python3 r3qcert.py K4 5 0 "(0,3,1,0,3)" > logs/r3qcert_K4_03103.log
python3 r3qcert.py "Markov D=2 + vertex D=3, 0->3->1" 5 0 "(0,3,1,0,3)" > logs/r3qcert_M23_03103.log
python3 r3qcert.py "acyclic linear" 5 2 "(2,1,0,1,2)" > logs/r3qcert_acyc231.log
python3 r3qcertall.py 5 "acyclic linear" > logs/r3qcertall_acyclin_R5.log          # about 30 minutes
python3 r3spanstat.py 4 "Markov D=2 + vertex D=3" "cyclic D=(2,3,6) +" "rank 5: Markov D=2" "D=(2,3,5,1)" "cycle D=(2,3,1) +" "triple 3-cycle" "wild (2,3)" "acyclic" "K4" "valued 3-cycle" > logs/r3spanstat_R4.log
python3 r3recheck.py logs/r3spanstat_R4.log 4 > logs/r3recheck_R4.log
python3 r3direct.py > logs/r3direct.log                                            # stopped by hand at the third case
# The obstruction (Section 16)
python3 r3rank3imag.py 4 > logs/r3rank3imag.log
python3 r3rank5.py > logs/r3rank5.log
python3 r3rank5pos.py 4 > logs/r3rank5pos.log
python3 r3imag.py 5 > logs/r3imag.log
python3 r3imag2.py 5 > logs/r3imag2.log
```

| Log | Supports |
| --- | --- |
| `pp_schur.log`, `pp_local.log`, `pp_cluster.log`, `pp_theta.log` | Section 15 (a'), checks of the main theorems |
| `sc15.log` | Theorem 12.3 and Table 1 |
| `qr2.log` | finite-type input of Corollary 8.2; numerical check of Lemma 8.1 |
| `general.log` | Section 15 (a) for Proposition 13.1 |
| `sc17_K4_R6.log`, `sc16_opt_R8.log`, `sc16_opt_rank3_R8.log`, `sc18.log`, `sc18_R7.log` | Section 15 (d) (i) to (iii) |
| `sc19.log`, `sc19_rank5.log` | Section 15 (d) (iv): certified derivations for lines 1, 6, 8 of Table 1 |
| `r3closure_all_R5v.log`, `r3extra_R5.log`, `r3spanstat_R4.log`, `r3recheck_R4.log` | Section 15 (e), classical screen |
| `r3qcert_*.log`, `r3qcertall_acyclin_R5.log`, `r3direct.log` | Section 15 (e), exact quantum certificates and direct checks |
| `r3rank3imag.log`, `r3rank5.log`, `r3rank5pos.log`, `r3imag.log`, `r3imag2.log` | Section 16 |

Notes on the recorded logs:

* The commands were reconstructed from the scripts' usage lines and the log headers. On 13 December 2026, and in part again on 25 December 2026, the outputs of `sc15.py`, `r3rank5.py`, `r3rank3imag.py 4`, `sc19.py` (first case and the rank-five case) and the finite-type part of `qr2.py` were regenerated from this folder and agree with the logs. The regenerated `r3qcert.py` output for the acyclic class has one additional summary line ("by distance from S0"), printed by a later version of `r3closure2.py`.
* Some logs carry a line added by hand or by the shell: `r3rank3imag.log`, `r3rank5pos.log` and `r3direct.log` note runs stopped for time, and `r3imag.log` ends with the shell's exit-code line (the run was started with the default bound 6 and stopped after the seeds at distance 5).
* `sc16_opt_R8.log` stops during the last class (only `x_0` and `x_1` of the (2,3,6) class are complete). `sc18_R7.log` covers the first three classes only.
* In the original `sc19.log`, the last entry used the wrong class because the prefix "rank 5" matched the first rank-five class; `sc19_rank5.log` supersedes it.
* The span–vertex closure (`r3closure.py`, `r3closure2.py`) screens residuals modulo the prime 2^61 − 1 at random points; it is not a proof. The certificates (`r3qcert.py`, `r3qcertall.py`) and `sc15.py`, `sc19.py` are exact.

## Files

* `main.tex`, `Mihci-Quantum-Positivity.pdf`: the preprint.
* `notes/folding.md`: the folding note quoted in Section 17.
* The other files in `notes/` are earlier research notes from 13 December 2026. The paper supersedes them, and nothing in it depends on them.
* `code/`: the programs that produce the cited logs and the modules they import. `pp_schur.py`, `pp_local.py`, `pp_cluster.py`, `pp_theta.py` belong to Sections 3 to 7; the others to Sections 8 to 16.
* `code/logs/`: the recorded logs.
