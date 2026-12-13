# #459, the general skew-symmetrizable case: priority search and partial results

Private research draft, 13 December 2026. Continues [folding.md](folding.md) and [prime.md](prime.md).

## 0. Priority search (done first, 13 December 2026)

Target: every cluster monomial of a quantum cluster algebra (Berenstein–Zelevinsky, skew-symmetrizable, any rank) has Laurent coefficients in $\mathbb N[q^{\pm1/2}]$ in every seed.

**Result: no one claims the full skew-symmetrizable target.** Nothing found in papers, arXiv, Hexagon, Zenodo or GitHub as of 13 December 2026. The work below may therefore continue under the owner rule.

What was searched:

* **Hexagon (hexagonmath.org).** Every monthly listing 2609 to 2612 was read page by page: 3,593 distinct works. Every title with cluster, scattering, theta or Laurent was opened: about fifty. Site searches were also run for "quantum cluster", "Laurent positivity", "skew-symmetrizable", "cluster monomial" and "Qiyue Tang" (50 works). The relevant entries:
  * hexagon:2609.00124v4 (Tang, 29 Sep 2026), *Quantum Laurent Positivity for Mutation-Acyclic Cluster Algebras*. It claims cluster-variable positivity only for **mutation-acyclic** skew-symmetrizable seeds. The local copy is [sources/tang.txt](../sources/tang.txt), and Zenodo 22999702 has the same record.
  * arXiv:2609.30387v1 (Tang), *Quantum Laurent positivity in rank three*. It covers **rank three only** and uses the mutation-acyclic preprint.
  * hexagon:2611.00239v3 and hexagon:2611.00279v3 (Tang). Both abstracts say **skew-symmetric only**.
  * hexagon:2611.00238v3 (Tang). It covers **classical** generalized cluster algebras, not quantum ones.
  * hexagon:2610.00201v4 (Tang, 2 Dec 2026), *Finite quantum theta functions for skew-symmetrizable seeds*. It claims bar invariance, Laurent finiteness, **positivity of highest coefficients only**, and support results. Its introduction says outright that individual quantum Laurent coefficients may have mixed signs, and it cites Nakanishi's nonpositive skew-symmetrizable quantum scattering coefficients. So it makes no full positivity claim.
  * hexagon:2610.00587v1, *Lefschetz coefficients of quantum theta functions*: skew-symmetric only. hexagon:2609.00143v3, 2610.00029v3 and 2610.00083v2: rank two. hexagon:2610.00668v1 and 2610.00670v1: log-concavity counterexamples, not positivity. hexagon:2612.00632v2, 2612.00818v1 and 2612.00936v1 (Tang's "New Cluster Phenomena" series): none of their abstracts claims quantum positivity.
* **arXiv API.** Queries were sorted by date through 10 Dec 2026: abstracts with "quantum cluster" and positivity; skew-symmetrizable, quantum and positivity; "quantum Laurent positivity". The relevant 2026 hits are 2609.30387 (rank three), 2611.00991 (Yang–Ye, generalized seeds with $\widetilde B^T\Lambda=[I\mid0]$, positivity in root variables), 2611.38705 (Fei–Liu, common triangular bases under a reddening hypothesis, no positivity claim) and 2606.05184/2609.02962 (categorification in Lie-theoretic settings). None claims the general target.
* **Zenodo API.** Titles with quantum, cluster and positivity; titles with quantum and Laurent; and descriptions. The only hit is Tang's mutation-acyclic record 22999702.
* **GitHub** repository and readme search, including Li's two ProofAtlas indexes and the AI-results catalogue icyklop/ai-math-catalogue, which lists Hexagon claims through 11 Dec 2026. None of them has an entry for #459 or for skew-symmetrizable quantum positivity.
* **ProofAtlas record** (snapshot v36, status 4): status "open", qualification "The exact question remains open."

What is settled, as background:

* **Skew-symmetric case, fully settled in refereed work.** Davison, *Positivity for quantum cluster algebras*, Ann. of Math. 187 (2018), Theorem A, for cluster monomials. Davison–Mandel, Invent. Math. 226 (2021), extends this to the theta basis. If "quantum cluster algebra" in the ProofAtlas statement means skew-symmetric, the target was already solved in 2018. ProofAtlas lists it as open, so we read the target as the skew-symmetrizable statement in the Berenstein–Zelevinsky setting. That statement is open.
* **Skew-symmetrizable, known cases.** Rank two (acyclic). Surface and orbifold types (Huang 2018; Bai–Chen–Ding–Xu, arXiv:2406.03362). The cases in [folding.md](folding.md) and [prime.md](prime.md). Unrefereed AI-assisted preprints: mutation-acyclic (Tang, hexagon:2609.00124v4) and rank three (Tang, arXiv:2609.30387).
* **Known obstruction.** Quantum scattering diagrams of skew-symmetrizable seeds can have nonpositive coefficients (Nakanishi, arXiv:2202.01588, Theorem 5.10 and Corollary 5.12, as cited in Tang hexagon:2610.00201v4, §1). So positivity of all quantum theta functions fails in general. Any proof for cluster monomials must use something about cluster monomials beyond positivity of the diagram.

## 1. Status in one paragraph

The general case does **not** close here. New in this note: (a) an elementary, fully proved formula with an exact criterion for when the first scattering correction between two walls of incomparable widths acts positively. The answer is membership in a numerical semigroup (Proposition 1). (b) A conditional extension of the two-width lemma of [prime.md](prime.md) to **arbitrary** widths, using "double-string" packets whose action is positive on a semigroup of exponents (Theorem 2). This describes the whole rank-two quantum cluster scattering diagram for every $(b,c)$. (c) The precise point where propagation to rank three or more breaks. (d) A freezing corollary that extends every known positive case from seeds to mutation paths (Corollary 3). (e) Tang's rank-three induction runs in any rank except for one classical support condition (Theorem 4, a conditional reduction of #459). That condition fails along some words, even minimal ones, already for skew-symmetric rank-four quivers. In the weaker form "some minimal word works" it held in every case tested, which gives Conjecture 5 in §6. Inputs from unrefereed preprints are flagged at each use.

Conventions follow [prime.md](prime.md): $v=q^{1/2}$, $M(x)M(y)=v^{\Lambda(x,y)}M(x+y)$, $P^T\Lambda=(D\ 0)$, $Z_u=M(Pu)$, $\Omega(u,w)=\Lambda(Pu,Pw)$, so $Z_uZ_w=v^{\Omega(u,w)}Z_{u+w}$ and $\Lambda(Pu,m)=\sum_i u_id_im_i$ on the mutable coordinates of $m$. A factor of width $d$, type $\epsilon$ and letter $U$ is
$$\log A_{d,\epsilon}(UZ_u)=\sum_{\ell\ge1}\frac{(-1)^{(\ell-1)\epsilon}U^\ell Z_{\ell u}}{\ell\,(v^{d\ell}-v^{-d\ell})}.$$
For $H=\sum_k L_kZ_{ku}$ one has $Z_uM(m)=v^{2\sigma}M(m)Z_u$ with $\sigma=\Lambda(Pu,m)$. The adjoint action is therefore
$$\mathrm{Ad}_{e^H}M(m)=\sum_{j\ge0}[z^j]F_\sigma(z)\,M(m+jPu),\qquad F_\sigma(z)=\exp\Big(\sum_k L_k(v^{k\sigma}-v^{-k\sigma})z^k\Big). \tag{0}$$
A broken line crossing the wall uses $e^{\mathrm{sgn}(\sigma)H}$ (the favorable side, [prime.md](prime.md) §3), so its coefficients are those of $F_{|\sigma|}$. Write $[n]_x=(x^n-x^{-n})/(x-x^{-1})$.

## 2. The first correction between incomparable widths (proved, no preprint input)

**Proposition 1.** Let $A_{d,\epsilon}(UZ_\alpha)$ and $A_{e,\epsilon'}(U'Z_\beta)$ be allowed factors with $K=\Omega(\alpha,\beta)>0$. Put $g=\gcd(d,e)$, $X=d/g$, $Y=e/g$, $L=\operatorname{lcm}(d,e)$. Let $S=\langle X,Y\rangle\subseteq\mathbb N$ be the numerical semigroup they generate.

1. In the factorization of $A_{d,\epsilon}(UZ_\alpha)A_{e,\epsilon'}(U'Z_\beta)$ in reverse angular order, the ray of $\alpha+\beta$ has log coefficient
$$L_{\alpha+\beta}=UU'\,\frac{v^K-v^{-K}}{(v^d-v^{-d})(v^e-v^{-e})}$$
at $Z_{\alpha+\beta}$. On $M(m)$ it acts at first order by $P(\sigma)=UU'\,(v^K-v^{-K})(v^\sigma-v^{-\sigma})/((v^d-v^{-d})(v^e-v^{-e}))$, with $\sigma=\Lambda(P(\alpha+\beta),m)\in g\mathbb Z$.
2. $P(\sigma)\in\mathbb Z[v^{\pm1}]$ for every $\sigma\in g\mathbb Z$. For $\sigma=gs$ with $s>0$, $P(\sigma)\in\mathbb N[v^{\pm1}]$ **if and only if $s\in S$**. If $s\notin S$, $P(\sigma)$ has a coefficient equal to $-1$ (the coefficient at $q^s$ in the normalization of the proof).

In particular, if $d,e$ are comparable then $S=\mathbb N$ and every $\sigma$ is fine, as in [prime.md](prime.md). If they are incomparable ($X,Y\ge2$), the gaps of $S$, for instance $s=1$, give negative coefficients.

*Proof.* (1) Allowedness gives $d\mid K$ and $e\mid K$, so $L\mid K$. Write $\log$ of the left product as $X_1+Y_1+\tfrac12[X_1,Y_1]+\dots$ by Baker–Campbell–Hausdorff, with $X_1=UZ_\alpha/(v^d-v^{-d})$ and $Y_1=U'Z_\beta/(v^e-v^{-e})$ the linear terms. In the reordered product $e^{Y}e^{M}e^{X}$ the bidegree $(1,1)$ part of the log is $M_{11}+\tfrac12[Y_1,X_1]$. Comparing gives $M_{11}=[X_1,Y_1]$, and $[Z_\alpha,Z_\beta]=(v^K-v^{-K})Z_{\alpha+\beta}$. By (0) the first-order action is $L_{\alpha+\beta}(v^\sigma-v^{-\sigma})$. Also $\sigma=\Lambda(P\alpha,m)+\Lambda(P\beta,m)\in d\mathbb Z+e\mathbb Z=g\mathbb Z$.

(2) Put $q=v^{2g}$, so $v^n-v^{-n}=v^{-n}(q^{n/g}-1)$ for $g\mid n$. Then, up to a monomial factor,
$$P(\sigma)\doteq\frac{q^{K/g}-1}{q^{XY}-1}\cdot\frac{(q^{XY}-1)(q^s-1)}{(q^X-1)(q^Y-1)}=\Big(\sum_{j=0}^{K/L-1}q^{jXY}\Big)\cdot(1-q^s)H_S(q),$$
where $H_S(q)=\sum_{n\in S}q^n=(1-q^{XY})/((1-q^X)(1-q^Y))$ is the Hilbert series of the semigroup ring, and $XY=L/g$. The coefficient of $q^N$ in $(1-q^s)H_S$ is $[N\in S]-[N-s\in S]$. If $s\in S$ then $S+s\subseteq S$, so all coefficients are $\ge0$. The product is a polynomial because the left side is, so positivity follows. If $s\notin S$, the coefficient at $q^s$ is $0-1=-1$ because $0\in S$. In the full product the coefficient at $q^s$ also collects the coefficients of $(1-q^s)H_S$ at $q^{s-jXY}$ for $j\ge1$. These degrees are negative, since $s\le XY-X-Y<XY$ (Frobenius number). So the coefficient stays $-1$. Laurentness: since $\gcd(X,Y)=1$, the denominator $(q^X-1)(q^Y-1)$ is $\Phi_1^2$ times the distinct cyclotomic polynomials $\Phi_k$, $1<k\mid X$ or $1<k\mid Y$. Each of these divides $q^{XY}-1$ once, and $q^s-1$ supplies the second $\Phi_1$. So $(q^{XY}-1)(q^s-1)/((q^X-1)(q^Y-1))$ is a polynomial, and $(q^{K/g}-1)/(q^{XY}-1)$ is one because $L\mid K$. $\square$

*Checks.* [general.py](general.py) Part 1 tests the criterion in 19,734 cases ($d,e\le12$, $K\in L\cdot\{1,2,3\}$, $0<\sigma\le60$). Part 1b compares $P(\sigma)$ with the $(1,1)$ coefficient produced by the independent integral adjoint code [atoms.py](atoms.py) on 882 test exponents, including mixed signs. Both pass ([general.log](general.log)).

**Where the gaps live.** Let $i,j$ be mutable with $b_{ij}\neq0$ and $d_i,d_j$ incomparable. Write $d_i=gX$, $d_j=gY$ with $X,Y\ge2$ coprime. From $Xb_{ij}=-Yb_{ji}$ we get $Y\mid b_{ij}$, $X\mid b_{ji}$, so $|b_{ij}b_{ji}|=XYk^2\ge6$: the rank-two subseed is wild. The invariant form of the rank-two Cartan companion, symmetrized by $D$, takes the value $d_i+d_j-d_i|b_{ij}|=g(X+Y-XYk)<0$ at $e_i+e_j$, because $(X-1)(Y-1)\ge2$. For the transposed companion, symmetrized by $D^{-1}$, the value is $(1/X+1/Y-k)/g<0$. So $e_i+e_j$ is imaginary in both root systems and is not a real root. In a rank-two diagram the walls that bound cluster chambers are spanned by real roots, a standard fact not re-proved here. The nonpositivity of Proposition 1 therefore sits in the Badlands of that rank-two subdiagram, never on a cluster wall. This is consistent with positivity of cluster monomials and with Nakanishi's nonpositive theta coefficients, and it makes the latter explicit at first order.

## 3. Arbitrary widths: double-string packets (conditional)

**Input used (unrefereed).** As in [prime.md](prime.md) §2: the two-alphabet Schur positivity for the product of two width-$L$ factors with integral pairing $k$ in $t=v^L$, Tang, *Another proof of quantum Laurent positivity, II*, hexagon:2611.00279v3, Proposition 6.2, Theorem 6.5 and (7.6). We also use the specialization lemma (1) of [prime.md](prime.md) §1, which is proved there.

**Definition.** Fix $L$ and divisors $x,y\mid L$. A *double-string packet* at charge $u$, of type $\epsilon$, with widths $(x,y)$ and letter polynomial $P\in\mathbb N[v^{\pm1}]$, is
$$G=\prod_{\ell}A_{L,\epsilon}(\ell\,Z_u)\quad\text{over the monomials }\ell\text{ of }P\cdot[L/x]_{v^x}\cdot[L/y]_{v^y}\text{, with multiplicity.}$$
For $x=L$ or $y=L$ it is a product of allowed width-$x$ (resp. width-$y$) factors, by (2) of [prime.md](prime.md).

**Theorem 2.** Let $A_{d,\epsilon_\alpha}(UZ_\alpha)$ and $A_{e,\epsilon_\beta}(U'Z_\beta)$ be allowed, with $K=\Omega(\alpha,\beta)>0$ and **no comparability assumption**. Put $L=\operatorname{lcm}(d,e)$, $k=K/L\in\mathbb Z$, $r=L/d$, $s=L/e$. Then their product equals, in reverse angular order, the two outer factors with finitely many double-string packets per bounded height between them. The packet at $a\alpha+b\beta$ ($a,b>0$) has widths
$$x_{a}=d\gcd(r,a),\qquad y_{b}=e\gcd(s,b),$$
type $kab+a\epsilon_\alpha+b\epsilon_\beta$ mod 2, and a bar-invariant letter polynomial in $\mathbb N[v^{\pm1}]$ times $U^aU'^b$. Each such packet acts on $M(m)$ positively, coefficient by coefficient, whenever
$$|\sigma|\in\mathbb N x_a+\mathbb N y_b,\qquad \sigma=\Lambda(P(a\alpha+b\beta),m).$$
Consequently, for the primitive ray $u_0=a_0\alpha+b_0\beta$, the whole ray element acts positively on $M(m)$ whenever $|\sigma_0|\in\mathbb N a_0d+\mathbb N b_0e$ (the *ray semigroup*), with $\sigma_0=\Lambda(Pu_0,m)$. This holds in particular whenever $\Lambda(P\alpha,m)$ and $\Lambda(P\beta,m)$ have the same sign.

*Proof.* Split each input into width-$L$ letters by (2) of [prime.md](prime.md): $r$ letters $v^{d(2j+1-r)}$ for $\alpha$ and $s$ letters for $\beta$. This is an identity of group elements and needs no comparability. The two products now have common width $L$ and integral pairing $k$ in $t=v^L$. The cited two-alphabet theorem expresses the reordered product as width-$L$ factors at $a\alpha+b\beta$ whose letters, counted additively, are $\sum n_{j,\lambda,\mu}t^js_\lambda(\mathcal U)s_\mu(\mathcal V)$ with $n\in\mathbb N$, $|\lambda|=a$, $|\mu|=b$, and with the stated type (as in [prime.md](prime.md) §2). Substitute the two strings. By [prime.md](prime.md) (1), $s_\lambda(v^{d(1-r)},\dots,v^{d(r-1)})=[r/g_a]_{v^{dg_a}}T_\lambda$ with $g_a=\gcd(r,a)$ and $T_\lambda\in\mathbb N[v^{\pm1}]$, and likewise for $\mu$. Since $[r/g_a]_{v^{dg_a}}=[L/x_a]_{v^{x_a}}$, the letters are $P\cdot[L/x_a]_{v^{x_a}}[L/y_b]_{v^{y_b}}$ with $P=\sum n\,t^jT_\lambda T'_\mu\in\mathbb N[v^{\pm1}]$. (Bar invariance of $P$ is not used. It holds in every computed case and follows from $\overline{A_{d,\epsilon}(Z)}=A_{d,\epsilon}(Z)^{-1}$ under the bar anti-involution, together with uniqueness of the factorization.)

Action. For a packet of type $\epsilon$, use $\sum_{\ell}p_\ell(\ell\text{-string})$, Adams operations and $[L/x]_{v^{\ell x}}(v^{\ell L}-v^{-\ell L})^{-1}=(v^{\ell x}-v^{-\ell x})^{-1}$. Then (0) gives
$$\log F_\sigma(z)=\sum_{\ell\ge1}\frac{(-1)^{(\ell-1)\epsilon}z^\ell}{\ell}\;p_\ell(P)\,\frac{(v^{\ell L}-v^{-\ell L})(v^{\ell\sigma}-v^{-\ell\sigma})}{(v^{\ell x}-v^{-\ell x})(v^{\ell y}-v^{-\ell y})}.$$
Let $\sigma=a'x+b'y$ with $a',b'\in\mathbb N$, and use $v^{A+B}-v^{-A-B}=v^A(v^B-v^{-B})+v^{-B}(v^A-v^{-A})$. The fraction becomes $p_\ell(Q)$ with
$$Q=v^{a'x}[b']_{v^y}[L/x]_{v^x}+v^{-b'y}[a']_{v^x}[L/y]_{v^y}\in\mathbb N[v^{\pm1}].$$
Hence $\log F_\sigma=\sum_\ell(-1)^{(\ell-1)\epsilon}p_\ell(PQ)z^\ell/\ell$. So $F_\sigma=\prod(1+\ell z)$ ($\epsilon=1$) or $\prod(1-\ell z)^{-1}$ ($\epsilon=0$) over the monomials $\ell$ of $PQ$, which is positive. Negative $\sigma$ is handled by the inverse on the favorable side, as in (0). For the ray: if $\sigma_0=a_0dn_1+b_0en_2$ with $n_i\ge0$, then for the packet at $(ka_0,kb_0)$ we have $k\sigma_0=ka_0dn_1+kb_0en_2$. Here $x_{ka_0}\mid ka_0d$ and $y_{kb_0}\mid kb_0e$, so $k\sigma_0\in\mathbb Nx+\mathbb Ny$. $\square$

**Rank two.** Let $P$ be the extended exchange matrix of a rank-two seed with any $(b,c)$ and any compatible frozen part, with labels ordered so that $\Omega(e_1,e_2)=d_1b_{12}>0$. The quantum cluster scattering diagram is then the reordering of $A_{d_1,1}(Z_{e_1})A_{d_2,1}(Z_{e_2})$, since there is a single joint. So Theorem 2 describes it completely: every wall is a product of double-string packets, and every ray acts positively on $M(m)$ when $m_1m_2\ge0$. More precisely, the ray at $(a_0,b_0)$ acts positively when $|a_0d_1m_1+b_0d_2m_2|\in\mathbb Na_0d_1+\mathbb Nb_0d_2$. Proposition 1 shows that this semigroup is sharp at the ray $(1,1)$.

*Checks, independent of the cited preprint.* [general.py](general.py) Parts 2 and 3 compute the exact factorization over $\mathbb Q(v)$ ([qfrac.py](qfrac.py), exact rational functions), with no Schur functions used. This covers 12 width pairs, among them incomparable $(2,3),(2,5),(3,4),(4,6),(6,10),(6,15),(4,10),(5,3)$, with $k\in\{1,2\}$ and all four type pairs, through height 5. At each bidegree the letter polynomial is recovered by peeling Adams powers of lower packets and dividing by $[L/x]_{v^x}[L/y]_{v^y}/(v^L-v^{-L})$, with $x,y,\epsilon$ as predicted. All 529 packets come out as bar-invariant Laurent polynomials with nonnegative coefficients. The ray actions $F_\sigma$ were checked for $0<\sigma\le40$: all 8,534 pairs (ray, $\sigma$) with $\sigma$ in the ray semigroup are positive, and 569 gap pairs show a negative coefficient. For comparable widths, (1,6) and (2,4), there are no gaps, and the packets agree with [atoms.log](atoms.log). See [general.log](general.log).

## 4. Why the propagation of [prime.md](prime.md) §3 does not extend

In rank $\ge3$ the outputs of an incomparable collision are double-string packets, not allowed factors. A later collision with another wall needs a common width $L'$, a multiple of all widths involved, and an **integral** pairing in $t=v^{L'}$. This fails in general. Take $D=(2,3,1)$ and a compatible principal part with $b_{12}=3$, $b_{21}=-2$, $b_{13}=1$, $b_{31}=-2$, $b_{23}=1$, $b_{32}=-3$ ($DB$ is skew-symmetric). The packet at $e_1+e_2$ has widths $(2,3)$ relative to $L=6$, and the wall $e_3$ has width 1. But $\Omega(e_1+e_2,e_3)=d_1b_{13}+d_2b_{23}=5$, which is not divisible by $L'=6$. In $t=v^6$ the pairing would be $5/6$. Neither the skew-symmetric two-alphabet theorem nor (2) of [prime.md](prime.md) applies, and the substitution $t=s^6$ returns to a skew-symmetrizable two-wall problem whose inputs are no longer allowed. The semigroup bookkeeping itself would propagate, since Kronecker coefficients are nonnegative and give $s_\lambda(\mathcal A\otimes\mathcal B)=\sum g_{\lambda\mu\nu}s_\mu(\mathcal A)s_\nu(\mathcal B)$. **The missing ingredient is a two-wall positivity theorem in alphabets for non-allowed inputs**, which we do not have. Even with it, walls act nonpositively at gap exponents (Proposition 1), and theta functions are not positive in general (Nakanishi). Cluster monomials would still require that broken lines bend only at exponents in the relevant semigroups, or that the negative bends cancel. We have not tested whether broken lines of cluster monomials ever bend at gap exponents. That is the natural next experiment.

## 5. Freezing: from seeds to mutation paths (conditional on the cited results)

**Corollary 3.** Let $t,s$ be seeds of a skew-symmetrizable quantum cluster pattern (integral compatible, invertible frozen variables) joined by a mutation path whose labels lie in a set $I$. Suppose the seed $t$, with the mutable directions outside $I$ frozen, satisfies one of the following:

* (i) $|I|\le3$. For $|I|=3$ this is Tang, arXiv:2609.30387v1, Theorem 1.1, which relies on the unrefereed (ii). For $|I|\le2$ the pattern is acyclic and (ii) applies;
* (ii) $B_t[I,I]$ is mutation-acyclic (Tang, hexagon:2609.00124v4, Theorem 1.1, unrefereed);
* (iii) $d_i=cp^{s_i}$ for $i\in I$ ([prime.md](prime.md), which uses two unrefereed Tang preprints);
* (iv) $\operatorname{lcm}_{i\in I}d_i$ divides every entry of $D_IB_t[I,I]$ ([folding.md](folding.md) Corollary, which uses only Davison's refereed theorem);
* (v) the combined condition of [prime.md](prime.md) §4 for $I$.

Then every cluster monomial of $s$ has a Laurent expansion in $t$ with coefficients in $\mathbb N[v^{\pm1}]$.

*Proof.* Keep all rows of $\widetilde B_t$ and only the columns in $I$. Row $k\in I$ of $\widetilde B_t^T\Lambda_t$ is $d_ke_k^T$, so the restricted matrix is compatible with $D_I$, and all directions outside $I$ have zero entries. This is the freezing statement of Tang, arXiv:2609.30387v1, §2.3. Berenstein–Zelevinsky mutations at labels in $I$ agree in both patterns, so the cluster variables of $s$ in directions in $I$ are cluster variables of the frozen pattern. Those outside $I$ are variables of $t$. Each listed hypothesis gives positivity in the frozen pattern, and all are stated with arbitrary integral compatible frozen rows. A cluster monomial is $v^h$ times an ordered product of these. $\square$

So positivity is known, conditionally, for all pairs of seeds in **any rank** that are joined by paths using at most three labels, or by paths inside a one-prime or divisible index set. The general pair of seeds is not covered.

## 6. Tang's rank-three induction in higher rank: a reduction to a classical support statement

Tang's rank-three proof (arXiv:2609.30387v1, §§3–5) is an induction on word length with three ingredients:

* **Corollary 2.2:** pair patterns are positive with arbitrary frozen rows (from the unrefereed acyclic theorem by freezing);
* **Lemma 3.1:** the least exponent in an unchanged direction is the same in adjacent seeds;
* **Lemma 3.2:** if $F$ is positive in $W,W[a],W[b]$ and every $h\in\mathrm{supp}_{W[a]}F$ with $h_a>0$ has $h_b\ge0$, then $F$ is a positive sum of localized $a,b$ monomials in $W[a],W,W[b]$, hence positive in the whole $a,b$ pattern through $W$;

plus **Proposition 4.1**, the support condition, proved by a tropical weight argument specific to directed three-cycles.

We re-checked the proofs of Corollary 2.2 and Lemmas 3.1 and 3.2 line by line. **None of them uses the rank.** The $X_k$-grading of $K_k[X_k^{\pm1};\sigma_k]$, the identity $[G]_{W[k],k\in I}=[G]_{W,k\in-I}$, the localization and the sign bookkeeping all hold in any rank. So the induction of Tang's §5 runs verbatim in rank $n$, except for the support condition. Precisely:

**Theorem 4 (conditional reduction).** Fix a skew-symmetrizable principal matrix $B$ and a quantum pattern with any integral compatible frozen part. Assume:

* (R2) rank-two quantum positivity with invertible frozen variables and arbitrary compatible frozen rows (Tang, hexagon:2609.00124v4, Theorem 1.1, through arXiv:2609.30387v1, Corollary 2.2; unrefereed);
* (SC*) for every quantum cluster variable $x$ and tree vertex $T$, set $\delta(x,T)=\min\{\mathrm{dist}(S,T):x\text{ is a cluster variable of }S\}$. There is a vertex $S_0\ni x$ with $\mathrm{dist}(S_0,T)=\delta(x,T)$ whose reduced word $S_0\to T$ either uses at most two labels or satisfies the following. Write its maximal terminal two-label segment as starting with $a$, with other label $b$, preceded by $c$, and let $W$ be the vertex before the segment. Then either every $h\in\mathrm{supp}_{W[a]}(x)$ with $h_a>0$ has $h_b\ge0$, or every $h\in\mathrm{supp}_{W[b]}(x)$ with $h_b>0$ has $h_a\ge0$.

Then every cluster monomial of the pattern has coefficients in $\mathbb N[q^{\pm1/2}]$ in every seed.

*Proof.* Strong induction on $\delta=\delta(x,T)$, for all $x,T$ at once. For $\delta=0$, $x$ is a variable of $T$. Take $S_0$ as in (SC*), with word of length $N=\delta$. The first label is the direction $i_0$ of $x$ in $S_0$, since otherwise the neighbour of $S_0$ contains $x$ and is closer. With at most two labels, use (R2) via Tang's Corollary 2.2. Otherwise $\delta(x,W)\le N-\ell<N$ and $\delta(x,W[a]),\delta(x,W[b])\le N-\ell+1<N$, where $\ell\ge2$ is the segment length. So $x$ is positive in all three by induction. Positivity in $W[a]$ (resp. $W[b]$) means the quantum support projects onto the support of the specialization at $q^{1/2}=1$ with frozen variables set to 1, which is the coefficient-free classical cluster variable (Tang, §2.2). So (SC*) is exactly the hypothesis of Lemma 3.2, with $a,b$ swapped in the second case. Lemma 3.2 and Corollary 2.2 then give positivity in the $a,b$ pattern through $W$, which contains $T$. Monomials follow because products of positive Laurent polynomials are positive. $\square$

In mutation-acyclic classes (SC*) is not needed, since the unrefereed acyclic theorem applies directly. Theorem 4 therefore reduces the open part of #459, modulo the unrefereed rank-two/acyclic input, to the **classical** statement (SC*) for mutation-cyclic skew-symmetrizable classes.

**The naive version of (SC*) is false.** If one asks for the support condition along every reduced word, or along every word of minimal length, it fails in rank four. This happens already for skew-symmetric mutation-cyclic quivers, where positivity is Davison's theorem. Exact classical computations ([sc3.py](sc3.py), [sc4.py](sc4.py), [sc5.py](sc5.py), logs [sc.log](sc.log), [sc5.log](sc5.log)):

* For the Markov quiver on $\{0,1,2\}$ plus a vertex $3\to0$, the word $S_0\to T$ equal to $(3,0,2,0)$, completed to the target word $(3,0,2,0,3)$, has $a=0$, $b=3$, $c=2$. The source variable $x_3(S_0)$ has the monomial with exponent $(1,4,-2,-1)$ in $W[a]$, so $h_0>0>h_3$. The condition also fails in $W[b]$.
* Among geodesic target words of length at most 5, the step fails, in both orientations, for 2 of 231 words (Markov $+\,3\to0$) and 2 of 266 (Markov $+\,0\to3\to1$).
* Tang's Proposition 4.1 itself held in all 31 random rank-three mutation-cyclic cases tested ([sc2.py](sc2.py)), which also cross-checks the code.

**But (SC*) as stated held in every case tested.** For every failing geodesic word there was another geodesic word for the same pair $(x,T)$ whose step works ([sc6.py](sc6.py), [sc7.py](sc7.py), [sc8.py](sc8.py), logs [sc6.log](sc6.log), [sc7.log](sc7.log), [sc8.log](sc8.log)). The tested classes: Markov plus a vertex in four ways (skew-symmetric); a valued three-cycle with $D=(1,1,2)$ plus a vertex; rank-four classes with an edge of incomparable widths 2 and 3, whose rank-three core is mutation-acyclic; acyclic classes; and the mutation-cyclic three-cycle with $D=(2,3,6)$ and weights $6,8,12$ (rank three only; its rank-four extensions did not finish). The counts are in §8. **No mutation-cyclic rank-four class with incomparable widths was completed**, so the evidence for the genuinely new case is weakest exactly where it matters.

**Conjecture 5.** (SC*) holds for every skew-symmetrizable mutation-cyclic class.

By Theorem 4, Conjecture 5 together with the unrefereed rank-two/acyclic theorem would settle #459. Two cautions. First, our tests identify cluster variables in the **coefficient-free classical** algebra. (SC*) refers to the quantum pattern, whose identification of seeds could a priori be finer. The two agree if exchange graphs do not depend on coefficients; we do not rely on this, and we only tested the coefficient-free version. Second, the evidence covers words of length at most 5 in rank four and length at most 4 for the large-weight class, which is thin.

## 7. Ledger: proved, conditional, open

| Statement | Status | Inputs |
|---|---|---|
| Proposition 1 (first-order coefficient, semigroup criterion), wildness of incomparable edges | proved here | none beyond BCH and the Hilbert series of $\langle X,Y\rangle$ |
| Theorem 2 (double-string factorization, semigroup positivity, full rank-two diagram) | conditional | Tang hexagon:2611.00279v3, Prop. 6.2, Thm. 6.5, (7.6) (unrefereed); [prime.md](prime.md) (1) |
| §4 obstruction to propagation | observation with explicit example | none |
| Corollary 3 (freezing) | conditional on the cited case | Tang arXiv:2609.30387v1 and hexagon:2609.00124v4 (unrefereed), [prime.md](prime.md), [folding.md](folding.md) (Davison only) |
| Theorem 4 (reduction of #459 to (SC*) + rank two) | proved, conditional on (R2) | Tang arXiv:2609.30387v1, Lemmas 3.1, 3.2 and Corollary 2.2 (proofs re-checked here, rank-free); (R2) from hexagon:2609.00124v4 (unrefereed) |
| Naive support condition along all (geodesic) words | **false** in rank 4, explicit example | exact computation |
| Conjecture 5 ((SC*) for mutation-cyclic classes) | open; no counterexample in the tests | |
| #459 in general | **open** | |

## 8. Verification record

All computations use exact integer or rational arithmetic (Python `fractions`, plus the $\mathbb Q(v)$ field in [qfrac.py](qfrac.py)). No third-party packages are used. Reproduce with [run_general.sh](run_general.sh).

* [general.py](general.py) → [general.log](general.log). Proposition 1: 19,734 cases plus 882 adjoint cross-checks. Theorem 2: 12 width pairs through height 5, 469 interior rays, 529 packets all positive double strings; 8,534 semigroup pairs (ray, $\sigma$) all positive; 569 gap pairs with a negative coefficient. A height-6 run was started and stopped for time; its partial output agreed.
* [sc2.py](sc2.py) → [sc.log](sc.log): Tang's Proposition 4.1 in 31 random rank-three mutation-cyclic cases (passes).
* [sc3.py](sc3.py) → [sc3.log](sc3.log) (all reduced words, lengths 3 and 4), [sc4.py](sc4.py) → [sc.log](sc.log), [sc5.py](sc5.py) → [sc5.log](sc5.log): failures of the naive support condition on geodesic paths and on geodesic target words in rank four. The length-5 runs completed for three quivers. They stopped at an obsolete safety cap in the division routine (now raised), so complete length-4 runs for all five quivers are appended.
* [sc6.py](sc6.py) → [sc6.log](sc6.log): (SC*) per pair $(x,T)$. Length $\le5$ complete for Markov plus isolated vertex (66 pairs), Markov $+\,3\to0$ (168 pairs, 2 rescued by a second geodesic word) and Markov $+\,0\to3\to1$ (233 pairs, 2 rescued). Length $\le4$ for all five quivers (247 pairs). **No blocked pair.**
* [sc7.py](sc7.py) → [sc7.log](sc7.log): length $\le4$ for three rank-four classes containing an edge with incomparable widths 2, 3 (their rank-three core with $D=(2,3,1)$ is not mutation-cyclic) and two acyclic classes (150 pairs). **No blocked pair.**
* [sc8.py](sc8.py) → [sc8.log](sc8.log): the mutation-cyclic three-cycle with $D=(2,3,6)$ (weights 6, 8, 12), length $\le4$: 24 pairs, no blocked pair. (Rank three is covered by Tang's Proposition 4.1 anyway.) The rank-four extensions were stopped unfinished, and no result is claimed for them.

The classical exact-division routine in [sc.py](sc.py) asserts integrality and terminates only on an exact zero remainder, so every recorded Laurent polynomial is exact.

## 9. Files

[general.md](general.md) (this note), [general.py](general.py), [qfrac.py](qfrac.py), [sc.py](sc.py), [sc2.py](sc2.py), [sc3.py](sc3.py), [sc4.py](sc4.py), [sc5.py](sc5.py), [sc6.py](sc6.py), [sc7.py](sc7.py), [sc8.py](sc8.py), [run_general.sh](run_general.sh), and logs [general.log](general.log), [sc3.log](sc3.log), [sc.log](sc.log), [sc5.log](sc5.log), [sc6.log](sc6.log), [sc7.log](sc7.log), [sc8.log](sc8.log). The earlier files are unchanged.
