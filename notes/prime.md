# Quantum Laurent positivity for a prime-power symmetrizer

Private research draft, 13 December 2026. Partial answer to [ProofAtlas 459](https://www.proofatlas.ai/open-problems/). The two preprint inputs used below should be checked independently before relying on this conclusion.

## The claim

Write $M(x)M(y)=v^{\Lambda(x,y)}M(x+y)$ in the based quantum torus of a compatible seed. Let $P$ be the extended exchange matrix, $P^T\Lambda=(D\ 0)$, $D=\operatorname{diag}(d_i)$ positive integral.

**Theorem.** Suppose $d_i=c p^{s_i}$ for a common integer $c>0$, a single prime $p$, and nonnegative integers $s_i$. Every quantum theta series has nonnegative integral Laurent polynomial coefficients in the positive chart, coefficient by coefficient. In particular every cluster monomial has a positive Laurent expansion in every cluster. There is no hypothesis on rank, the existence of a reddening sequence, or acyclicity.

The proof uses the following two ingredients.

* We use the two-alphabet Schur positivity theorem of [Tang, *Another proof of quantum Laurent positivity, II*, v3](https://hexagonmath.org/pdf/2611.00279v3), Proposition 6.2, Theorem 6.5 and the logarithm calculation (7.6). The positivity in **alphabets** is important. Ordinary Laurent positivity in one parameter would not suffice.
* We use the compatible scattering formalism of [Tang, *Finite quantum theta functions for skew-symmetrizable seeds*, v4](https://hexagonmath.org/pdf/2610.00201v4), §§2–3, Proposition 3.4 and the cluster monomial identification in the proof of Theorem 1.1. We supply the stronger coefficient positivity step below. The finite-height propagation argument follows the incoming-direction argument of the first paper, §9, also used in Theorem 5.2 of the second paper.

## 1. Splitting a specialized Schur character

Let $r\ge1$ and let $\lambda$ be a partition of $a>0$. Write $g=\gcd(r,a)$ and
$$
 S(x)=s_\lambda(x^{1-r},x^{3-r},\ldots,x^{r-1}).
$$
Then
$$
 S(x)=[r/g]_{x^g} T(x),\qquad T(x)\in\mathbb N[x^{\pm1}],
 \qquad [n]_u=(u^n-u^{-n})/(u-u^{-1}). \tag{1}
$$

Indeed, up to a monomial, $S$ is $F(z)=s_\lambda(1,z,\ldots,z^{r-1})$ at $z=x^2$. This polynomial is symmetric about degree $a(r-1)/2$ and unimodal. For completeness, evaluate the Schur functor of shape $\lambda$ on the irreducible $r$-dimensional complex representation of $\mathrm{SL}_2$. Its weight polynomial is $S$. Decomposition into irreducibles writes it as a sum of centered strings of step two, all in the same parity. This includes the zero representation.

For each $r$-th root of unity $\zeta$, cyclic permutation of the variables gives $F(\zeta)=\zeta^a F(\zeta)$. Therefore $(1-z^r)/(1-z^g)$ divides $F$ in $\mathbb Z[z]$, since all relevant roots are simple. In the first half of the quotient the coefficient at $j$ is
$$
 \sum_{i\ge0}(F_{j-ir}-F_{j-ir-g})\ge0
$$
using zero for negative subscripts. Indeed the center of the quotient is $(a(r-1)-r+g)/2$, no greater than the center of $F$. Symmetry handles the other half. Restoring the monomial proves (1).

## 2. A two-width factorization

A charge $u\in\mathbb N^n\setminus\{0\}$ has monomial $Z_u=M(Pu)$. Set $\Omega(u,w)=\Lambda(Pu,Pw)$, so $Z_uZ_w=v^{\Omega(u,w)}Z_{u+w}$. Define a factor of width $d$, type $\epsilon\in\{0,1\}$ and central letter $U$ by
$$
 \log A_{d,\epsilon}(U Z_u)=
 \sum_{\ell\ge1}\frac{(-1)^{(\ell-1)\epsilon} U^\ell Z_{\ell u}}
 {\ell(v^{d\ell}-v^{-d\ell})}.
$$
Type one is elementary and type zero is complete. All products are in the charge completion over $\mathbb Q(v)$. Letters will be Laurent monomials $v^h$. A factor is allowed if $d\mid \Lambda(Pu,m)$ for every integral exponent $m$.

**Local lemma.** Let two allowed factors at $\alpha,\beta$ have positive pairing $K=\Omega(\alpha,\beta)>0$ and comparable widths $d,e$ under divisibility. Put $L=\max(d,e)$ and $k=K/L$. Their product in this order has a factorization in reverse angular order, with the unchanged outer factors and finitely many factors per bounded height, all having positive multiplicities. At $a\alpha+b\beta$ with $a,b>0$ the factors have width
$$
 w=\gcd(L,ad,be)
$$
and type $kab+a\epsilon_\alpha+b\epsilon_\beta$ modulo two. The output factors are allowed.

**Proof.** Since both widths divide $K$, $k$ is an integer. Splitting a small width $d$ into $r=L/d$ letters of width $L$ is exact:
$$
 A_{d,\epsilon}(UZ)=\prod_{j=0}^{r-1} A_{L,\epsilon}(U v^{d(2j+1-r)} Z).
 \tag{2}
$$
Compare logarithms at each $\ell$. The analogous equality holds at the second input. At least one of these splittings uses a single letter.

Take $t=v^L$. The two directions now multiply with pairing $k$ in parameter $t$. Apply the two-alphabet result cited above before substituting for any letters. To specify exactly the consequence used, write $\mathcal U,\mathcal V$ for the two alphabets. For bidegree $(a,b)$ the output is a finite multiset of elementary or complete factors of width $L$ whose letters, counted additively, are
$$
 \sum_{j,\lambda,\mu} n_{j,\lambda,\mu}\,t^j s_\lambda(\mathcal U)s_\mu(\mathcal V),
 \quad |\lambda|=a,\quad |\mu|=b,\quad n_{j,\lambda,\mu}\in\mathbb N.
$$
In the source this is the primitive character, with the involution transposing partitions on each complete input. In (7.6) the sign exponent is $j-1+a(1-\epsilon_\alpha)+b(1-\epsilon_\beta)$ modulo two. Since $j\equiv kab-a-b+1$ by Theorem 6.5, the output type is as claimed. Thus every monomial of this character can be treated as a letter of the same type at this bidegree. The logarithm uses powers of individual letters, not powers of their sum.

If $d\le e=L$, the second Schur polynomial after substitution is zero or a monomial. By (1) the first is a monomial times a nonnegative Laurent polynomial times $[r/g]_{v^{dg}}$, where $g=\gcd(r,a)$. Thus the letters are a disjoint multiset union of complete strings of the form on the right of (2), now with small width $dg=w$. Applying (2) in reverse gives the desired factors. For $e<d$ apply (1) to the second alphabet with degree $b$ instead. Divisibility of both $ad$ and $be$ by $w$ gives the allowed pairing property at the new charge. This proves the lemma.

## 3. Propagating the factorization

The initial walls use $A_{d_i,1}(Z_{e_i})$. All are allowed by compatibility. Every pair of widths $cp^s,cp^t$ is comparable, and the width in the local lemma is again of that form. This is where the single-prime assumption enters.

Fix a height cutoff $H$, using $|u|=\sum u_i$. In a two-dimensional positive cone one may reorder any finite word of these factors by adjacent inverted swaps using the lemma. For a swap with sum of heights $j$, the new interior factors all have height at least $j$. The number of inversions whose height sum is $j$ falls by one, and the earlier counts are unchanged. If $j>H$, simply commute modulo terms above $H$. The lexicographic tuple of inversion counts for $2,\ldots,H$, followed by the total number, strictly decreases. The resulting grouped ray factors are unique as elements, by comparing one height at a time. This is the argument of Lemmas 7.3–7.4 of the first paper. The actual factor lists need not be unique.

Here are details of the passage to the full scattering diagram. In the exponent space a wall of charge $u$ has normal $\nu_u(m)=\Lambda(Pu,m)$ and incoming direction $Pu$. At finite height use a polyhedral representative with outgoing corrections. Induct on $H$ to show that every merged wall at a general point has the required positive factorization through that height. At height one the assertion holds by definition. For a fixed ray, follow a line in its wall hyperplane parallel to the incoming direction, from far in that direction back to the desired cell. The starting factor is initial or trivial, since each of the finitely many noninitial outgoing supports on the ray has recession cone excluding that direction. A generic offset avoids higher codimension intersections and joints parallel to the line. Normals independent in charge space remain independent by compatibility.

At a transverse joint the local normals span a plane with nonzero alternating form. A second normal with zero pairing would have hyperplane parallel to the line. Order the relevant rays with positive pairing from earlier to later. At the incoming direction of any ray, earlier normals are positive and later ones negative. Consequently consistency around the joint identifies the ordered product of incoming factors with the reverse ordered product of outgoing ones. This is the local angular factorization of §9.2 of the first paper. It only uses the alternating pairing and the wall direction, and is unchanged for variable widths. All rays lie in the intersection of this plane with the positive charge cone, which is pointed. If the pairing vanishes throughout a plane, the labels commute and pass unchanged.

The incoming factor on the tracked ray is known through $H$ from the preceding segment. Other incoming factors are needed only through $H-1$. Indeed a change in height $H$ is central modulo larger heights and transfers unchanged on its own ray. Choose the lower-height positive factorizations for these other factors as extensions, reorder, and use uniqueness of the ray elements. This gives the required factorization through $H$ on the next segment of the tracked ray. The line crosses only finitely many joints at the cutoff. This proves the induction.

For an exponent $m$ put $s=\Lambda(Pu,m)/d\in\mathbb Z$. The adjoint of an allowed factor, raised to the sign of $s$, acting on $M(m)$ has coefficient at $M(m+jPu)$ equal to the coefficient of $z^j$ in
$$
 \prod_{\ell=1}^{|s|} f_\epsilon\big(U v^{d(2\ell-1-|s|)}z\big),
 \qquad f_1(x)=1+x,\quad f_0(x)=(1-x)^{-1}.
$$
Indeed commuting $M(m)$ across the factor rescales its argument by $v^{2ds}$ and the quotient telescopes, with centering from the based product. At $s=0$ the action is trivial. On one ray the pairing is unchanged by previous choices there. A broken line moves in direction $-m$, so its wall action always has this favorable sign. Every choice has nonnegative Laurent coefficients and at bounded height the merged labels use finite lists. The broken-line formula gives coefficientwise positivity, and the cited mutation theorem identifies cluster monomials with individual theta functions in any seed. Their support is finite by the quantum Laurent phenomenon. This proves the theorem subject to the stated preprint inputs.

## 4. Consequences and limitations

The example with $D=(1,1,2,2)$ left outside [uniform folding](folding.md) is included. Combining the two arguments gives a further sufficient condition. Put $L=\mathrm{lcm}(d_i)$. If some prime $p$ has the property that the prime-to-$p$ part $L_0$ of $L$ divides every entry of $DB$, take
$$
 r_i=L_0/(d_i/p^{v_p(d_i)}).
$$
Then $r_i$ divides row $i$ of $B$ and the lifted widths are $L_0p^{v_p(d_i)}$. Use the theorem on that lift and the projection in the folding proof. This corollary is for cluster monomials only.

A single swap with widths 1 and 6 is valid, but it can produce both 2 and 3. At widths 2 and 3 with pairing 6, a putative positive width-one factorization already fails in bidegree $(1,1)$. The first normalized coefficient is
$$
 \frac{[6]_v}{[2]_v[3]_v}=v^2-1+v^{-2}.
$$
The sign agrees with [Nakanishi's obstruction](https://arxiv.org/abs/2202.01588). This is not a cluster monomial counterexample. For instance a principal matrix with $D=(2,2,3,3)$, $b_{12}=b_{34}=1$ and a nonzero compatible cross entry need not meet either of our sufficient conditions. The full question still requires another idea.

## Verification

[atoms.py](atoms.py) does not evaluate Schur functions. It reconstructs the reordered factors from the adjoint on one exponent by exact Laurent division, using the predicted widths and types, then compares the entire ordered action on four test exponents including mixed signs. [The run](atoms.log) checks 80 two-factor products to height five. These tests probe the local formula only. They do not certify the cited preprints or all-height argument. The research note is private and makes no assertion of priority.
