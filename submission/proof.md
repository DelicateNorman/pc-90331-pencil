# Dyadic five-party replica bounds from stabilizer matrix pencils

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)\
Equal contributions. Physics Commons PC-90331, December 2026.

## 1. Results

Let $\psi$ be a pure stabilizer state of $5k$ prime-dimensional systems, in five parties of $k$ systems each. Write $p$ for the prime and $d=p^k$. Assume **every pair** of parties has maximally mixed joint state. In the notation of [PC-90331][Q], let $N=n^4$, $\delta=[n\equiv2\bmod 3]$. The contraction $Z_n$ is the overlap of $\psi^{\otimes N}$ with its translate: on the sites of $(\mathbb Z/n)^4$ shift party $i$ by $e_i$, the four standard steps, with $e_0=0$. Taking the inverse permutation only conjugates the answer.

**Theorem.** For every power of two $n\ge2$,

$$
 |Z_n|\le d^{-(2n^4-2n^2+\delta)} \tag{1}
$$

in each of the following cases:

* $p$ odd, with **arbitrary** $k$. In fact the exponent can be replaced by $2n^4-n^2-2n+1$.
* $p=2$ and $k=1$ or $2$. In particular this includes every ququart AME stabilizer over two qubits per party, whether or not a minimal support is given.
* $p=2$ and arbitrary $k$ satisfying the subspace condition below.

All results also hold after arbitrary party-local unitaries: they cancel against their conjugates. We do not impose a graph, CSS or real-amplitude hypothesis. By stabilizer we mean the ordinary prime-field Pauli convention, not every possible convention over composite cyclic rings.

**Binary condition.** Write $L$ for the $5k$-dimensional space of stabilizer labels, $P_i$ for projection to the local label space, and $X_{ij}=\ker P_i\cap\ker P_j$ inside $L$. Define

$$
 r=\min_{a,b,c,f\ {\rm distinct}}\left(3k-\dim(X_{fa}+X_{fb}+X_{fc})\right).
$$

Then $0\le r\le k$. We prove (1) for $r\le k/2$ or $r=k$. These alternatives exhaust the integers for $k=1,2$. For $n\ge4$ we give a quantitative estimate also at intermediate $r$.

The unrestricted question on complex AME tensors remains open here. The main technique is to charge part of the degree of a maximal minor to the movement of the generic kernel, leaving less degree for exceptional fibers. For scalar choices this leaves a budget for the *sum* of exceptional nullities above the generic value. We apply this on a grid in odd characteristic, and twice over truncated polynomial algebras in characteristic two.

\newpage

## 2. Overlap as a nullity problem

Use the direct sum $V=\bigoplus_{i=0}^4 V_i$ of the five label spaces $V_i=\mathbb F_p^{2k}$ with their nondegenerate alternating Pauli commutator forms $\omega_i$ (shift versus clock coordinates). The stabilizer labels form a Lagrangian $L$ in $V$: commutation gives isotropy and the pure stabilizer has $p^{5k}$ elements. Each two-party projection of $L$ is onto. Indeed maximal mixing rules out a nonzero stabilizer supported there by taking its expectation. A proper projection would have a nonzero symplectic annihilator there, giving just such a label in $L^\perp=L$. Any three-party projection is consequently injective. Thus $X_{ij}$ has dimension $k$ for $i\ne j$, and any two of $X_{fa},X_{fb},X_{fc}$ intersect trivially, proving the range of $r$.

For two pure stabilizers on $m$ prime-dimensional systems with intersection of label spaces of dimension $K$, their squared overlap is at most $p^{-m+K}$. Indeed a state projector is the average of its stabilizer group (a projection of trace one). In the trace of the product, only opposite labels contribute and the modulus of each surviving trace is $p^m$. This argument includes arbitrary stabilizer phases.

Use $m=5kN$. The intersection in our problem is the space of $x,y$ with values in $L$ at every site and

$$
                 P_i y=\tau_i P_i x,\qquad
 \tau_i h(v)=h(v+e_i).
$$

Here $y$ is forced by $x$; it takes values in $L$ exactly when it is orthogonal to $L$ at each site. Consequently $K$ is the nullity of the matrix on $L$-valued fields

$$
 F(\tau)=\sum_{i=0}^4 A_i\tau_i,\qquad
 A_i=P_i^*\omega_i P_i,\qquad \sum_i A_i=0. \tag{2}
$$

The star denotes algebraic transpose; $A_i:L\to L^*$ is alternating, of rank $2k$ and kernel $\ker P_i$. These statements use surjectivity of $P_i$. Nullities do not change under extension to an algebraic closure. Our target is

$$
           K-kN\le (4n^2-2\delta)k. \tag{3}
$$

At $n=2$ the bound holds without the stabilizer assumption [1, §§4–5]. For a short check the contraction graph is the five-cube: its vertices are site plus color in $\mathbb F_2^5$, and the five steps $(e_i,1)$ form a basis. Order by Hamming weight in that basis. A vertex at weight $j$ has $j$ earlier neighbors and acts from those incident legs to the rest with norm $d^{-\min(j,5-j)/2}$ by maximal mixing. The maps, tensored with identities on untouched legs, compose to the contraction. Summing $\binom 5j\min(j,5-j)$ gives 50 and hence exponent 25. We use this directly at $n=2$ without needing (3) there.

\newpage

## 3. A degree budget for an alternating pencil

Work over an algebraically closed field of any characteristic. Let $F(t)=A+tB$ be an alternating pencil of size $m$. Write $g$ for its generic nullity (the minimum over scalars), $c=\dim(\ker A\cap\ker B)$ and $b=\operatorname{rank} B$. For a finite set $T$ of scalars and positive integers $h_z$, denote by $K_z$ the nullity over the ground field of $F(z+u)$ acting modulo $u^{h_z}$.

**Lemma.**
$$
              \sum_{z\in T}(K_z-h_z g)\le b-2(g-c). \tag{4}
$$

**Proof.** Put $s=m-g$. Choose distinct $\alpha,\beta$ outside $T$ of rank $s$ for the pencil. Such choices exist by a nonzero maximal minor. The two kernels intersect exactly in the common kernel. Choose a complement $D$ to that intersection inside $\ker F(\alpha)$, of dimension $g-c$. It misses $\ker F(\beta)$, so extend $D$ to a complement $W$ of $\ker F(\beta)$ in the entire space.

Restrict the form to $W$ in both slots. Its determinant $f(t)$ is nonzero at $\beta$, because the radical there has been removed. Its degree is at most $b$ by multilinearity in columns. At $\alpha$ the restriction vanishes on $D$ in either slot. In fact $B$ vanishes on $\ker F(\alpha)\times\ker F(\alpha)$. To see this, use a complementary nonsingular block for $F(\alpha)$ and the radical as the second block. Over the rational function field the Schur complement is identically zero by maximal rank. At $\alpha$ both off-diagonal blocks vanish; the linear coefficient in the Schur complement is therefore the radical block of $B$. This also handles characteristic two.

In a basis of $W$ beginning with $D$, each of its first $g-c$ rows and columns now contributes a factor $t-\alpha$, since the common corner vanishes identically. Hence

$$
                   \operatorname{ord}_{\alpha} f\ge 2(g-c).
$$

At each $z$, the rank of the full map on truncated vectors is at least that of the restriction. The restricted nullity is at most $\operatorname{ord}_z f$: over formal series in $u$ pivot on an entry of least valuation, clear its row and column by invertible operations and continue. The diagonal entries, up to units, are powers $u^{e_j}$ with sum of exponents $\operatorname{ord}_z f$. Modulo $u^{h_z}$ their total nullity is $\sum_j\min(e_j,h_z)$. Restoring the $m-s$ omitted dimensions per layer costs at most $h_zg$ in nullity. Summing over $T$ proves (4). For a zero pencil the assertion is immediate. $\square$

For simple evaluations $h_z=1$, each excess is nonnegative. We will also apply the lemma with just $z=0$ and $h_0=n$.

\newpage

## 4. When the shifts diagonalize

If $p\nmid n$, over the algebraic closure the cyclic shifts have a joint eigenbasis indexed by $z_0=1$ and four independent $n$th roots $z_i$. Indeed each cyclic shift has the $n$ distinct roots as eigenvalues in the regular representation. Sum the nullities of $\sum_i z_i A_i$ on this grid. Equivalently count dimensions of pairs in $L$ with
$$
                         P_i y=z_i P_i x .
$$
One may transform all $z_i$ by the same fractional linear change by applying an invertible scalar two-by-two change to $(x,y)$. At infinity the condition becomes $P_i x=0$. This is a coordinate change in one fiber, not a claim of grid invariance.

**Repeated labels.** If exactly two equal labels occur at some value, send that value to infinity. There are at most $k$ dimensions for $x$ and $y$ is determined by its remaining three components. For exactly three equal labels, subtract that value in the pencil: two nonzero terms remain and the rank is $4k$ by surjectivity onto the two parties. Four equal gives nullity $3k$ and five equal gives $5k$. The last two cases have total excess over $k$ of $(10n-6)k$: there are $5(n-1)$ points with exactly four equal, and one constant point.

**Distinct labels.** Fix distinct $z_0,z_1,z_2$ and a fourth distinct value $z_3$. Vary $z_4$ in (4). Generic nullity is at most $k$ by repeating $z_0$. For $n\ge 8$ take as $T$ only the $n-4$ remaining choices. The sum of their **signed** excesses over $k$ is at most
$$
 (n-4)(g-k)+2k-2(g-c)=2c-(n-6)(k-g)\le 2c. \tag{5}
$$
It is essential here to keep the negative contributions when $g<k$. For $n=2,4$ there are no five distinct labels.

To sum $c$ over $z_3$, observe that the common kernel consists exactly of pairs with $P_4x=P_4 y=0$ satisfying the other four conditions. Indeed $A_4x=0$ forces $P_4x=0$, and the other part of the pencil places the prescribed tuple with zero fourth component in $L$. Send the first three labels to $\infty,0,1$ by a fixed change. Now $x\in X_{04}$, $y\in X_{14}$, $P_2x=P_2y$ and $P_3y=\lambda P_3x$, with distinct $\lambda$ across the choices of $z_3$.

These spaces of $x$ are in direct sum. In any vanishing sum of such $x$'s, the corresponding $y$'s sum to zero by injectivity of $P_2$ on $X_{14}$. The $\lambda$-weighted sum of the $x$'s is then zero by injectivity of $P_3$ on $X_{04}$. Iteration and Vandermonde inversion prove the assertion. Hence $\sum c\le k$. Accounting for the $(n-1)(n-2)$ choices of $z_1,z_2$ gives
$$
 K-kN\le (10n-6+2(n-1)(n-2))k=(2n^2+4n-2)k.
$$
This proves the odd-prime assertion for all dyadic indices.

\newpage

## 5. The first binary pencil

Let $p=2$ and $n$ be dyadic. Relabel the five parties so the minimum in $r$ uses $f=4$ and $a,b,c=0,1,2$. This is allowed in (2): subtract the translation for any new reference and divide by that invertible translation. The four new difference steps form a basis of the torus since changing the origin of a simplex from $0$ to $e_i$ is an invertible integral basis change.

Write $R_j=\mathbb F[u_1,\ldots,u_j]/(u_1^n,\ldots,u_j^n)$ over the algebraic closure. The site space identifies with $R_4$, with $u_i=\tau_i+1$, since the shifts act regularly and $(\tau_i+1)^n=0$. After subtracting the identity multiple in (2), the matrix is $\sum_{i=1}^4 u_i A_i$. To treat the last variable as a scalar parameter we pair the first three variables by the coefficient of $\prod_{i=1}^3 u_i^{n-1}$ in a product. This pairing is nonsingular by complementary monomials, and makes multiplication self-adjoint. The matrix coefficients after pairing are alternating: each alternating form with a symmetric scalar multiplier pairing is alternating, including in characteristic two. We do the same for fewer variables.

Set $S=\ker P_4$, $X_i=X_{4i}$ for $0\le i\le3$. Thus $\dim S=3k$, $\dim X_i=k$, and $P_i:S\to V_i$ is onto with kernel $X_i$. Denote the restrictions of $A_i$ to $S$ in both slots by $G_i$; they have rank $2k$, radical $X_i$, and sum to zero.

For the pencil $\sum_{i=1}^3 u_i A_i+tA_4$ on $L\otimes R_3$, write $g,c$ for its generic and common nullities. The leading coefficient has rank $2kn^3$. By (4),
$$
 K\le(n-2)g+2kn^3+2c . \tag{6}
$$

**Generic nullity.** We claim that $g$ is exactly the nullity of $\sum_{i=1}^3 u_i G_i$ on $S\otimes R_3$. For $t\ne0$ use the pair equations with labels $0,u_1,u_2,u_3,t$ and change variables to $x'=x-y/t,\ y'=y$. Then $x'$ lies in $S\otimes R_3$, the first four components of $y'$ are prescribed by labels $0,u_i/(1-u_i/t)$, and the last is unconstrained. A completion is unique by injectivity on four parties. It exists precisely when the first four components are orthogonal to the projection of $S$: the projection of $L$ on these parties is contained in that annihilator and both have dimension $5k$ before scalar extension. All constant maps extend coefficientwise. Thus the condition is the stated restricted pencil, after substitutions $u_i\mapsto u_i/(1-u_i/t)$ which are ring automorphisms, with inverse using the opposite sign. This proves the claim.

\newpage

## 6. A second pencil controls $g$

We may permute the four remaining labels **for this calculation alone**. Indeed $\sum_{i=0}^3G_i=0$, so we can subtract any label and take the other three differences as new variables. This invertible linear change preserves the ideal generated by the $n$th powers by Frobenius.

Project $X_0,X_1,X_3$ by $P_2$ into $V_2$, giving three $k$-planes $U_0,U_1,U_3$ by pairwise disjointness of the $X_i$. The dimension of $U_0+U_1$ is $2k-r$ by the definition of $r$ and the kernel $X_2$. The map $V_2\to U_3^*$ given by $\omega_2$ has kernel of dimension $k$. Its rank on $U_0+U_1$ is therefore at least $k-r$. After possibly exchanging labels 0 and 1 we have
$$
 e=\operatorname{rank}\big(G_2|_{X_1\times X_3}\big)\ \ge\ (k-r)/2. \tag{7}
$$

Consider $u_1G_1+u_2G_2+tG_3$ over $R_2$, with generic nullity $g'$ and common nullity $c'$. The leading coefficient has rank $2kn^2$, hence $g'\le kn^2$ by a leading minor. We show
$$
                      c'\le k+(n-1)(k-e).
$$

Indeed a common kernel vector lies in $X_3\otimes R_2$. Put $B_i=G_i|_{X_3}:X_3\to S^*$ for $i=1,2$, restricting only the argument. Both maps are injective. Their images intersect in dimension at most $k-e$, since the first annihilates $X_1$ and the second restricts to rank $e$ there.

Write the vector as $\sum_{a,b=0}^{n-1} v_{ab}u_1^a u_2^b$. The equation
$$
               B_1 v_{a-1,b}=B_2 v_{a,b-1}
               \qquad(0\le a,b<n)
$$
uses zeros at negative indices. Adjacent coefficients on a diagonal of fixed total degree determine each other by injectivity. Below degree $n-1$ one endpoint is forced zero (take $b=0$), so the whole diagonal vanishes. Degrees $n-1$ through $2n-3$ have at least two entries, so each costs at most the intersection dimension. The single coefficient of degree $2n-2$ costs $k$. This proves the estimate.

Apply (4) a second time with truncation $n$, then substitute the bounds:
$$
 \begin{aligned}
 g&\le(n-2)g'+2kn^2+2c'\\
  &\le kn^3+2kn-2(n-1)e .
 \end{aligned} \tag{8}
$$

\newpage

## 7. Controlling the common nullity $c$

Return to the labels of §5. A common kernel vector corresponds precisely to $x,y\in S\otimes R_3$ satisfying
$$
             y\in X_0\otimes R_3,\qquad
             u_i x-y\in X_i\otimes R_3\quad(i=1,2,3). \tag{9}
$$
Indeed $A_4x=0$ says $P_4x=0$, and the constant part of the pencil imposes membership of the tuple with fourth component zero in $L$. As before $y$ is unique.

**Base layer.** Let $W$ be the space of $x\in S\otimes R_2$ for which a $y\in X_0\otimes R_2$ exists using just $i=1,2$. Each of those equations determines $y$ uniquely because $X_i\cap X_0=0$. Write $\bar X_i$ for the image in $S/X_0$. The projection $\bar x$ must have $u_i\bar x$ in $\bar X_i\otimes R_2$. At positions with both exponents below $n-1$ this costs at most $r$ dimensions per coefficient, since $\dim(\bar X_1\cap\bar X_2)=r$. On the last row or column except the corner it costs $k$, and at the corner $2k$. In the kernel of this projection $x$ is $X_0$-valued and $u_1x=u_2x=y$. Multiplication by $u_1-u_2$ on $R_2$ has nullity $n$ by the dimension of the quotient setting $u_1=u_2$. Thus
$$
                      \dim W\le 3nk+(n-1)^2r. \tag{10}
$$

**Kernel of the third projection.** Let $W_3=W\cap(X_3\otimes R_2)$. For $i=1,2$ put $D_i=X_3\cap(X_0+X_i)$ and let $H_i:D_i\to X_0$ be projection along $X_i$. This is injective. Writing $x=\sum v_{ab}u_1^a u_2^b$ in $W_3$, the two expressions for $y$ require
$$
 H_1 v_{a-1,b}=H_2 v_{a,b-1}\quad(0\le a,b<n).
$$
Use zero at a negative index. Each input appearing here belongs to the indicated domain by (9) for the first two directions. Again the diagonals below degree $n-1$ vanish, and any entry determines its whole diagonal. In degrees $n-1,\ldots,2n-4$ there is an entry with both exponents below $n-1$, hence in $D_1\cap D_2$. This intersection injects into $\bar X_1\cap\bar X_2$ since $X_3\cap X_0=0$. The last two degrees each cost at most $k$, so $\dim W_3\le 2k+(n-2)r$.

**Stacking.** Expand $x,y$ in $u_3$ with coefficients $x_j,y_j$ in the first two variables. Each $x_j$ is in $W$ and determines $y_j$. Starting with $x_{n-1}$ and proceeding downwards, $x_{j-1}$ is prescribed modulo $X_3\otimes R_2$ by $y_j$ for $j\ge1$. Ignoring the final condition on $y_0$ can only enlarge the count. Therefore
$$
 c\le\dim W+(n-1)\dim W_3
 \le (5n-2)k+(n-1)(2n-3)r .                                  \tag{11}
$$

\newpage

## 8. Binary conclusion and the exceptional endpoint

Combining (6), (8) and (11) gives
$$
 K-kN\le (2n^2+6n-4)k+2(n-1)(2n-3)r-2(n-1)(n-2)e ,\qquad
 e\ge\lceil(k-r)/2\rceil.                                    \tag{12}
$$
For $r\le k/2$, use $r\le k/2,\ e\ge k/4$. The result is at most $(7n^2+5n-4)k/2$. Its difference below the target (3) is at least
$$
                  ((n-1)(n-4)/2-2\delta)k\ge0
$$
at every dyadic $n\ge4$. For instance $n=8$ gives exponent at least 8071 in this range. For $r=0$ even dropping the last saving in (12) gives exponent 8106 at eight.

**The case $r=k$.** The minimum being $k$ means that *every* triple with a fixed omitted party $i$ spans only $2k$ dimensions. Any two of the four $X_{ij}$ already span that much. Their common span $H_i$ thus has dimension $2k$. Moreover $H_i\cap H_j=X_{ij}$: inclusion one way is immediate and the reverse uses $H_i\subset\ker P_i$. Consequently $H=H_0+H_1$ has dimension $3k$ and contains every $H_i$, since $X_{i0}+X_{i1}=H_i$ for $i\ne0,1$. The kernel of $P_i$ on $H$ is exactly $H_i$: it contains $H_i$ and cannot be larger because $P_i$ is injective on $X_{jl}$ for distinct $i,j,l$. Thus $W_i=P_i H$ has dimension $k$.

Regard $H$ as a code on five $W_i$. Every three-symbol projection is bijective by three-party injectivity. The quotient code $D$, the image of $L$ in $\bigoplus_i V_i/W_i$, has dimension at most $2k$ and projects onto every pair. Hence it has dimension $2k$ with every pair projection bijective and the kernel of the quotient map on $L$ equals $H$.

For a code $C$, let $b(C)$ denote the dimension of its sitewise power intersected with its legwise translate. Projection onto $D$ gives $K\le b(H)+b(D)$: the kernel is the intersection for $H$, since the letterwise quotient commutes with the shifts. With ordinary dual alphabets, $H^\circ$ has dimension $2k$ and bijective pair projections (no dual word supported on three sites). Taking annihilators of the sum of the two copies gives
$$
                 b(H)=kN+b(H^\circ).
$$

Both $D$ and $H^\circ$ are additive arrays covered by [Titov, Theorem 1][T]. Indeed use the first two symbols as inputs; both coefficient maps of every other symbol are invertible by pair bijectivity, and after output relabeling the three slopes have invertible differences. For the equal positive superposition on either code the contraction is exactly $2^{b(C)-2kN}$, so [2] gives $b(C)\le k(2n^2-\delta)$. This proves (3) at the endpoint. We need no splitting of the original stabilizer state as an independent tensor product. $\square$

\newpage

## 9. Comparison and reproducibility

The field example in [1] attains (1) throughout and the direct order argument there already covers $n=2,4$ without a stabilizer assumption. [2] covers arbitrary phases on additive supports with pair bijectivity, and gives an unrestricted order bound with exponent $2n^4-3n^2+4n-3$. The whole-sheet obstruction in [2] and [our review][R] concerns a particular method. Here [2] is used for the endpoint $r=k$. The other bounds come from the full stabilizer label space, without seeking a minimal-support local basis. The problem and stabilizer context are discussed in [3,4]. We use the absolute overlap, not an assumption on the sign of a finite-field sum.

At index eight our odd-prime exponent is 8113 and the uniform binary exponent when $r\le k/2$ is 8071, compared to the target 8065 and the whole-sheet exponent 8029. There is **no** claim of these improvements for all perfect tensors. In particular the binary example saturating 8065 has $r=k$, not $r=0$. The intermediate binary range $k/2<r<k$ is not settled in general, nor are arbitrary nonstabilizer tensors.

**Companion tests.** The proof uses no numerical certificates. The README gives commands and scope. For the five-qubit cycle, direct translation and the homogeneous calculation agree at 2, 4 and 8. At eight the excess $K-kN$ is 74, so the absolute value is zero or $2^{-8155}$ (nonzero stabilizer overlaps have no phase cancellation in the projector sum since the phase ratio is then a trivial character). For the binary field example the excess is 508 at eight, exactly $254k$. A four-qubit-per-party product tests the $r=k/2$ boundary. Over $\mathbb F_{17}$ an additive example gives a positive signed distinct-label excess of 8 at index eight; a larger graph gives a negative one. Both direct translation and diagonalization are checked at small indices. The additional controls compare two elimination methods and include moving radicals with exceptional ranks.

**References**

1. X. Zhang and Z. Cui, [Five-party perfect tensors at dyadic replica indices](https://github.com/DelicateNorman/dyadic-perfect-tensors/blob/f39ce2b9912f7ddd835384e3baa3f63ffddd88cb/proof.md), §§2–5, [proposal #3053][Q].
2. D. Titov, [Dyadic five-party contractions with matrix slopes and a sheet bound for arbitrary perfect tensors][T], [#3283](https://github.com/OpenRSI-Foundation/physics-commons/issues/3283), especially Theorem 1 and §§2–4.
3. H. A. Camargo, N. Iizuka and M. Nishida, [Collapse of Genuine Multi-Entropy in Gaussian States](https://arxiv.org/abs/2612.15680v1), contraction convention and §9.
4. B. Czech, Y. Feng, J. Harper, X.-X. Ju and Y. Zhao, [Rényi Multi-entropy for Stabilizer States: A Finite Field Gauss Sum Problem](https://arxiv.org/abs/2610.26814v1), §2, §5 and Appendix A.

OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, proof, programming, checks and writing. Both contributors supplied supervision and computing resources equally.

[Q]: https://github.com/OpenRSI-Foundation/physics-commons/issues/3053
[T]: https://github.com/DTitovAI/physics-commons-research/blob/9fd219bc593a99cb9c1d23a650a22aeea78cf78f/pc-90331-dyadic-sheets/proof.md
[R]: https://github.com/OpenRSI-Foundation/physics-commons/issues/3323
