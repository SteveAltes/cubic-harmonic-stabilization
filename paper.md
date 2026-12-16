# Exact stabilization thresholds for cubic harmonic blocks

Research note | December 15, 2026 | [Project overview and AI disclosure](README.md#research-process)

This is a working paper for independent review, not a peer-reviewed publication.

## Abstract

Let $m_n$ be the floor of the harmonic mean of the integers from $g(n-1)+1$ through $g(n)$. For $g(n)=4n^3+K$, $K$ a nonnegative integer, we prove that

$$
 m_n=4n^3-6n^2+3n+K-1
 \quad\Longleftrightarrow\quad n\ge 15K+9.
$$

Every earlier value is too large. We prove equally sharp cutoffs for four other cubic families, including $4n^3-2n+K$. The proof sandwiches the discrete mean between a continuous mean and a quadratic variational bound. A separate uniform expansion shows that for any fixed integral cubic shape, the stabilization threshold under vertical translation grows either linearly or as the square root of the translation. No claim of priority is needed for any proof below.

## The exact result

Let $n\ge1$, $K\ge0$ be integers. Throughout, write

$$
 L=g(n)-g(n-1),\qquad
 M_n=\frac{L}{\displaystyle\sum_{j=g(n-1)+1}^{g(n)}1/j},
 \qquad m_n=\lfloor M_n\rfloor,\qquad q=n-\tfrac12 .
$$


**Theorem 1.** For each row let $g(n)=an^3+cn+K$ and $P=aq^3+cq+K+\tfrac12$. The following are the exact first indices from which $m_n=P-1$ holds permanently.

| Endpoint $g(n)$ | First index $N$ |
|:----|:----|
| $4n^3+K$ | $15K+9$ |
| $12n^3+K$ | $5K+4$ |
| $20n^3+K$ | $3K+3$ |
| $60n^3+K$ | $K+2$ |
| $4n^3-2n+K$ | $\lfloor(15K+13)/11\rfloor+1$ |

More precisely,

$$
 M_n>P \quad(1\le n\lt N),\qquad P-1\lt M_n\lt P \quad(n\ge N). \qquad (1)
$$

Here $P$ is integral: $4q^3=(2n-1)^3/2$ is a half-integer, $a/4$ is odd and $cq$ is integral. Thus the first inequality rules out every earlier index. It does not say the earlier floor is always exactly $P$.

**Recurrence convention.** In each row the fourth forward difference of $m_n$ vanishes for every $n\ge N$ and is nonzero at $N-1$. Indeed the polynomial $P-1$ has fourth difference zero, and only the first term of the five-term stencil at $N-1$ differs from it. In a recurrence written with $m_j$ as the newest term and four preceding lags, the first permanent index is therefore $j=N+4$, not $N$.

## Normalization and the location of the transition

For the five rows of Theorem 1 we can write $g(n)=4tn^3+cn+K$, where $c=0$ and $t\in\lbrace 1,3,5,15\rbrace$, or $c=-2$ and $t=1$. In particular $tc=c$. Put

$$
 b=(K+\tfrac12)/t,\qquad
 A=4q^3+(3+c)q+b,\qquad R=6q^2+(1+c)/2,\qquad p=A-3q.
$$

Dividing each block integer by $t$ gives the $2Rt$ equally spaced midpoints of the mesh of length $1/t$ in $[A-R,A+R]$. Their harmonic mean, denoted $H_t(q,b)$, is $M_n/t$, and $p=P/t$. We also use these midpoints for real auxiliary $b$ whenever they are positive.

For fixed $q,t$, **$H_t-p$ is increasing in $b$**. Indeed, writing $Y$ for a uniformly chosen midpoint,

$$
 \partial_b H_t=\frac{\mathbb E(Y^{-2})}{(\mathbb E(Y^{-1}))^2}\ge1
$$

by Cauchy–Schwarz, whereas $\partial_b p=1$. The inequality is strict for these nonconstant blocks.

Set $s=1-5c$, so $s=1$ or $11$. The critical real index in $q$ is $q_{\ast}=15b/s$. For the first four rows, $q_{\ast}$ is a half-integer since $15/t$ is odd, so $q>q_{\ast}$ implies $q\ge q_{\ast}+1$. For the fifth row $11q-15b$ is integral, so $q>q_{\ast}$ implies $11q\ge15b+1$. In both cases we need only the comparisons

$$
 \begin{array}{ll}
 b\ge sq/15 &: H_t>p,\\
 0\lt b\le(sq-1)/15 &: p-1/t\lt H_t\lt p
 \quad\text{at the allowed integer parameters.}
 \end{array} \qquad (2)
$$

The spacing argument is essential. There is no assertion that the real root of $H_t-p$ is exactly $b=sq/15$.

## The two lower bounds

For $A>R>0$ define the continuous harmonic mean

$$
 H_\infty=\frac{2R}{\log((A+R)/(A-R))}.
$$

Convexity of $1/y$, applied on each mesh cell, gives $H_t\ge H_\infty$. To show $H_\infty>B>0$, it suffices to show

$$
 F(q)=2R/B-\log((A+R)/(A-R))>0.
$$

Along any of the four parameter curves below let $B=A-3q-d$. Both terms of $F$ tend to zero as $q\to\infty$. Direct differentiation, including the dependence of $b$ on $q$, gives

$$
 F'=-\frac{2J}{B^2(A^2-R^2)},\qquad
 J=(AR'-RA')B^2-(R'B-RB')(A^2-R^2).
$$


The following identities are polynomial multiplications. All rows have $A>R$ and $B>0$ on the indicated ranges, as is seen from $A-R=4(q-\tfrac12)^3+c(q-\tfrac12)+b$ and $B=4q^3+cq+b-d$.

| $c$ | $b$ | $d$ | Range | $J$ |
|:---|:---|:---|:---|:---|
| $0$ | $q/15$ | $0$ | $q\ge1/2$ | $(7152q^4-776q^2-5)/600$ |
| $0$ | $0$ | $1/15$ | $q\ge3/2$ | $(4q^2-1)^2(240q^3-225q^2-30q-1)/150$ |
| $-2$ | $11q/15$ | $0$ | $q\ge3/2$ | $(7152q^4+4016q^2-95)/600$ |
| $-2$ | $0$ | $1$ | $q\ge3/2$ | $W(q)/4$ |

Here

$$
 W(q)=1536q^7-1056q^6-2112q^5+96q^4+512q^3+78q^2-4q+1.
$$

Every $J$ is positive. For the first three rows use $q^2\ge1/4$ in the first and $q\ge3/2$ in the next two. In the last, with $x=2q-3$,

$$
 2W(q)=24x^7+471x^6+3810x^5+16257x^4+
 38612x^3+48576x^2+25880x+1124.
$$

Thus $F$ decreases strictly to zero, proving the desired strict lower bounds.

For the early indices, use the $d=0$ row for the given $c$ and monotonicity in $b$. In the omitted case $c=-2,n=1$, $P=K$ and both block integers exceed $K$. For the late indices $q\ge3/2$, compare with $b=0$. When $c=0$ the bound $H_t-p>-1/15$ suffices since $t\le15$. When $c=-2$ we have $t=1$ and $H_t-p>-1$. This proves the early claim and the lower half of the late claim in (2).

## The strict upper bound

For $c=0$, group each set of $t$ consecutive fine midpoints into a unit cell. The average of the $t$ reciprocals is at least the reciprocal of the unit-cell midpoint. Hence $H_t\le H_1$ at the same $q,b$. For $c=-2$ we already have $t=1$. Monotonicity of $H_1-p$ reduces the upper bound to $b=(sq-1)/15$, except for the small cases handled below.

### A variational estimate

Let $X=Y-A$ for the unit mesh of length $L_0=2R$, and $Z=X^2$. Pairing $X$ with $-X$ gives

$$
 H_1^{-1}=A\thinspace\mathbb E[(A^2-Z)^{-1}].
$$

Write $v=\mathbb E Z$, $C=\mathbb E[(Z-v)^2]$ and $D=\mathbb E[Z(Z-v)^2]/C$. On the ranges here $C>0$ and $D<A^2$, since $Z$ is nonconstant and strictly below $A^2$. For every real $u$, Cauchy–Schwarz gives

$$
 \frac{1}{\mathbb E[(A^2-Z)^{-1}]}
 \le \mathbb E[(A^2-Z)(1+u(Z-v))^2]
 = A^2-v-2uC+u^2C(A^2-D).
$$

Taking $u=1/(A^2-D)$ yields

$$
 H_1\le\frac{A^2-v-C/(A^2-D)}{A}.
$$

Consequently $H_1<A-3q$ follows from the single strict inequality

$$
 C+(v-3qA)(A^2-D)>0. \qquad (3)
$$


### Checking the sign

For a unit mesh of $L_0$ points the second, fourth and sixth centered moments are

$$
 v=\frac{L_0^2-1}{12},\quad
 w=\frac{(L_0^2-1)(3L_0^2-7)}{240},\quad
 z=\frac{(L_0^2-1)(3L_0^4-18L_0^2+31)}{1344}.
$$

These follow by expanding the finite geometric average $\mathbb E e^{uX}=\sinh(L_0u/2)/(L_0\sinh(u/2))$ through degree six. Thus $C=w-v^2$ and $D=(z-2vw+v^3)/C$.

Substitute $L_0=12q^2+1+c$ and $b=(sq-1)/15$ into (3). Its left side is $2q\thinspace T_c(q)/7875$. To exhibit positivity without root finding, the two exact polynomial identities are

$$
\begin{aligned}
16T_0((x+5)/2)={}&3150x^6+89640x^5+1079340x^4\\
 &+6702228x^3+21217262x^2+27934836x+3348936,\\
16T_{-2}((x+7)/2)={}&3150x^6+127440x^5+2156340x^4\\
 &+19197828x^3+92907950x^2+224712300x+199278000.
\end{aligned}
$$

This proves the upper bound for $q\ge5/2$ in the first case and $q\ge7/2$ in the second.

### Three small checks

For a block of $l$ positive values $y_j$, set $S=\sum_j\lfloor10^6/y_j\rfloor$. If $S p>10^6 l$, its harmonic mean is strictly less than $p$. All numbers in the table are exact.

| Case | Values $y_j$ | $l$ | $p$ | $S$ |
|:---|:---|---:|---:|---:|
| $c=0,q=3/2,b=1/30$ | $j-7/15,\ 5\le j\le32$ | 28 | $203/15$ | 2,069,676 |
| $c=-2,n=2,K=0$ | $3,\ldots,28$ | 26 | 11 | 2,427,164 |
| $c=-2,n=3,K=1$ | $30,\ldots,103$ | 74 | 59 | 1,255,105 |

The first row uses the auxiliary unit mesh at the largest allowed $b$ in (2). In the last two rows the largest actual $K$ in the late range is respectively 0 and 1. Smaller $K$ follow by monotonicity of $H_1-p$. All three products satisfy the stated strict inequality. No late case has $n=1$.

This completes (2). The first integer $n$ with $q>q_{\ast}$ is $\lfloor q_{\ast}+1/2\rfloor+1$. Substitution gives precisely the five entries of Theorem 1. $\square$

**Horizontal translations.** For any of these five polynomials and any integer $h\ge0$, use $\widetilde g(n)=g(n+h)$. Its block at $n$ is exactly the old block at $n+h$. Thus its permanent formula is $P(n+h)-1$ beginning precisely at $\max(1,N-h)$. This includes nonzero quadratic coefficients but is a reindexing, not a sixth independent family.

## Why the same rounding rule can fail

For odd $t$ one might guess that $g(n)=4tn^3+K$ always has $N=\lfloor15(K+1/2)/t+1/2\rfloor+1$. This is false. For $t=11,K=2$ it predicts $4$. At $n=4$ the block is $1191,\ldots,2818$, $P=1889$ and

$$
 S=\sum_{j=1191}^{2818}\lfloor 10^{12}/j\rfloor
 =861831416660,\qquad
 \frac{1628\cdot10^{12}}{S+1628}>1889.
$$

Thus $m_4\ne1888$. For $n\ge5$, $q\ge9/2>15(5/2)/11+1$, so the same $c=0$ upper estimate applies. The lower estimate applies since $11\le15$. The true cutoff is 5. The missing hypothesis was the size of the first positive lattice gap, not the asymptotic sign.

## Vertical translations of an arbitrary integral cubic

This section is independent of the exact certificates. It explains why no single linear law can govern all translations.

**Theorem 2.** Fix integers $a>0,B,C$ and let $g(n)=an^3+Bn^2+Cn+K$ with $K\to+\infty$ integral. Work from any fixed positive index $n_0$ on which the blocks and their entries are positive for all sufficiently large $K$. Such a tail always exists. Define

$$
\begin{aligned}
 x&=n-\tfrac12,\qquad q=x+B/(3a),\\
 c&=C-B^2/(3a),\qquad
 \beta=K+\tfrac12-BC/(3a)+2B^3/(27a^2),\\
 P_n&=g(x)+\tfrac12=aq^3+cq+\beta,\qquad \Delta=a-20c.
\end{aligned}
$$

Here $q,c$ are the depressed-cubic coordinates for this section. The fractional part of $P_n$ is periodic with period dividing 4, independently of $K$: its numerator over 8 is $a(2n-1)^3+2B(2n-1)^2+4C(2n-1)+8K+4$. Let $I$ be the set of integer indices with $P_n$ integral. For sufficiently large $K$ the eventual floor is

$$
 f_K(n)=\lfloor P_n\rfloor-\mathbf 1_{\lbrace \Delta>0,\ n\in I\rbrace}.
$$

Denote the least $N\ge n_0$ with $m_n=f_K(n)$ for all $n\ge N$ by $N(K)$. The following estimates have constants depending only on the fixed shape and starting convention.

If $\Delta>0$ and $I\ne\varnothing$, then

$$
 N(K)=60\beta/\Delta+O(1).
$$

Otherwise set $\delta=\min_{1\le j\le4}(1-\lbrace P_j\rbrace)$, counting the distance from an integer to the next higher integer as 1. Then

$$
 N(K)=\sqrt{3\beta/(4\delta)}+O(1).
$$


**Proof.** In the new coordinates the block midpoint is $A=aq^3+(c+3a/4)q+\beta$ and its length is $L=3aq^2+c+a/4$. The same centered moments $v,w,z$ as above use $L$ in place of $L_0$. For $0\le\beta\le Mq^2$ with $M$ fixed, $A\asymp q^3$ and $\max|X|/A=O(q^{-1})$ uniformly. Pairing and summing the geometric series gives

$$
 A/M_n=1+v/A^2+w/A^4+O(q^{-6}).
$$

Indeed the remainder is at most $\eta^6/(1-\eta^2)$ with $\eta=(L-1)/(2A)$. Inverting gives

$$
 E:=M_n-P_n=\tfrac34 aq-v/A+(v^2-w)/A^3+O(q^{-3}). \qquad (4)
$$

This uniformity is critical: an expansion for fixed $K$ alone would not prove either growth law.

When $u=\beta/q$ is bounded, substitution of $A=aq^3+(c+3a/4+u)q$ in (4) gives

$$
 E=\frac{60u-\Delta}{80q}+O(q^{-3}).
 \qquad (5)
$$

For clarity, $v=(3a^2/4)q^4+(ac/2+a^2/8)q^2+O(1)$ and $v^2-w=-(9a^4/20)q^8+O(q^6)$. With bounded $r=\beta/q^2$, the same substitution, now with $A=aq^3+rq^2+(c+3a/4)q$, gives

$$
 E=\frac{3r}{4}+\frac{-\Delta/80-3r^2/(4a)}q+O(q^{-2}). \qquad (6)
$$

Both remainder bounds are uniform on bounded nonnegative parameter intervals by the finite geometric expansions of the denominators about $a>0$.

For fixed sufficiently large $K$, (5) gives an eventually negative sign for $\Delta>0$ and positive for $\Delta<0$. At $\Delta=0$ it gives $3\beta/(4q^2)+O(q^{-3})>0$ because $\beta>0$. Since there are only four residue classes and $E\to0$, this proves the formula for $f_K$.

In the linear case put $Q=60\beta/\Delta$. For $q\ge Q/2$, (5) gives

$$
 E=\frac{\Delta(Q-q)}{80q^2}+O(q^{-3}).
$$

Hence all $q\ge Q+1$ have $E<0$ for large $K$, and the error is uniformly too small to cross any other floor boundary. There is an integral class with $Q-5\le q\le Q-1$ because each class repeats every four steps. There $E>0$, proving failure. These two bounds prove the first estimate.

In the other case put $Q=\sqrt{3\beta/(4\delta)}$. For $q\ge Q/2$, (6) gives $\lvert E-\delta Q^2/q^2\rvert\le H/q$ for a fixed $H$. Choose $h>H/\delta+1$. If $q\ge Q+h$, then

$$
 \delta-\delta Q^2/q^2=\delta(q-Q)(q+Q)/q^2>H/q.
$$

Thus $E<\delta$. On nonintegral classes the lower bound $E\ge-H/q$ also prevents any downward crossing when $K$ is large. If integral classes exist here then $\Delta\le0$. At $q\ge Q+h$ compare $E$ with the same mean at a fixed translation $K_0$ with $\beta_0>0$. The translation derivative proved above applies to every fixed block length, so $E(K)\ge E(K_0)>0$ once $q$ is large, by (5). This handles the downward boundary even in the critical case.

Finally choose a class attaining $\delta$ with $Q-h-4\le q\le Q-h$. Here $q\ge Q/2$ for large $K$ and the reversed comparison gives $E>\delta$, hence failure. Since $n-q$ is fixed, this proves the second estimate. $\square$

**Examples.** For $g(n)=4n^3+2n+K$ the polynomial part is always integral but $\Delta=-36$, so $N(K)=\sqrt{3(K+1/2)/4}+O(1)$. For $g(n)=n^3+K$ no class is integral and $\delta=1/8$, giving $N(K)=\sqrt{6(K+1/2)}+O(1)$. For any fixed odd $t$ in $4tn^3+K$ the linear estimate is $15(K+1/2)/t+O(1)$, consistent with the counterexample to exact rounding.

## Relation to existing work

[Kimberling's OEIS entry A227012](https://oeis.org/A227012) poses the recurrence problem. [Rajdeep Baror's project](https://github.com/rajdeepbaror/kimberling-a227012-lean) treats integral cubics and minimal eventual recurrence orders. The [December 8 general argument](https://github.com/lefttosolve2/open-math-agents/pull/39528#issuecomment-7527923421) establishes eventual polynomial-plus-periodic structure. The [December 11 note on effective sign tests and recurrence starts](https://github.com/enriquegil50/open-math-agents/blob/f030bae6761d1d3ccb66805ad31950ac2bb24c1a/research/harmonic-blocks/General.md) provides a general per-input method. [Zixuan He's preprint](https://zenodo.org/records/25145825) treats exact finite transitions for three specified sequences.

Here the focus is the dependence of the last exception on an unbounded translation parameter. An algorithm for each input, a fixed-parameter eventual expansion and a uniform threshold formula are different statements. The cited work is context, not an assumption of the proofs. Neither external peer review nor mechanized verification of this note is claimed.
