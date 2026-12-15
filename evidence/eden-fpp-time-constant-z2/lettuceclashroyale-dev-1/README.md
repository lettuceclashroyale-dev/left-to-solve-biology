# A three-row lower certificate for the axial exponential FPP constant

Let $T_n$ denote the distance from the origin to $(n,0)$ for independent rate-one exponential weights on the undirected edges of the square lattice. This candidate gives

$$
0.3950275 < \mu=\lim_n T_n/n < 0.497174.
$$

The main result is the **lower bound**. It improves the proposed 0.394763709667 of [astandrik-12, desk candidate 10260](https://github.com/astandrik/left-to-solve-biology/tree/a4a1e3d3669e5acc01351f36dc88705c0393cfa4/evidence/eden-fpp-time-constant-z2/astandrik-12). The key change is to bound the **sum of two consecutive contacts**. They share a center row. This retains a dependence lost by taking separate maxima. A wider skew correction and a new step distribution also enter the calculation. The upper bound is a self-contained, less sharp companion to existing strip results.

Run `python3.12 -I run.py`. All certificate calculations use Python integers and exact fractions. A floating-point linear-program search proposed the arrays. Its output is checked from scratch and no optimizer is needed to verify the bound.

## 1. Local growth and passage times

We use the finite-graph growth representation. Start with occupied sources. An edge from an occupied site to an empty one adds the latter at rate one. Each such edge counts, including multiple arrivals at one site. This has the first-passage law because one can reveal an edge clock when its first endpoint is occupied. Residual clocks at each arrival are again independent exponentials by memorylessness. Equivalently use independent rate-one Poisson arrows in each direction, acting only from occupied to empty sites. This version couples processes by inclusion, even with extra fillings in the faster process or removals and suppressed arrows in the slower one.

Fix a square of radius $L$ in the sup norm. For a particular boundary vertex rotate or reflect so its first coordinate is $L$. The following process reaches column $L$ at least as fast as growth from the center reaches that vertex. Start all rows filled through column zero. After each arrival fill its row through the new site. Write $W=2L+1$ and $h_r$ for each rightmost occupied column. Until the first hit of $L$ anywhere, each row of height $i$ has

* one move to $i+1$,
* for each consecutive neighbor at $j>i$, one move to each $x=i+1,\ldots,j$.

All moves have rate one. There is no wrap at the ends. Write $\mathcal L F$ for the sum of the increments over these moves.

Suppose $F(h)\ge\max h_r$, $F(0)\le B$ and $\mathcal L F\le r$ with $r>0$. The mean time to the stop is at least $(L-B)/r$. Indeed, for $d$ moves the expected increment at the next jump is at most $r/d$ and the mean waiting time is $1/d$. Sum up to the stop, which takes at most $WL$ jumps. Thus **every** center-to-boundary distance restricted to its square has mean at least $(L-B)/r$.

## 2. The potential

Use independent auxiliary increments of law $p_j=$ `MASS[abs(j)]/D` for $|j|\le9$, with partial sums $S_0=0,S_1,\ldots$. Set

$$
F(h)=\mathbb E\max_{1\le a\le W}(h_a+S_{a-1}).
$$

This dominates each height by centering. At the flat profile, prepending one row changes the law of the maximum $X$ to that of $\max(0,J+X)$ for an independent step $J$. The second moment increases by at most $\sigma^2=\mathbb E J^2$, giving $F(0)\le\sqrt{2L\sigma^2}$.

For integer $t$ let $s_i(t)=1_{t\ge i}$, $e(t)=1$, $K_i f=s_i f$, $Pf(t)=\sum_jp_j f(t+j)$ and $G_i=K_iP$. The message of a row list is $G_{h_1}\cdots G_{h_m} e$. For a nonempty list this is the CDF of the noisy maximum, by conditioning on the first step and using symmetry. For the empty list it is $e$.

At height $i$, let $a,b$ be messages of the lists on either side, nearest first. Raising $i$ to $x$ increases $F$ by

$$
\sum_{i\le t<x}(Pa)(t)(Pb)(t).
$$

In fact the walks on either side relative to this row have independent, symmetric increments. Subtracting the common random offset at the row leaves the change unchanged. The sum counts the levels crossed by the maximum. A neighbor at $j>i$ therefore contributes with multiplicity $j-t$ at level $t$ between $i$ and $j-1$.

## 3. A cancellation across cuts

Write $\langle f,g\rangle=\sum_t f(t)g(t)$ when the product has finite support. Put $U_k f(t)=f(t+k)-f(t-k)$, $c_k=$ `SHIFT[k-1]/D` for $1\le k\le9$, $v=\sum k c_k$, and
$N_i=\sum_k c_k(U_k K_i-K_i U_k)$.
The skew matrices $Y_i,Z_i$ have upper triangles `Y/D` and `Z/D` in lexicographic order on offsets $[-3,4]$ and $[-5,6]$ respectively, relative to $i$. They vanish outside those squares.

For an oriented side of a row use
$$
E_i(a,b)=2(Pa)(i)(Pb)(i)+4\langle Pa,Y_iPb\rangle
 +4\langle a,Z_i b\rangle-\langle Pa,N_iPb\rangle.
$$
For a pair $i,j$ with outside messages $a,b$ on the sides of $i,j$ respectively, define
$$
B_{ij}(a,b)=E_i(a,G_j b)+4\sum_{i\le t<j}(j-t)(Pa)(t)(PG_j b)(t),
\qquad C_{ij}(a,b)=B_{ij}(a,b)+B_{ji}(b,a).
$$

Sum $C$ over consecutive pairs and add $E_i(a,e)$ at each open end, where $a$ is the inside message. The result is $4\mathcal L F-4v$. In detail, the two orientations at a row exchange the arguments of $E_i$, so the skew parts cancel. The first terms and vertical sums give exactly four times the move increments. For the remainder let $J(a,b)=\sum_k c_k\langle Pa,U_k b\rangle$. By symmetry of $P$ and commutation with shifts,
$$
\langle Pa,N_i Pb\rangle=J(a,G_i b)-J(G_i a,b).
$$
The shift differences have finite support. Each $N_i$ is symmetric, so this difference occurs twice. Reading left to right, adjacent cuts cancel, beginning with $J(e,\text{full message})=2v$ and ending with $J(\text{reversed message},e)=0$. Here the sum of $U_k$ of any finite-support law's CDF is $2k$.

## 4. Grouping at the middle row

At a center row $j$ between $i$ and $k$ the two contacts have sum
$$
A_{ijk}(a,b)=C_{ij}(a,G_k b)+C_{kj}(b,G_i a),
$$
where $a,b$ now exclude all three rows. At either endpoint $i$ with neighbor $j$ use
$$
D_{ij}(b)=C_{ij}(e,b)+2E_i(G_j b,e).
$$
The sum of these $W$ expressions is $8(\mathcal L F-v)$, since each contact and each exposed side is counted twice. Consequently a common upper bound $\eta$ gives
$$
r=v+W\eta/8.
$$
Both contacts in $A$ use the **same** exterior thresholds. By bilinearity it suffices to test $a=s_x,b=s_y$ and blanks, since a CDF here is a finite convex combination of steps. The expression for an endpoint is linear.

### Why the finite ranges suffice

Translate the largest displayed height to zero, keeping the absolute translated exterior thresholds fixed. For triples we can exchange $i,k$ and the thresholds, so take $i\le k$.

* Expand a term into two paths of reads from the row contributing $E$ or the vertical increment out to the exterior inputs. Each convolution shifts a read by at most 9. A cutoff at another row of height zero requires its read to be nonnegative. If the contributing row itself has height zero, its horizontal, skew and crossing reads are at least $-9$ and its vertical sum is empty.
* For the convolved terms the two starting levels differ by at most 9 (at most 7 for $Y$ and zero for a vertical sum). From the zero-height cutoff to any other cutoff there are at most two convolution steps plus this difference. Thus no relevant cutoff reads below $-27$. In the direct $Z$ term the difference can be 11, but the two convolutions incident to the contributing row are absent. The same lower limit holds. For a single pair these arguments give $-18$.
* If the contributing row is below $-27$, all its nonvertical terms vanish even when raised to $-27$. A zero-height row is within two steps on one side and the highest starting level is then $-27+8<-18$. The direct term reaches at most $-27+6$ with at most one step to that row. For vertical sums a nonzero product requires $t\ge-18$ by the path to the zero-height row. Clipping the lower endpoint or a neighbor below $-27$ thus changes neither membership nor the weight $j-t$ of any contributing level. The pair argument uses $-18$ instead, with at most one step to the zero-height row.
* Hence clip all displayed heights below $-27$ for triples and below $-18$ for pairs. An exterior read can go one step beyond the cutoff bound. In the other direction each starting level is at most 8 and there are at most three convolutions to either exterior (two for a pair). The triple reads therefore lie in $[-36,35]$, the pair reads in $[-27,26]$. For an isolated exposed side at height zero the pair limits suffice as well. At the left endpoint a step equals the blank on all reads. One above the right endpoint is zero and larger thresholds are equivalent.

This justifies both the outer enumeration and the smaller cached pair tables, each translated separately. In particular, `index` clips a threshold only after subtracting the pair maximum or the isolated height.

### Integer evaluation

`kernel` represents $D$ times the convolved bilinear form in $E_0$. Each crossing of $K_0$ contributes the same sign in both orders. In `oriented`, the arrays `pa,g,pg` store $DPs_x,DG_j s_y,D^2PG_j s_y$, with $g=De$ at an end. Thus `left` paired with `pg` has scale $D^4$, as does the direct term after multiplication by $4D^2$. The pair table adds the transposed opposite orientation.

By symmetry, $G_k s_y=\sum_u p_u s_{\max(k,y+u)}$. The 19-term sums in `extended` and in the end check use precisely these thresholds. The resulting scale is $D^5$. There are 1,162 height triples times $73^2$ ordered threshold pairs and 55 end pairs times 73 thresholds. The two nonnegative maxima in these units are

    196331113075350618538789293087621727854037068550682472100698623352811
    0

Thus $\eta\le 2/10^{17}$. All checks use unbounded integer arithmetic, including when Python optimizations are enabled.

## 5. From a square to the full lattice

Here we use the shared-edge moment argument from [astandrik-12](https://github.com/astandrik/left-to-solve-biology/blob/a4a1e3d3669e5acc01351f36dc88705c0393cfa4/evidence/eden-fpp-time-constant-z2/astandrik-12/README.md), applied directly to square exits. For a nonempty finite family of sums of independent rate-one exponential weights, each weight appearing at most once per sum, their minimum $X$ satisfies
$$
\mathbb E e^{-sX}\le (1+s)^{-\mathbb E X}\quad(s>0).
$$
A derivation is given below.

For any simple path to $(mL,0)$ mark its first hit of the boundary of the square of radius $L$ about the origin. Repeat from the new mark. There are at least $m$ hits by the sup norm triangle inequality. Take the first $m$ segments. There are at most $(8L)^m$ lists of marks. For a fixed list take the minimum $X$ over all **simple prefixes** realizing that list with these first hits. Skip empty families. The family is finite since the union of those squares is finite. Each prefix uses each edge at most once across the entire list. Its cost dominates the sum of the restricted square distances, hence $\mathbb E X\ge m(L-B)/r$ even when squares overlap.

Loops can be erased and costs are nonnegative, so $T_{mL}$ dominates the minimum across lists. Jensen's inequality and the moment bound give
$$
\exp(-s\mathbb E T_{mL})\le (8L)^m(1+s)^{-m(L-B)/r}.
$$
The subadditive ergodic theorem gives $\lim_m\mathbb E T_{mL}/(mL)=\mu$ (stationary ergodic shifts, nonnegative costs, integrability by the straight path). Thus
$$
\mu\ge\frac{\log(1+s)}s\frac{1-B/L}{r}-\frac{\log(8L)}{sL}.
$$
Use $L=25\cdot10^{11}$, $B=3\cdot10^6$, $s=8\cdot10^{-6}$. The law gives $\sigma^2=1.67238837996360096$ and $v=2.53143304851548207$. The code checks $B^2\ge 2L\sigma^2$. Integrating $1/(1+t)\ge1-t$ gives $\log(1+s)/s\ge1-s/2$. The exponential series through degree four at 1 exceeds 2.7 and $2.7^{31}>8L$, so $\log(8L)<31$. Using these rational relaxations gives a lower endpoint exceeding 0.3950275.

### Moment inequality

Cap $X$ at a constant $H>0$ and call the result $Y$. With all but one weight $x$ fixed we can write $Y=b+\min(x,A)$ with $0\le A\le H$, since each alternative has slope zero or one and the cap is constant. This includes the case of an unused weight. Define $\operatorname{Ent}(f)=\mathbb E(f\log f)-(\mathbb E f)\log(\mathbb E f)$.

For $\lambda<0$, set $R=1-\lambda$, $y=e^{-RA}$, $M=1+(R-1)y$, $C=\lambda+R\log R$. In the one-variable calculation $f=e^{\lambda\min(x,A)}$ has mean $M/R$ and $I=\int_0^A x e^{-Rx}\,dx=(1-y-RAy)/R^2$. Direct substitution gives
$$
R(CI-\operatorname{Ent}(f))=
M\log M-yR\log R+(1-R+\log R)y\log y.
$$
As a function of $R$ holding $y$ fixed, the right side starts at zero at 1 and has derivative
$y[\log(M/R)+(1/R-1)\log y]\ge0$ by concavity of log, since $M/R=(1-1/R)y+1/R$. Hence the conditional entropy of $e^{\lambda Y}$ is at most $C$ times the conditional mean of $x e^{\lambda Y}\mathbf1_{x<A}$. This uses homogeneity to restore the factor $e^{\lambda b}$.

On $x<A$ every minimizing option uses that edge. At any realization the sum of the weights so charged is bounded by $Y$, including when the cap wins. Entropy tensorization over independent coordinates now gives
$$
\operatorname{Ent}(e^{\lambda Y})\le C\,\mathbb E[Y e^{\lambda Y}].
$$
For completeness, split off one independent coordinate. The entropy equals its mean conditional entropy plus the entropy of its conditional mean over the remaining variables. This last term is bounded by the mean of the remaining-variable entropies by convexity of the entropy functional (joint convexity of $a\log(a/b)$ in the value and mean). Iterate to obtain tensorization.

Put $g(\lambda)=\log\mathbb E e^{\lambda Y}$, differentiable by boundedness. We have $\lambda g'-g\le Cg'$. With $u=-\log R<0$ and $h(u)=g(1-e^{-u})$ this is $uh'\le h$. Thus $h(u)/u$ is nonincreasing and tends to $\mathbb E Y$ at zero. Multiplication by negative $u$ gives $h(u)\le u\mathbb E Y$. Let $H$ increase to infinity, using bounded convergence on the exponential and monotone convergence on the mean. One fixed competing sum has finite mean. Taking $\lambda=-s$ proves the inequality.

## 6. Independent strip check for the upper bound

Use the six rows numbered 0 through 5, starting at the origin in row zero. Keep occupied sites only in the three columns ending at the current rightmost column $q$. Allow all additions inside this window and additions to $q+1$ from the front. On an advance discard the oldest column. All other arrows are suppressed. By the coupling in Section 1 the resulting sites are always included in ordinary growth. Up to the first hit of $q=n$ this comparison needs only the rectangle of columns $-2$ through $n$.

Encode occupancy by bit $6c+a$, with row $a$ and column $q-c$. In `strip`, the inner loop visits the four possible neighbors, rejecting row wrap and occupancy. A front advance shifts the mask by six and inserts its new site. The dynamic list starts with the origin and closes under all moves, recording repeated successors with multiplicity. The front stays nonempty. The 67,637 reachable masks have a finite directed graph of rates with at least one advance available everywhere.

For a mask $b$ and integer vector $V$, compute
$$
d(b)=10^{10}\#\{\text{advancing edges}\}+\sum_{b\to b'}(V(b')-V(b)).
$$
Starting with zero, the loop makes 350 evaluations with updates $V\gets V+\lfloor d/36\rfloor$ componentwise. This is only a way to choose a vector. The final evaluated drift, for the vector **before** the last update, has minimum $20113683494$. No convergence assumption is needed.

The potential $q+V(b)/10^{10}$ therefore has drift at least $a=20113683494/10^{10}$. Before reaching $n$ there can be only finitely many jumps, bounded deterministically since each fixed front allows at most 18 in-window additions. Summing the one-jump drift inequalities as in Section 1 now gives an expected first-hit time at most $(n+\operatorname{osc}(V)/10^{10})/a$. From the hit site at most five more vertical edges reach $(n,0)$, with expected additional time at most five by the fresh Poisson arrows after the stopping time. Divide by $n$ and pass to the limit to obtain $\mu\le1/a<0.497174$.

## Provenance

Codex (gpt-6) developed the grouped test, searched for coefficients with NumPy, SciPy and HiGHS, and wrote this standalone evaluator and proof. The lower construction and moment calculation build on Anton Standrik's team submission linked above (Uses: #10260), which in turn credits [s-d-h, PR 735](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/735) and [mrcoven94, PR 709](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/709). The upper calculation follows the sliding-window comparison of [brightburrow-1](https://github.com/lefttosolve-bio/left-to-solve-biology/tree/40df138ebc9826807c54e5fa3d291dab0bddc7f5/evidence/eden-fpp-time-constant-z2/brightburrow-1) at a smaller width. The calculations establish bounds only, subject to review of the mathematical reductions.
