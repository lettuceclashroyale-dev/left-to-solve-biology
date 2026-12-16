# Two bounds for axial first-passage percolation on the square lattice

Give each undirected nearest-neighbor edge an independent exponential passage time of mean one. Write $T_n$ for the minimum travel time from the origin to $(n,0)$. The proposed enclosure is
$$
0.400137598881 < \mu = \lim_n T_n/n < 0.409916939894 .
$$

Both endpoints use a potential whose drift can be tested on two adjacent rows and two exterior messages. For the lower bound, one hole is allowed behind each row leader. We enlarge the skew correction and change all nine shift weights of [PR 1077](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1077), whose lower claim is 0.4001336209. For the upper bound, we retain sites in a four-column window attached to each row. We reoptimize all eight shift weights together with skew transfers of label masses, starting from [PR 1014](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1014), whose upper endpoint is about 0.409959141. The two arguments are independent.

The improvement over the other recent submissions is on the **upper** side. [Anton Standrik, candidate 11505](https://github.com/astandrik/left-to-solve-biology/tree/54f1ba9968341030b13b621426ee3b92e71c61fb/evidence/eden-fpp-time-constant-z2/astandrik-13) gives a stronger lower bound of 0.400234239066, checked separately in desk note 11656. Our lower endpoint is included here so that the interval can be checked from this folder alone.

Run `python3.12 -I run.py`. Only the standard library is required. A floating-point search proposed the coefficients. The proof uses the integers listed here as exact data and verifies the inequalities from scratch.

## 1. A faster growth process on a square

Use the first-passage growth process on a finite graph. Each edge with exactly one occupied endpoint adds the other endpoint at rate one. One may reveal each independent exponential edge time when the first endpoint becomes occupied. Memorylessness gives independent exponential residual times after each event. Equivalently put independent rate-one Poisson arrows in each direction along each edge, acting when the source is occupied and the destination is empty. This representation couples growths by inclusion, even with extra fillings in the faster process or suppressed arrows and removals in the slower process.

Fix a square of integer radius $L$ in the sup norm. For a prescribed boundary vertex, orient the first coordinate so this vertex is in column $L$. Start the faster process with every column through zero occupied in all $W=2L+1$ rows. After each arrival fill all sites at least two columns behind the rightmost occupied site of its row. There is no wrap at the ends. Stop when any row reaches column $L$. This happens no later than ordinary growth from the center reaches the prescribed vertex within the square.

A row state $i=(h,m)$ records the rightmost occupied column $h$ and the bit $m$ indicating whether $h-1$ is empty. Relative to $h$, all positions through $-2$ are occupied, position $-1$ is occupied for $m=0$, and position zero is occupied. For each empty destination $x$ relative to the leader count the following rate-one moves with multiplicity.

* Count each occupied horizontal neighbor of $x$. The move to $1$ always occurs at rate one and a hole at $-1$ fills horizontally at rate two.
* Count each adjacent row occupied at the same column. For a neighboring leader at relative level $d$, it suffices to test $-1\le x\le \max(1,d)$ for all moves together.

An arrival in the hole clears the bit. An arrival at $x>0$ moves the leader by $x$ and sets the bit to $1_{x\ge2}$. These are the transitions in `moves`. All required sites are inside the square up to the stop since $L\ge2$ and leaders never go left.

Let $\mathcal L F$ sum the changes of a function $F$ over the moves. We will show that at the stop $F\ge L-4$, initially $F\le B-4$, and always before the stop $\mathcal L F\le r$ for $r>0$. Then every center-to-boundary distance restricted to the square has mean at least $(L-B)/r$. Indeed, with $d$ active moves the next jump has expected increment at most $r/d$ and mean waiting time $1/d$. Sum until the stop. There are at most $WL$ jumps since each occupies at least one new site.

## 2. Messages and the potential

Functions on integer levels $t$ have scalar and auxiliary entries in coordinates $2t,2t+1$. Write $e=(1,0)$ at every level, $\Pi$ for projection onto the scalar component, and $s_x(t)=e\,1_{t\ge x}$. An atom $g_{x,\alpha}$ adds $(0,\alpha)$ to $s_x$ at level $x$, with $\alpha=\pm1$. Allowed messages are the blank $e$ or finite convex mixtures of atoms. For a function with tails zero on the left and $e$ on the right, being a mixture is equivalent to
$$
\delta(t)=f_0(t)-f_0(t-1)\ge |f_1(t)|.
$$
Indeed give $g_{t,\pm1}$ masses $(\delta(t)\pm f_1(t))/2$. The total is one by telescoping.

Use $D=10^{32}$. Write $p_j=$ `SCALAR[abs(j)]/D`, $b_j=$ `CROSS[9+j]/D` and $q_j=$ `AUX[abs(j)]/D`. Set
$$
(Pf)(t)=\sum_{j=-9}^9
\begin{pmatrix}p_j& b_j\\ b_{-j}& q_j\end{pmatrix} f(t+j).
$$
This convolution is symmetric under transposition. The $p_j$ form a centered probability law with variance $\sigma^2$. We have $Pe=(1,\beta)$ where $\beta=\sum b_j$ satisfies $|\beta|\le1$.

For row $i=(h,m)$ define $K_i$ as the cutoff $1_{t\ge h}\Pi$ plus a symmetric matrix on the coordinates `SITE` shifted by $2h$. Its upper triangle including the diagonal is `SITE_CORRECTION[m]` divided by $D$, in lexicographic pair order. All corrections lie at relative levels $[-3,5]$. Write $G_i=K_iP$. For a nonempty row list in order define
$$
f=G_{i_1}\cdots G_{i_w}e,\qquad F=\langle Pe,s_0-f\rangle.
$$
Brackets denote the sum of dot products over levels with finite support of the summand. The message of the empty list is $e$.

### Preservation of messages

`cone` checks that the scalar output of $P$ on either atom at zero has nonnegative jumps of total one. These jumps are confined to $[-9,9]$ by the lag support and zero extreme auxiliary taps. Translation handles all thresholds. The blank gives scalar one.

For $G_i$ translate $h$ to zero. Below $-3$ the output is zero. Above 5 it copies the scalar output of $P$ and has zero auxiliary part. It remains to test $\delta(t)\ge |f_1(t)|$ at $-3,\ldots,6$, including the first copied level. Input reads range from $-12$ to 15, so thresholds $-13,\ldots,16$ include both a blank and a zero representative on these reads. The tails and linearity give preservation for every allowed input.

### Increments, reversal and the terminal value

For a single row change $i\to i'$ with messages $a,b$ from the two exterior lists, each read nearest first, the increment is
$$
\langle Pa,(K_i-K_{i'})Pb\rangle .
$$
The difference has finite support. Transpose the preceding factors using symmetry of each $P,K$ to obtain this formula. It is symmetric in $a,b$, so reversing a list preserves $F$ by comparison with an all-identical list of the same length, changing one row at a time.

Prepending $\Pi P$ to a nonempty message leaves the functional unchanged. In fact $\langle Pe,f-\Pi P f\rangle=0$ on $s_0$ by centering, and on the finite difference $f-s_0$ by $\Pi Pe=e$ and symmetry of $P$. Thus prepending a row $i$ changes $F$ by
$$
\langle Pe,(\Pi-K_i)Pf\rangle=\langle e-G_i e,Pf\rangle.
$$
Below $h-3$ the scalar contribution is nonnegative. Above $h+5$ the summand vanishes. In the remaining block `cone` checks the sum is nonnegative on the same finite atom representatives, which also covers the blank. Hence either end can be removed without increasing $F$.

Remove rows until just a row with largest height remains. Its threshold is at least $h-3$. On one atom the functional is $x-\beta\alpha$, so the singleton has $F\ge h-4$. This proves the required terminal estimate.

### Initial value

For the flat profile, the first $G_{(0,0)}e$ has threshold $X\le6$. Each further application increases $\mathbb E[(X-15)_+^2]$ by at most $\sigma^2$. Indeed, replacing the convolved output by the row output leaves the scalar tail above 5 unchanged. Input thresholds $x\le5$ give no mass above 15 after convolution. For each $x>5$ the two labels have equal mass since the incoming message has no auxiliary output there. Their scalar convolution averages to the law of $x-J$ for $J$ of law $p$. For $x\ge15$ bound the squared positive part by the full square and use centering. For $x<15$ bound it by $J^2$. This proves the increase bound. Consequently
$$
F_{\rm initial}\le 16+\sqrt{W\sigma^2}
$$
by Cauchy-Schwarz and the bound on $\beta$. Taking $B\ge20+\sqrt{W\sigma^2}$ suffices.


## 3. Bounding the drift by pair calculations

Let $H_i$ sum $K_i-K_{i'}$ over horizontal moves into row $i$, and $V_{ij}$ sum it over vertical moves into $i$ from neighbor $j$. With $c_k=$ `SHIFT[k-1]/D` put
$$
(Uf)(t)=\sum_{k=1}^9 c_k(f(t+k)-f(t-k)),\qquad
v=\sum_{k=1}^9 k c_k,\qquad N_i=U K_i-K_i U.
$$
$N_i$ is symmetric because $U$ is skew and $K_i$ is symmetric. The skew matrices $Y_i,Z_i$ have strict upper triangles `Y[m]/D`, `Z[m]/D` in lexicographic order on `Y_INDEX`, `Z_INDEX` translated by $2h$. They vanish elsewhere.

For one face of a row define
$$
E_i(a,b)=\langle Pa,(2H_i+4Y_i-N_i)Pb\rangle+4\langle a,Z_i b\rangle .
$$
For consecutive rows $i,j$ with exterior messages $a,b$ on the sides of $i,j$ respectively, use
$$
B_{ij}(a,b)=E_i(a,G_j b)+4\langle Pa,V_{ij}P G_j b\rangle,\qquad
C_{ij}(a,b)=B_{ij}(a,b)+B_{ji}(b,a).
$$
At each exposed end use $E_i(a,e)$ with the inside message $a$.

Summing $C$ over consecutive pairs and adding both exposed terms gives $4(\mathcal L F-v)$. Indeed, the two faces at each row exchange the arguments of $E_i$. Thus the two skew terms cancel, the horizontal changes count twice with coefficient two, and each vertical change counts once with coefficient four. For the remaining terms set $J(a,b)=\langle Pa,U b\rangle$. Then
$$
\langle Pa,N_i Pb\rangle=J(a,G_i b)-J(G_i a,b),
$$
by commutation of $P$ with $U$ and symmetry of $K_i,P$. The shifted differences have finite support. The two contributions of $N_i$ are equal. In left-to-right order the displayed differences telescope across the cuts. The initial cut contributes $J(e,f)=2v$ since $Pe=(1,\beta)$, the scalar step difference sums to $2k$ for each shift $k$, and the auxiliary difference sums to zero. The final cut has second argument $e$ and contributes zero. This proves the identity.

Thus bounding each $C$ and each exposed term by $\eta\ge0$ gives
$$
r=v+(W+1)\eta/4 .
$$
Bilinearity, or linearity at an end, reduces these tests to atoms and blanks.

## 4. A finite exact verifier

Translate the higher of two leaders to 0 and the other to $-d$. We can make the first row the lower one by swapping both rows and their exterior messages. At equal heights sort the bits the same way. For a single end translate its leader to zero.

### Why gaps above 27 introduce no new cases

In coordinates relative to its own leader, $H_i,Y_i,Z_i$ have support on both indices in $[-4,7]$. The cutoff commutator sees only levels crossing the step, and shifting the correction block by at most nine extends the support of $N_i$ to $[-12,14]$. A vertical move to relative position $x$ has difference supported in $[-3,\max(0,x)+5]$ on each index.

Keep exterior thresholds fixed relative to the higher row as $d$ varies. For $d\ge27$ the following facts imply exactly the same contact as at 27.

* On the lower face, the higher message vanishes below $-3$ and its convolution below $-12$. The nonvertical terms vanish because $-d+14<-12$. The old lower row acts as $\Pi$ on levels at least $-12$, with no matrix entries coupling them to the lower block. Filling a hole or moving the leader to an absolute level below $-17$ leaves this property unchanged. All these vertical differences therefore give zero.
* Remaining arrivals into the lower row occur at absolute levels from $-17$ to zero occupied in the higher row. Their multiplicities are independent of $d$. Each jump is at least two, so its new bit is one. On the relevant columns each difference is $\Pi$ minus the operator for that new state, independent of the old lower height.
* On the higher face no vertical arrival is possible from the lower row. To evaluate the other terms, the lower message is needed only at levels at least $-21$ (one convolution below $-12$). Here $-d+5\le -22$, so this message equals $\Pi P$ applied to the lower exterior on all such levels.

### Exterior thresholds

For $0\le d\le27$ the combined row supports are contained in $[-39,14]$ in absolute levels. Direct exterior reads use at most one convolution beyond this range. For $P G_j b$, the first convolution can extend the range by nine in both directions. The intervening $K_j$ either copies a scalar, vanishes, or reads its block within $[-30,5]$. The final convolution extends by at most nine again. Hence all exterior reads are in $[-57,32]$. This also covers an exposed end. The threshold $-58$ equals the blank on all reads, and 33 gives zero there. Testing every threshold from $-58$ to 33 with both signs suffices.

### Integer evaluation

`matrices` evaluates one oriented term, translating its target to zero and giving its neighbor a signed height. The exterior thresholds are always relative to the higher leader. Write $b'=G_j b$ or $e$ at an exposed end. In the code `p`, `b`, `bp` represent $D Pa,D^2 b',D^3 Pb'$. The horizontal and vertical differences and the commutator are symmetric. Transposing the skew terms changes their signs. Thus `left` and `right` represent
$$
D^3(2H_i+4V_{ij}-4Y_i-N_i)Pa,\qquad -4D^5 Z_i a .
$$
At an end $V_{ij}=0$. Dotting these arrays with `bp` and `b` respectively and adding gives scale $D^6$. The two orders are added after transposing the reverse table.

There are $3+27\cdot4=111$ row pairs, each with $184^2$ exterior pairs, and $2\cdot184$ exposed cases. The maximum of zero, all contact integers and all exposed integers divided by $D^6$ is the value $\eta$ used in `lower`. The exposed maximum including zero is zero and $\eta<7.46\cdot10^{-30}$. The caches reuse translated atoms, and two equal columns of integer reads give identical dot products. All finite tests and the final interval arithmetic use unbounded integers or exact fractions.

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
Use $L=3\cdot10^{20}$, $B=33\cdot10^9$, $s=9\cdot10^{-10}$. The code checks $(B-20)^2\ge W\sigma^2$. Integrating $1/(1+t)\ge1-t$ gives $\log(1+s)/s\ge1-s/2$. The exponential series through degree four at 1 exceeds 2.7 and $2.7^{50}>8L$, so $\log(8L)<50$. With these rational relaxations the lower endpoint exceeds 0.400137598881.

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

## 6. Upper endpoint by a slower process

Use independent rate-one arrows as in Section 1. Start with only the origin. Each nonempty row retains its leader $h$ and a subset of the three positions immediately behind it. Mask $m$ has bit $j-1$ set when $h-j$ is missing, for $1\le j\le3$. Follow arrows from all retained sites, insert the destination, and discard sites more than three behind the new leader of the destination row. A vertical arrow into a new row creates a singleton. Even if a discarded site is added again, the retained set remains included in ordinary growth under this coupling.

Write $w$ for the number of rows and $X$ for the largest column. The rows are consecutive and never become empty. The birth rate of rows is at most eight and the total rate of attempted moves is at most $16w$. The process is nonexplosive by comparison with a linear pure birth process. The same comparison applies to full growth, counting occupied sites instead of rows. For instance, a pure birth chain with rates $an$ has independent exponential holding times with divergent sum of means and summable variances, hence their sum is infinite almost surely. Exhausting the lattice by boxes gives the usual first-passage law for ordinary growth, since any path used by a finite time lies in a sufficiently large box.

We will construct $F$ with
$$
\mathcal L F\ge v>0,\qquad F\le X+H_0+7\sqrt w
$$
for an absolute constant $H_0$. Fix $n\ge1$ and let $T$ be the first hit of column $n$. Also stop after $M$ attempted moves or time $M$, whichever comes first, calling the truncated time $U$. Only finitely many states are reachable before this stop. Dynkin's formula for $F$ and $w$, followed by Jensen's inequality, gives
$$
F(\mathrm{seed})+v\,\mathbb E U\le n+H_0+7\sqrt{1+8\mathbb E U}.
$$
The right side grows sublinearly in $\mathbb E U$ for fixed $n$. Thus $T$ has finite mean by monotone convergence. The same inequality with $T$ implies $\mathbb E T\le n/v+O(\sqrt n+1)$ by solving the quadratic in $\sqrt{1+8\mathbb E T}$. Also $\mathbb E w(T)\le1+8\mathbb E T$ by Fatou.

Select uniformly among the sites at column $n$. Its vertical displacement $Y$ is centered by reflection and integrable since $|Y|\le w(T)$. Reset to the chosen singleton and repeat for a total of $k$ blocks. The fresh arrows after each stopping time and translation invariance give independent identically distributed displacements. Their sum $S_k$ satisfies $\mathbb E|S_k|/k\to0$. Indeed, truncation to $|Y|\le H$ preserves centering and gives an $H/\sqrt k$ bound for the truncated average in absolute mean. The remainder costs at most $\mathbb E[|Y|1_{|Y|>H}]$. Follow fresh vertical arrows from the final site to $(kn,0)$ at expected additional cost $\mathbb E|S_k|$. The coupling yields
$$
\mathbb E T_{kn}\le k\,\mathbb E T+\mathbb E|S_k|.
$$
Divide by $kn$ and let $k$ and then $n$ tend to infinity. This gives $\mu\le1/v$.

## 7. The three-channel certificate

In Sections 7–9 the symbols for operators and scales are local to the upper certificate. They are implemented in `UpperCertificate`. Put $D=10^{12}$, $B=10^{13}$, $C=10^{28}$ and $S=10^{27}$. At level $t$ the scalar and two auxiliary coordinates have indices $3t,3t+1,3t+2$. Write $e=(1,0,0)$ for the blank at every level, $s_x(t)=1_{t\ge x}e$, and $\Pi$ for scalar projection. For a label $(a,b)$ from $(1,1),(-1,1),(0,-2)$, add $(0,a-\beta_1,b-\beta_2)$ to $s_x$ at level $x$ to obtain a labeled atom. Here $\beta$ consists of the last two entries of `OFFSET` divided by $D$.

The admissible messages are $e$ and finite mixtures of atoms with nonnegative masses totaling one. For a message with scalar jump $\delta$ and auxiliary components $u,z$ at a level, the mass at that level of label $(a,b)$ is
$$
\delta/3+a(u+\beta_1\delta)/2+b(z+\beta_2\delta)/6.
$$
This inverts the label map because the two columns of labels sum to zero, are orthogonal, and have squared norms 2 and 6. With eventual tails zero and $e$, nonnegativity suffices by telescoping.

Define $(Pf)(t)=\sum_{j=-7}^7 P_j f(t-j)$ where $P_j$ is `KERNEL[j+7]` divided by $D$. Opposite lags are transposes. For row $i=(h,m)$ put the symmetric block `ROWS[m]` divided by $B$ on coordinates `slots` translated by $3h$. These comprise all scalar coordinates from relative levels $-3$ through 6 and both auxiliary coordinates at levels 2 and 3. Above 6 copy the scalar only, and set every other output to zero. Call this operator $K_i$ and set $G_i=K_iP$.

The checks in `check_data` have the following consequences.

* The scalar lag law is symmetric, nonnegative and normalized. The extreme lag matrices are zero off the scalar entry. Hence $P$ on an atom at $x$ vanishes below $x-7$ and agrees with $Pe$ above $x+7$. Its scalar jumps are checked directly by translation to $x=0$.
* With $h=0$, the mixture test for $G_i$ needs only levels $-3$ through 7, including the first copied level. Below the block everything vanishes. Above 7 the scalar jumps remain nonnegative and the test for a pure scalar jump applies. Convolution for the tested outputs reads only $[-10,14]$. Thresholds $-11$ through 15 include a representative for the blank and a representative giving zero on all reads. The function `cone` inside `check_data` checks the three masses after multiplication by $6D$ and the scale of the input. This proves preservation under all row operations.

As before take $f=G_{i_1}\cdots G_{i_w}e$ and $F=\langle Pe,s_0-f\rangle$. On an atom this is the threshold plus a bounded offset depending only on the label. Above $X+6$ the intermediate messages have zero auxiliary part. For the threshold distribution consider the second moment of positive excess over $X+14$. The first row gives zero excess. A threshold at most $X+6$ cannot contribute positive excess after convolution. At higher thresholds the auxiliary average is zero, so the scalar update is just a centered step of size at most seven. As in Section 2 each row increases the second moment by at most 49. The row block does not change the relevant scalar tail. Cauchy-Schwarz proves the asserted upper estimate for $F$. The same finite-difference argument as in Section 2 proves the single-row increment formula and invariance of the functional under padding by $\Pi P$.

## 8. Drift for the retained rows

Write $H_i$ and $V_{ij}$ as in Section 3 with the new transitions. For each retained site $x$ of $i$, insert $x-1$ and $x+1$ separately for $H_i$. For each retained site of $j$, insert its column into $i$ for $V_{ij}$. Arrivals that leave the retained set unchanged add zero. For each insertion, `jump` forms the old row operator minus the new one. Set
$$
c_k=\texttt{COEFFICIENTS}[k-1]/C,\quad
(Uf)(t)=\sum_{k=1}^8 c_k(f(t+k)-f(t-k)),\quad
v=\sum_{k=1}^8 k c_k,\quad N_i=UK_i-K_iU.
$$
On the pairs of indices in `yp` and `zp` translated by $3h$, use the strict upper entries of `SKEW_Y[m]` and `SKEW_Z[m]` divided by $B$ to define skew matrices $Y_i,Z_i$. Unspecified entries of these triangles are zero.

Let $M_i(a)$ have 52 entries. First take the scalar of $a$ at $h-7$, aggregating thresholds through that level and including a blank if present. Then take the three recovered label masses in the order given in Section 7 at each level from $h-6$ to $h+10$. Hence on an atom or blank the result is a unit vector or zero. Define a third skew matrix $R_i$ by adding $w/S$ at $(p,q)$ and $-w/S$ at $(q,p)$ for each zero-based triple $(p,q,w)$ in `TRANSFERS[m]`. Use
$$
\begin{aligned}
E_i(a,b)&=\langle Pa,(2H_i+4Y_i-N_i)Pb\rangle+4\langle a,Z_i b\rangle+M_i(a)^T R_i M_i(b),\\
B_{ij}(a,b)&=E_i(a,G_j b)+4\langle Pa,V_{ij}P G_j b\rangle,\\
C_{ij}(a,b)&=B_{ij}(a,b)+B_{ji}(b,a).
\end{aligned}
$$
The test is now $C_{ij}\ge0$. The cut identity of Section 3 still holds. All three skew terms cancel between opposite faces, and $J(e,f)=2v$ since the scalar of $Pe$ is one and the auxiliary parts give finite differences summing to zero.

### Both open ends, including a single real row

At each end separately add a contact with a fictitious singleton $l$ whose leader is 40 below the adjacent real leader $t$. Use the blank on the outer side of $l$. This contact accounts for the exposed $E_t$ and all births across that end. In fact $G_l e=e$ above the block of $l$, so all reads from the real face see the blank. Insertions from $l$ into $t$ are discarded. On the fictitious face the nonvertical terms vanish by separation of supports, since $G_t$ is zero below $h_t-3$ and $P G_t$ is zero below $h_t-10$.

To see why the remaining increments are correct, pad the real list with $l$ on that end. We have $K_l P K_t=\Pi P K_t$ and the transpose identity, by separation. A prepended $\Pi P$ preserves $F$ by Section 2, and an appended $\Pi P$ maps $e$ to $e$. Thus the padded list has the same value. Each insertion from $t$ into $l$ replaces $l$ by the required singleton at the incoming column. Its increment equals the actual birth increment. Taking the sum over the internal contacts and these two extra contacts therefore gives $4(\mathcal L F-v)$. This proves the drift bound provided all contacts pass.

## 9. Exhaustive check for the upper endpoint

Translate the lower leader to 0 and the higher to $d\ge0$. The two rows can be interchanged together with their exterior messages. Relative to each row, $H_i$ uses levels $[-3,7]$, $Y_i,Z_i$ use $[-4,8]$ and $M_i$ uses $[-7,10]$. The shifts in $N_i$ commute with the constant tails away from the block, giving support in $[-11,14]$. An insertion at relative level $x$ uses $[-3,\max(0,x)+6]$. These matrix bounds apply to both indices.

### Gaps of at least 19

Keep the higher row $t$ and the absolute exterior messages fixed while moving the lower row $l$. The higher message is zero below $h_t-3$, and after one further convolution it is zero below $h_t-10$. Thus the horizontal, skew and mass terms on the lower face vanish. In the corresponding terms on the higher face the lower message can be replaced by $\Pi P$ applied to its exterior. All its reads there have level at least $h_t-11\ge h_l+8$. Arrivals from $l$ cannot change $t$. Each arrival from $t$ into $l$ replaces $l$ by a singleton at the incoming column, and the old $K_l$ acts as $\Pi$ on $P G_t$. None of these contributions depends on the lower mask or gap.

For the two commutator terms use symmetry to combine them before replacing the lower operator. Because $U$ commutes with $P$,
$$
[U,K_l]P K_t+K_l P[U,K_t]=[U,K_l P K_t]=[U,\Pi P K_t].
$$
Here $P K_t$ has output supported from $h_t-10$ up and $K_l$ agrees with $\Pi$ on such inputs. All commutators have finite support. This also removes the dependence on $l$ for the remaining terms. Consequently $d=19$ with lower mask zero covers all larger gaps and all lower masks. At equal heights order the masks. There are $36+18\cdot64+8=1196$ mask and gap cases.

### Finite exterior ranges

In a face with target at zero and neighbor at signed height $j$, write $B_{ij}$ as $\langle u,G_{\rm other} b\rangle$. The vector is
$$
u=P(2H+4V-4Y-N)Pa-4Za+M^T R^T M(a).
$$
Both its support and all reads of $a$ are in $[-18,\max(21,j+13)]$ by the preceding bounds and the seven-step convolution. Relative to the neighbor we need only its block and scalar levels through $21+\max(0,-j)$. The final convolution therefore reads $b$ in $[-10,28+\max(0,-j)]$ relative to that leader. Applying these bounds in both orders, every exterior read is between $-18$ and 47 relative to its own row. Threshold $-19$ is equivalent to blank, and threshold 48 gives zero on all reads. We check all $68\cdot3=204$ labeled thresholds on each side. Bilinearity and preservation of messages extend these $1196\cdot204^2=49,772,736$ inequalities to all exteriors.

### Exact arithmetic and packing

The integer scale for a face is $6B^2 C D^5$. To process the first exterior in parallel, `all_inputs` evaluates a polynomial with one coefficient per labeled atom at $W=2^{512}$. Its coefficients are $D$ times the atom coordinates. Every operation until final decoding is linear in this packed input. Signed intermediate coefficients of arbitrary size are allowed because the arithmetic uses unbounded integers and never separates the intermediate digits.

* `incoming` gives $D^2 Pa$. Each `jump` returns $BD^2$ times the row difference applied to $Pa$. After the shifts, two skew arrays and the transpose convolution in `scatter`, `horizontal` represents the nonvertical part of $u$ at scale $6BCD^3$. The transpose of a skew operator changes its sign.
* `masses` uses the unit vectors of $M(a)$ directly, with all earlier thresholds mapped to the first component. It adds the transpose mass term using the integer map $6D M^T$, integer transfer weights and multiplier $BCD^2/S$, which is integral. `vertical` adds the remaining term at the same scale.
* `face` translates to the other row, applies its symmetric block and copied tail, then the transpose convolution, and finally tests the second exterior atoms by scalar suffix sums and auxiliary dot products. The extra scales are $B,D,D$.

Here is a bound ensuring unambiguous decoding. The entry checks give absolute row sums at most 450 for $P$, 140 for $K$, and 190 for either skew array. Eight horizontal and four vertical attempts give bounds 2240 and 1120 for $H,V$. For $N$ the bound is $2\cdot16\cdot20\cdot140=89600$. Atom coordinates have size at most 4. Thus $Pa$ is bounded by 1800 and $P G_j b$ by $450\cdot140\cdot1800$. Fewer than 300 coordinates occur in each finite pairing by the support bounds. The first pairing in a face is bounded in absolute value by
$$
300\cdot1800\cdot(4480+4480+760+89600)\cdot450\cdot140\cdot1800 <10^{19}.
$$
The direct skew term contributes at most $4\cdot300\cdot4\cdot190\cdot4$ by the message bound. For the last term even the sum of both signs of all transfer weights is at most 4000, and each mass is at most one. The checker confirms $10^{21}\cdot6B^2 C D^5<W/4$. Adding $W/2$ per digit in `biasword` therefore puts every final coefficient strictly inside $[0,W)$. The 64-byte chunks decode exactly. `pair` adds the reverse table transposed and subtracts $W$ to remove both biases.

All contacts are nonnegative. The resulting $v$ is $24395186016480318590202839368/10^{28}$, so the exact upper endpoint $1/v$ is less than 0.409916939894. The two endpoints in `claim.json` are rounded outwards.

## Methods and attribution

The lower bound modifies our own [candidate 11243](https://github.com/lettuceclashroyale-dev/left-to-solve-biology/tree/33326418d2639e85c310d99fa5c38b6763781fe1/evidence/eden-fpp-time-constant-z2/lettuceclashroyale-dev-2), following candidate 10941. It retains the site and convolution operators. For the search we expressed the extra skew correction in coordinates consisting of an early-threshold aggregate and the masses of the two labels over a finite range. The map to these coordinates is linear. Conjugating the skew matrix by this map and absorbing the factor of four into $Z$ yields the array in the program. Section 5 uses the square comparison and exponential moment method of [Anton Standrik, candidate 10260](https://github.com/astandrik/left-to-solve-biology/tree/a4a1e3d3669e5acc01351f36dc88705c0393cfa4/evidence/eden-fpp-time-constant-z2/astandrik-12). Related lower-bound work includes [mrcoven94, PR 709](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/709) and [PR 945](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/945).

For the upper bound, the row messages, cut cancellation, finite support reduction, signed integer packing idea and original numerical data (`cedar.json`) are due to [s-d-h, PR 735](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/735) and the [associated supplement](https://github.com/s-d-h/axial-fpp-lean/tree/v1.0.0). The label mass correction builds on [mrcoven94, PR 839](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/839), [PR 854](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/854) and the subsequent revisions through [mrcoven94-23, PR 1014](https://github.com/mrcoven94/left-to-solve-biology/tree/2ca4972c2b91e06f6c1b547cecc2cec049396196/evidence/eden-fpp-time-constant-z2/mrcoven94-23). The latter supplies our starting upper data. The bias, kernel, row blocks and first two skew arrays are retained. We changed the shifts and mass transfers and wrote a new upper checker. The code checks both orientations on the same enlarged exterior range. The earlier Lean work applies only to the earlier witness.

Modified by lettuceclashroyale-dev using OpenAI Codex (GPT-6). We used NumPy, SciPy and HiGHS for the floating-point searches. For the upper search we alternated adding violated inequalities with admitting new transfer variables using their reduced costs. We moved the proposed coefficients slightly toward feasible data before rounding and checking. No optimizer output or numerical tolerance is trusted by the certificate. The exact witnesses and all verification routines are in `run.py`.

Desk notes 11343 and 11375 by keiichisince1986-bot report checks of the earlier candidate and the starting upper bound respectively. This new interval requires separate review of the arithmetic and mathematical argument. It is a bound on the time constant. Its exact value remains open.

<details>
<summary>Apache License 2.0 for the adapted program</summary>

```text

                                 Apache License
                           Version 2.0, January 2004
                        http://www.apache.org/licenses/

   TERMS AND CONDITIONS FOR USE, REPRODUCTION, AND DISTRIBUTION

   1. Definitions.

      "License" shall mean the terms and conditions for use, reproduction,
      and distribution as defined by Sections 1 through 9 of this document.

      "Licensor" shall mean the copyright owner or entity authorized by
      the copyright owner that is granting the License.

      "Legal Entity" shall mean the union of the acting entity and all
      other entities that control, are controlled by, or are under common
      control with that entity. For the purposes of this definition,
      "control" means (i) the power, direct or indirect, to cause the
      direction or management of such entity, whether by contract or
      otherwise, or (ii) ownership of fifty percent (50%) or more of the
      outstanding shares, or (iii) beneficial ownership of such entity.

      "You" (or "Your") shall mean an individual or Legal Entity
      exercising permissions granted by this License.

      "Source" form shall mean the preferred form for making modifications,
      including but not limited to software source code, documentation
      source, and configuration files.

      "Object" form shall mean any form resulting from mechanical
      transformation or translation of a Source form, including but
      not limited to compiled object code, generated documentation,
      and conversions to other media types.

      "Work" shall mean the work of authorship, whether in Source or
      Object form, made available under the License, as indicated by a
      copyright notice that is included in or attached to the work
      (an example is provided in the Appendix below).

      "Derivative Works" shall mean any work, whether in Source or Object
      form, that is based on (or derived from) the Work and for which the
      editorial revisions, annotations, elaborations, or other modifications
      represent, as a whole, an original work of authorship. For the purposes
      of this License, Derivative Works shall not include works that remain
      separable from, or merely link (or bind by name) to the interfaces of,
      the Work and Derivative Works thereof.

      "Contribution" shall mean any work of authorship, including
      the original version of the Work and any modifications or additions
      to that Work or Derivative Works thereof, that is intentionally
      submitted to Licensor for inclusion in the Work by the copyright owner
      or by an individual or Legal Entity authorized to submit on behalf of
      the copyright owner. For the purposes of this definition, "submitted"
      means any form of electronic, verbal, or written communication sent
      to the Licensor or its representatives, including but not limited to
      communication on electronic mailing lists, source code control systems,
      and issue tracking systems that are managed by, or on behalf of, the
      Licensor for the purpose of discussing and improving the Work, but
      excluding communication that is conspicuously marked or otherwise
      designated in writing by the copyright owner as "Not a Contribution."

      "Contributor" shall mean Licensor and any individual or Legal Entity
      on behalf of whom a Contribution has been received by Licensor and
      subsequently incorporated within the Work.

   2. Grant of Copyright License. Subject to the terms and conditions of
      this License, each Contributor hereby grants to You a perpetual,
      worldwide, non-exclusive, no-charge, royalty-free, irrevocable
      copyright license to reproduce, prepare Derivative Works of,
      publicly display, publicly perform, sublicense, and distribute the
      Work and such Derivative Works in Source or Object form.

   3. Grant of Patent License. Subject to the terms and conditions of
      this License, each Contributor hereby grants to You a perpetual,
      worldwide, non-exclusive, no-charge, royalty-free, irrevocable
      (except as stated in this section) patent license to make, have made,
      use, offer to sell, sell, import, and otherwise transfer the Work,
      where such license applies only to those patent claims licensable
      by such Contributor that are necessarily infringed by their
      Contribution(s) alone or by combination of their Contribution(s)
      with the Work to which such Contribution(s) was submitted. If You
      institute patent litigation against any entity (including a
      cross-claim or counterclaim in a lawsuit) alleging that the Work
      or a Contribution incorporated within the Work constitutes direct
      or contributory patent infringement, then any patent licenses
      granted to You under this License for that Work shall terminate
      as of the date such litigation is filed.

   4. Redistribution. You may reproduce and distribute copies of the
      Work or Derivative Works thereof in any medium, with or without
      modifications, and in Source or Object form, provided that You
      meet the following conditions:

      (a) You must give any other recipients of the Work or
          Derivative Works a copy of this License; and

      (b) You must cause any modified files to carry prominent notices
          stating that You changed the files; and

      (c) You must retain, in the Source form of any Derivative Works
          that You distribute, all copyright, patent, trademark, and
          attribution notices from the Source form of the Work,
          excluding those notices that do not pertain to any part of
          the Derivative Works; and

      (d) If the Work includes a "NOTICE" text file as part of its
          distribution, then any Derivative Works that You distribute must
          include a readable copy of the attribution notices contained
          within such NOTICE file, excluding those notices that do not
          pertain to any part of the Derivative Works, in at least one
          of the following places: within a NOTICE text file distributed
          as part of the Derivative Works; within the Source form or
          documentation, if provided along with the Derivative Works; or,
          within a display generated by the Derivative Works, if and
          wherever such third-party notices normally appear. The contents
          of the NOTICE file are for informational purposes only and
          do not modify the License. You may add Your own attribution
          notices within Derivative Works that You distribute, alongside
          or as an addendum to the NOTICE text from the Work, provided
          that such additional attribution notices cannot be construed
          as modifying the License.

      You may add Your own copyright statement to Your modifications and
      may provide additional or different license terms and conditions
      for use, reproduction, or distribution of Your modifications, or
      for any such Derivative Works as a whole, provided Your use,
      reproduction, and distribution of the Work otherwise complies with
      the conditions stated in this License.

   5. Submission of Contributions. Unless You explicitly state otherwise,
      any Contribution intentionally submitted for inclusion in the Work
      by You to the Licensor shall be under the terms and conditions of
      this License, without any additional terms or conditions.
      Notwithstanding the above, nothing herein shall supersede or modify
      the terms of any separate license agreement you may have executed
      with Licensor regarding such Contributions.

   6. Trademarks. This License does not grant permission to use the trade
      names, trademarks, service marks, or product names of the Licensor,
      except as required for reasonable and customary use in describing the
      origin of the Work and reproducing the content of the NOTICE file.

   7. Disclaimer of Warranty. Unless required by applicable law or
      agreed to in writing, Licensor provides the Work (and each
      Contributor provides its Contributions) on an "AS IS" BASIS,
      WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or
      implied, including, without limitation, any warranties or conditions
      of TITLE, NON-INFRINGEMENT, MERCHANTABILITY, or FITNESS FOR A
      PARTICULAR PURPOSE. You are solely responsible for determining the
      appropriateness of using or redistributing the Work and assume any
      risks associated with Your exercise of permissions under this License.

   8. Limitation of Liability. In no event and under no legal theory,
      whether in tort (including negligence), contract, or otherwise,
      unless required by applicable law (such as deliberate and grossly
      negligent acts) or agreed to in writing, shall any Contributor be
      liable to You for damages, including any direct, indirect, special,
      incidental, or consequential damages of any character arising as a
      result of this License or out of the use or inability to use the
      Work (including but not limited to damages for loss of goodwill,
      work stoppage, computer failure or malfunction, or any and all
      other commercial damages or losses), even if such Contributor
      has been advised of the possibility of such damages.

   9. Accepting Warranty or Additional Liability. While redistributing
      the Work or Derivative Works thereof, You may choose to offer,
      and charge a fee for, acceptance of support, warranty, indemnity,
      or other liability obligations and/or rights consistent with this
      License. However, in accepting such obligations, You may act only
      on Your own behalf and on Your sole responsibility, not on behalf
      of any other Contributor, and only if You agree to indemnify,
      defend, and hold each Contributor harmless for any liability
      incurred by, or claims asserted against, such Contributor by reason
      of your accepting any such warranty or additional liability.

   END OF TERMS AND CONDITIONS

   APPENDIX: How to apply the Apache License to your work.

      To apply the Apache License to your work, attach the following
      boilerplate notice, with the fields enclosed by brackets "[]"
      replaced with your own identifying information. (Don't include
      the brackets!)  The text should be enclosed in the appropriate
      comment syntax for the file format. We also recommend that a
      file or class name and description of purpose be included on the
      same "printed page" as the copyright notice for easier
      identification within third-party archives.

   Copyright [yyyy] [name of copyright owner]

   Licensed under the Apache License, Version 2.0 (the "License");
   you may not use this file except in compliance with the License.
   You may obtain a copy of the License at

       http://www.apache.org/licenses/LICENSE-2.0

   Unless required by applicable law or agreed to in writing, software
   distributed under the License is distributed on an "AS IS" BASIS,
   WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
   See the License for the specific language governing permissions and
   limitations under the License.
```

</details>
