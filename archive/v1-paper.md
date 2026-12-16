# Pair likelihoods and robust recovery below the Kesten–Stigum threshold

*English working paper · 2 December 2026 · Problem 18, network statistics and community detection*

**Abstract.** For the sparse symmetric stochastic block model with a fixed number of groups, we evaluate the null second moment of two projected likelihoods strictly below the Kesten–Stigum threshold. One likelihood is signed by the true relation of a pair of vertices. The formula holds up to a sufficiently small positive fraction of the number of vertices and yields a lower bound for estimators whose pair decisions have limited exact polynomial degree. In the opposite direction, explicit eight- and sixty-four-group models admit exhaustive weak recovery below the threshold, with finite-sample bounds uniform over adversarial edge edits. A proof of the conjectured lower bound for all polynomial-time algorithms at either example would imply P ≠ NP. We do not establish that lower bound.

# 1. Model and the question

Fix $q\ge2$ and nonnegative constants $a,b$. The labels $\sigma_v$ are independent and uniform on $[q]$, unless an exactly balanced design is specified. Conditional on the labels, the indicators of distinct unordered edges are independent, with probability $a/n$ inside a group and $b/n$ across groups. We assume $n>\max(a,b)$ and write $d=(a+(q-1)b)/q>0$, $\lambda=(a-b)/(qd)$, and $\rho=d\lambda^2$. For a labeling $y$ define $\alpha(\sigma,y)=\max_{\pi\in S_q}n^{-1}\sum_v{\bf1}_{\sigma_v=\pi(y_v)}$. Weak recovery here requires an advantage bounded away from zero over $1/q$ with probability bounded away from zero. Our positive examples in fact succeed with probability tending to one.

Above $\rho=1$, efficient weak recovery is known for the fixed-$q$ symmetric model. Below it, some parameters admit statistically successful exhaustive estimators. For $q=3,4$ and sufficiently large constant $d$, even information-theoretic recovery is impossible at or below the threshold. The outstanding computational assertion excludes every polynomial-time weak-recovery algorithm in the general fixed-$q$ subcritical model. An extended low-degree conjecture implies a computational lower bound. Allowing $q$ to grow changes the question and can permit efficient subcritical recovery. References are listed in Section 7.

# 2. A signed pair likelihood below the threshold

Let $P$ denote the marginal law of the graph and $Q=G(n,d/n)$. Write $L=dP/dQ$, $T_{ij}=q{\bf1}_{\sigma_i=\sigma_j}-1$, and $B_{ij}(G)=L(G)\,\mathbb E[T_{ij}\mid G]$, taking zero where $P(G)=0$. Let $\Pi_D$ be orthogonal projection in $L^2(Q)$ onto multilinear polynomials of degree at most $D$ in the edge indicators. Put $s=(q-1)^2$ and $A(r)=\exp\{\tfrac{s}{2}\sum_{\ell\ge3}r^\ell/\ell\}$.

**Theorem 1.** For fixed parameters with $0<\rho<1$, some $c>0$ satisfies the following for every sequence $D\to\infty$ with $D\le cn$:
$$\|\Pi_D L\|_{L^2(Q)}^2\longrightarrow A(\rho),\qquad n\|\Pi_D B_{12}\|_{L^2(Q)}^2\longrightarrow A(\rho)\frac{s\rho}{1-\rho}.$$
There is no strict positivity requirement on both connection rates. If $\rho=0$, $P=Q$, $L=1$ and $B_{12}=0$. The norm is taken under the Erdős–Rényi law. The problem of normalizing arbitrary real-valued estimators under the planted law has a different variational formulation.

**Fourier coefficients.** Let $p=d/n$, $\chi_e=(G_e-p)/\sqrt{p(1-p)}$, and $\chi_S=\prod_{e\in S}\chi_e$. Independence under $Q$ makes these products an orthonormal basis. Write $m(S)=\mathbb E_\sigma\prod_{e\in S}T_e$. Conditional edge independence gives $\langle L,\chi_S\rangle=(\lambda\sqrt{d/(n-d)})^{|S|}m(S)$. The signed coefficient differs only by inserting $T_{12}$ into the expectation, even when edge $12$ already belongs to $S$.

Identify labels with $\mathbb Z/q\mathbb Z$ and orient each edge. The identity $T_{uv}=\sum_{h=1}^{q-1}\exp(2\pi\mathrm i h(\sigma_u-\sigma_v)/q)$ shows that $m(S)$ counts the assignments of nonzero residues to the oriented edges with conserved net flow at each vertex. Averaging independently over the labels forces conservation. A leaf or a bridge gives zero. A cycle gives $q-1$. For a graph with $e$ edges, $v$ nonisolated vertices and $j$ components on these vertices there are at most $q^{e-v+j}$ flows. The values on the edges outside a spanning forest determine the remaining values, also for composite $q$.

# 3. Bounding all components with positive excess

Define $Z_{n,D}(r)=\sum_{|S|\le D}(r/n)^{|S|}m(S)^2$. The first norm in Theorem 1 is $Z_{n,D}(r_n)$, where $r_n=\rho/(1-d/n)$. In summing over $S$ we omit isolated vertices. At excess $e-v=0$, any surviving component is a simple cycle. A collection with $t_\ell$ cycles of length $\ell\ge3$ contributes
$$\frac{(n)_e}{n^e}\, r^e\prod_{\ell\ge3}\frac{s^{t_\ell}}{(2\ell)^{t_\ell}t_\ell!},\qquad e=\sum_\ell\ell t_\ell.$$
Here $(n)_e$ is the falling factorial, interpreted as zero for $e>n$. With $D\to\infty$ this sum tends to $A(r)$ for fixed $0\le r<1$ by domination by the unrestricted exponential series.

Fix $\rho<v_0<v_1<1$. In the remaining graphs put the pure cycle components aside. Each other component has minimum degree two and positive excess. Suppress chains of degree-two vertices, recording each chain as an edge of a multigraph, loops allowed. For total excess $k\ge1$, the resulting multigraph has $h$ branch vertices of degree at least three and $p=h+k$ edges. Hence $h\le2k$, $p\le3k$, and it has at most $k$ components. The squared number of flows on this part is at most $q^{4k}$.

Here is an explicit enumeration bound. Choose the $h$ distinct branch vertices in at most $n^h/h!$ ways. An ordered list of $p$ oriented chains has at most $h^{2p}$ choices for its endpoints. With lengths $j_i\ge1$, at most $n^{\sum_i(j_i-1)}$ choices remain for internal vertex labels. Omitting disjointness constraints enlarges the count. Every actual graph gives at least $p!$ ordered descriptions, since distinct chains in the original simple graph are distinguishable by their edges. After multiplication by $(v_1/n)^{\sum_i j_i}$ and summation over lengths, the bound is
$$n^{-k}\,\frac{h^{2p}}{h!\,p!}\left(\frac{v_1}{1-v_1}\right)^p.$$
The factorial inequality $t!\ge(t/\mathrm e)^t$ gives $h^{2p}/(h!p!)\le \mathrm e^{h+p}p^{p-h}\le \mathrm e^{5k}(3k)^k$. Multiplying by the flow bound, summing over $h$, and putting back pure cycles for a factor at most $A(v_1)$ bounds all excess-$k$ terms by $A(v_1)(Ck/n)^k$, for a constant depending only on $q,v_1$.

For $D\le 2cn$ choose $c$ so that $2Cc<1/2$. Summing the last estimate over $1\le k\le D$ gives $O(1/n)$, since $(Ck/n)^k\le(C/n) k\,2^{1-k}$. For arguments at most $v_0$, the first derivative has the same vanishing error because $jv_0^{j-1}\le C'v_1^j$. Cycle terms and their derivatives converge uniformly on $[0,v_0]$ by the same geometric slack and dominated convergence of coefficients. It follows that $Z_{n,D}(r_n)\to A(\rho)$ and $Z'_{n,D}(r_n)\to A'(\rho)$. Replacing $D$ by $D+1$ or $D-1$ gives the same limits. This choice of spare factor two in the cutoff handles the shift.

**The fixed pair.** By exchangeability average over the $N=\binom n2$ choices of the marked edge $e$. Sets $S$ that omit $e$ contribute $(n/N)Z'_{n,D+1}(r_n)$ to the squared signed norm, by writing $U=S\cup\{e\}$ and counting its $|U|$ possible marks. For $e\in S$, the identity $T_e^2=(q-2)T_e+(q-1)$ makes the signed moment $(q-2)m(S)+(q-1)m(S\setminus\{e\})$. The first squared summand contributes $(q-2)^2r_n Z'_{n,D}(r_n)/N=O(n^{-2})$. The second contributes
$$\frac{s r_n}{n}\left[Z_{n,D-1}(r_n)-\frac{r_n}{N}Z'_{n,D-1}(r_n)\right].$$
The absolute cross term is $O(n^{-3/2})$ by Cauchy–Schwarz. Multiplication by $n$ and passage to the limit gives $2A'(\rho)+s\rho A(\rho)=A(\rho)s\rho/(1-\rho)$. This proves Theorem 1.

# 4. What the projection rules out

If $f$ has multilinear degree at most $cn$, then $|\mathbb E_P[T_{12}f(G)]|\le C n^{-1/2}\|f\|_{L^2(Q)}$ by Theorem 1 and monotonicity of projection norms. Here and below a planted expectation involving labels uses their joint law with the graph. This bound applies to an estimator whose *final decisions* about whether each pair shares a label have degree at most $cn$. It also applies conditionally on any independent random seed for which the degree guarantee holds.

**Proof of the recovery consequence.** Let $R_{ij}$ be the fraction of vertices with true label $i$ and output label $j$, and put $H=I-{\bf1}{\bf1}^{\mathsf T}/q$. Expanding both sides gives
$$q^2\|HRH\|_F^2=n^{-2}\sum_{u,v}T_{uv}\big(q{\bf1}_{y_u=y_v}-1\big).$$
The diagonal contributes $(q-1)^2/n$. For the off-diagonal terms the preceding bound and $|q{\bf1}_{y_u=y_v}-1|\le q-1$ give $\mathbb E\|HRH\|_F^2=O(n^{-1/2})$. For every permutation matrix $U$, $\langle U,R\rangle-1/q=\langle HUH,HRH\rangle$ and $\|HUH\|_F=\sqrt{q-1}$. Thus $\mathbb E[(\alpha-1/q)^2]=O(n^{-1/2})$ and Markov's inequality excludes weak recovery for this class. An efficient algorithm can compute Boolean functions of high multilinear degree. For example, parity of $m$ bits has exact real multilinear degree $m$ and takes $O(m)$ operations. That observation pinpoints the missing implication.

# 5. Two explicit recoverable subcritical models

Start with groups of size $n/q$, where $q$ divides $n$. For a balanced candidate $y$, write $M_y$ for its number of within-group edges. By construction $qR$ is doubly stochastic. Birkhoff's theorem expresses it as a convex combination of permutation matrices. Taking its inner product with $R$ shows $q\|R\|_F^2\le\alpha(\sigma,y)$. Counting unordered pairs, with the diagonal removed, gives
$$\mu_y:=\mathbb E[M_y\mid\sigma]=\frac n2\left(\frac bq+(a-b)\|R\|_F^2\right)-\frac a2.$$
Each $M_y$ is a sum of independent Bernoulli variables for fixed $\sigma,y$. Thus $\mathbb E[\exp(tM_y)\mid\sigma]\le\exp((\exp t-1)\mu_y)$ for either sign of $t$. We take a union bound over at most $q^n$ labelings. No independence between different candidates is required. This is the first-moment approach used by Banks, Moore, Neeman and Netrapalli, specialized here to explicit constants and edit budgets.

**Theorem 2, disassortative model.** Take $q=8$, $a=1$ and $b=55$. Here $d=193/4$, $\lambda=-27/193$, and $\rho=729/772<1$. For $8\mid n$, $n\ge56$, except on an event of probability at most
$$\exp(-n/336)+\exp(15/32-n/250),$$
every balanced minimizer of $M_y$ has overlap greater than $1/4$, simultaneously after every sequence of at most $\lfloor n/60\rfloor$ edge additions and deletions.

**Proof.** The true mean is $\mu_\sigma=n/16-1/2$. With tilt $\log(4/3)\ge2/7$, the probability that $M_\sigma>n/12$ is at most $\exp(n/48-(n/12)(2/7))=\exp(-n/336)$. Every candidate with overlap at most $1/4$ has $\|R\|_F^2\le1/32$ and hence $\mu_y\ge83n/32-1/2$. The probability that any such candidate has $M_y\le7n/60$ is at most
$$8^n16^{7n/60}\exp[-(15/16)(83n/32-1/2)]\le \exp(15/32-n/250).$$
For the last inequality use $\log 2<0.7$. On the complementary event the gap between each bad candidate and the truth exceeds $(7/60-1/12)n=n/30$. One edit changes each score by at most one, so the gap remains positive under the stated budget. This bound becomes informative asymptotically.

**Theorem 3, assortative model.** Take $q=64$, $a=512$, $b=512/9$. Then $d=64$, $\lambda=1/9$, and $\rho=64/81<1$. For $64\mid n$, $n\ge8192$, except on an event of probability at most $\exp(-n/8192)+\exp(-n/40)$, every balanced maximizer of $M_y$ has overlap greater than $1/32$, simultaneously after any $\lfloor n/32\rfloor$ edge edits.

**Proof.** The planted mean is $4n-256$. It exceeds $(63/16)n$ by at least $n/32$ when $n\ge8192$. The lower-tail bound for a Bernoulli sum gives $\Pr(M_\sigma<(63/16)n)\le \exp(-n/8192)$ using $\mu_\sigma\le4n$. If $\alpha\le1/32$, the mean is at most $5n/9$ by the overlap inequality. A tilt of $2$ bounds the chance that any bad candidate scores at least $(31/8)n$ by $\exp\{n[6\log2-31/4+(5/9)(\exp 2-1)]\}\le\exp(-n/40)$. The elementary estimates $\log2<0.694$ and $\exp 2<7.4$ suffice. The gap between the two scores exceeds $n/16$, so the asserted perturbations preserve the separation. In both examples the overlap guarantee is twice the corresponding random-label baseline.

**Independent labels.** Along sizes divisible by $q$, rebalance independent uniform labels by moving $k=\tfrac12\sum_i|N_i-n/q|=O_{\mathbb P}(\sqrt n)$ vertices using only the labels. Use a common independent uniform random number for each edge of the independent-label graph and its balanced counterpart. Only pairs incident to a moved vertex can disagree. Conditional on the labels, the expected number of edge differences is at most $|a-b|k$, hence it is $o_{\mathbb P}(n)$. The balanced estimates above are uniform over the original balanced labeling, and relabeling $k$ vertices changes any overlap by at most $k/n$. Thus in the independent-label models the same exhaustive estimators have overlap at least $1/4-o_{\mathbb P}(1)$ and $1/32-o_{\mathbb P}(1)$, respectively. A further adversarial budget strictly smaller as a fraction of $n$ than the respective bound can be included. For sizes not divisible by $q$, discard fewer than $q$ fixed vertices. Changing the denominator of the two edge probabilities to the remaining size costs $O_{\mathbb P}(1)$ more edges under the same coupling.

# 6. A consequence for computational complexity

For fixed $q$, a proposed balanced labeling, its score and its agreement with any prescribed prefix of labels can be checked in polynomial time. Deciding whether a completion with score at most $K$ exists is in NP, and likewise for score at least $K$. If P = NP, binary search in the integer score range finds the optimum. Fixing one vertex label at a time, with at most $q$ feasibility queries per vertex, constructs a balanced optimizer. Theorems 2 and 3 would then provide polynomial-time weak recovery strictly below KS in both examples. An unconditional lower bound for all polynomial-time procedures at either example would therefore imply P ≠ NP. The converse implication is not established. The complexity of these particular random instances cannot be inferred from worst-case hardness alone.

# 7. References and scope

E. Abbe and C. Sandon. Detection in the stochastic block model with multiple clusters. [arXiv:1512.09080](https://arxiv.org/abs/1512.09080). Efficient recovery above KS and information-theoretic achievability below it in suitable models.

J. Banks, C. Moore, J. Neeman and P. Netrapalli. Information-theoretic thresholds for community detection in sparse networks. [COLT 2016](https://proceedings.mlr.press/v49/banks16.html). First-moment bounds and correlated labelings below KS.

A. Bandeira, J. Banks, D. Kunisky, C. Moore and A. Wein. Spectral planting and the hardness of refuting cuts, colorability, and communities in random graphs. [COLT 2021, Theorem 23](https://proceedings.mlr.press/v134/bandeira21a.html). Related low-degree likelihood bounds.

E. Mossel, A. Sly and Y. Sohn. Exact phase transitions for stochastic block models and reconstruction on trees. [arXiv:2212.03362](https://arxiv.org/abs/2212.03362). Information-theoretic impossibility for three or four groups at large enough degree.

Y. Sohn and A. Wein. Sharp phase transitions in estimation with low-degree polynomials. [arXiv:2502.14407, Theorem 2.8](https://arxiv.org/abs/2502.14407). Pair-estimation bounds with planted-law normalization.

J. Ding, Y. Hua, L. Slot and D. Steurer. Low degree conjecture implies sharp computational thresholds in stochastic block model. [arXiv:2502.15024](https://arxiv.org/abs/2502.15024). Conditional computational hardness.

B. Chin, E. Mossel, Y. Sohn and A. Wein. Stochastic block models with many communities and the Kesten–Stigum bound. [arXiv:2503.03047](https://arxiv.org/abs/2503.03047). Efficient recovery for suitable growing numbers of groups. This parameter range does not decide the fixed-$q$ conjecture.
