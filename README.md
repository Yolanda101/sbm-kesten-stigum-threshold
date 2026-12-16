# The Kesten–Stigum computational threshold in the sparse stochastic block model

# 稀疏随机块模型的 Kesten–Stigum 计算阈值

**Problem 18 · Working paper v2 · 第 18 题研究论文第二版**

[English paper (PDF) / 英文论文](paper/paper.pdf) · [LaTeX source / 论文源码](paper/paper.tex) · [Research bundle / 完整材料包](Problem-18-KS-Research-v2.zip)

## The question

There are $q\ge5$ fixed communities and each vertex receives an independent uniform label. Within- and between-community edge probabilities are $a/n$ and $b/n$, with fixed $a,b>0$. Set $d=(a+(q-1)b)/q$, $\lambda=(a-b)/(qd)$ and $\rho=d\lambda^2$. For $\rho<1$, can any randomized polynomial-time estimator exceed the random-label overlap $1/q$ by a fixed amount with nonvanishing probability, after optimally permuting the labels?

**Status.** The general computational question remains open. This paper proves statements for specific parameter regions, projection degrees and classes of estimators. Its positive-rate examples distinguish weak recovery by exhaustive optimization from recovery in polynomial time.

| Result | Range and implication |
|---|---|
| Unrestricted impossibility | For $\lvert a-b\rvert\le q$, the probability of any fixed improvement over $1/q$ tends to zero for every estimator. We derive the assertion by a tree coupling and the published Gu–Polyanskiy graph-to-tree reduction. |
| Critical degree scale | In a $1/D$ window around KS, cycles give the leading constants for two projected likelihood norms through $D=o(n^{1/3})$. At $D\asymp n^{1/3}$ and $q\ge3$, the limit includes a convergent sum of cubic multigraphs. The binary analogue has an explicit integral at $D\asymp\sqrt n$. |
| Rounded polynomial scores | Strictly below KS, globally bounded pair scores of degree $k=o(n\gamma)$ preclude weak recovery when the planted small-margin and pair-disagreement probabilities vanish. |
| Exact boundary recovery | At $b=0$ the optimal limiting overlap is $1/q+(1-1/q)\theta(a/q)$, for iid or exactly balanced labels. Here $\theta$ is the Poisson branching-process survival probability. |
| Two robust examples | Exhaustive optimization below KS succeeds at $(q,a,b)=(8,1,55)$ and $(64,512,512/9)$. For balanced labels the finite-sample guarantees hold after any $\lfloor n/30\rfloor$ and $\lfloor n/16\rfloor$ edge edits, respectively. An unconditional polynomial-time impossibility result at either example would imply $\mathrm P\ne\mathrm{NP}$. |

## 中文摘要

原题固定社区数 $q\ge5$，要求在 $a,b>0$、$\rho<1$ 时，对所有随机多项式时间算法给出恢复下界。**这一完整命题仍然开放。** 文中推导了适用于任意估计器的子区间 $\lvert a-b\rvert\le q$，覆盖同组连边较多、异组连边较多以及等号情形。

对原题中的 $q\ge5$，临界附近有一个可精确描述的变化。当投影次数 $D=o(n^{1/3})$ 时，单环及互不相交的环决定两个似然范数的首项；当 $D$ 达到 $n^{1/3}$ 量级，由三条路径连接两个顶点的图已经改变首项，所有三度多重图按权重相加给出极限。文中还说明，怎样的取整误差与分数间隔条件足以将次数下界传递到输出的社区划分。

在允许 $b=0$ 的边界模型中，连通分量算法达到所有估计器中的最优渐近正确率。另有两个 $a,b>0$ 的阈值下例子可由穷举恢复。对这两个例子，仍缺少排除全部多项式时间算法的无条件证明。

## Files and reproduction / 文件与复算

| Path | Contents / 内容 |
|---|---|
| [paper/](paper/) | English manuscript, PDF and individual proof sections / 英文论文、PDF 与分节证明 |
| [verification/](verification/) | Exact finite enumerations, kernel coefficients and reference outputs / 有限模型穷举、临界系数与运行输出 |
| [archive/](archive/) | Original problem statement, earlier manuscript and reproducibility supplement / 原题、上一版论文及其复算材料 |
| [SHA256SUMS](SHA256SUMS) | Checksums of the current research files / 本版材料的校验值 |

From the repository root, run the following with Python 3.10+, Node.js 18+ and a LaTeX installation with Latin Modern fonts. The two Python scripts and the JavaScript program use only their standard libraries. 在仓库根目录运行下列命令即可复算和编译。

~~~sh
node verification/verify.cjs
python3 verification/endpoint_exact.py
python3 verification/kernel_checks.py
(cd paper && latexmk -pdf paper.tex)
~~~

The coefficient checks enumerate every graph support on five vertices against all 243 ternary labelings. The endpoint program tests 729 predictions on the six-vertex balanced model. The kernel program independently evaluates the normalized binary norms up to $n=4096$. These finite calculations accompany the analytic proofs.

## Selected references / 主要文献

- E. Abbe and C. Sandon, efficient recovery above KS and information-theoretic recovery below it for some parameters. [Paper](https://arxiv.org/abs/1512.09080)
- J. Banks, C. Moore, J. Neeman and P. Netrapalli, information-theoretic bounds. [COLT 2016](https://proceedings.mlr.press/v49/banks16.html)
- Y. Gu and Y. Polyanskiy, tree reconstruction and its implications for the SBM, Theorem 38. [Communications in Mathematical Physics](https://doi.org/10.1007/s00220-023-04851-1)
- Y. Sohn and A. Wein, estimation lower bounds for low-degree polynomials with planted-law normalization. [Paper](https://arxiv.org/abs/2502.14407)
- J. Ding, Y. Hua, L. Slot and D. Steurer, computational lower bounds under the extended low-degree conjecture. [Paper](https://arxiv.org/abs/2502.15024)
