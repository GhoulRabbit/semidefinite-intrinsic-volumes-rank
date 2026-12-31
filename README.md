# Intrinsic volumes of semidefinite cones and the spectrum of a random optimizer

Zirun Nie · Qiuzhen College, Tsinghua University · Version 1.0, 31 December 2026

[Paper](https://ghoulrabbit.github.io/semidefinite-intrinsic-volumes-rank/paper.pdf) · [Repository PDF](paper.pdf) · [Source](paper.tex) · [Paper page](https://ghoulrabbit.github.io/semidefinite-intrinsic-volumes-rank/) · [Version 1.0](https://github.com/GhoulRabbit/semidefinite-intrinsic-volumes-rank/tree/v1.0)

[VERIFICATION.md](VERIFICATION.md) · [checks.txt](checks.txt) · [verify.py](verify.py)

In [two conjectures from 2018](https://github.com/damelunx/symconivol/blob/1b6aa053ac87bae72be92113d57889aa7245c735/vignettes/curv_meas.Rmd#L1289-L1311), Dennis Amelunxen asked how the curvature measures of a semidefinite cone concentrate when either the rank or the dimension index is fixed. [Theorem 9.1](paper.pdf#page=27) proves the conjecture for Leigh’s curve and replaces the other proposed curve by an explicit one. No adjustment of the fitted constant gives the correct rank curve for all constraint fractions.

## Rank and spectrum in a Gaussian semidefinite program

Take independent standard Gaussian data in the real Euclidean space of real symmetric, complex Hermitian or quaternionic Hermitian matrices and an independent standard Gaussian right-hand side. Maximize a linear objective over the positive semidefinite cone under $m$ linear equality constraints. Write $\beta=1,2,4$ respectively and $d=n+\beta n(n-1)/2$.

Suppose $m/d\to p\in(0,1)$ and condition on attainment of a finite optimum. [Theorem 1.1](paper.pdf#page=2) shows that the fraction of positive eigenvalues of the optimizer concentrates exponentially at $\theta/\pi$. With $u=\sin\theta$, $t=\cos\theta$, the angle is the unique solution in $(0,\pi)$ of

$$
p=\frac{(u+t(\pi-\theta))((1+2t^2)\theta-3ut)}{\pi u^3}.
$$

The same theorem gives the full limiting spectrum after Frobenius normalization. [Theorem 8.1](paper.pdf#page=25) proves a conditional central limit theorem for smooth linear spectral statistics and identifies the covariance adjustment caused by fixing the dimension index.

## Intrinsic volumes and rank-stratified Mehta integrals

[Amelunxen and Bürgisser](https://arxiv.org/pdf/1205.1863v1#page=2) asked for the asymptotics of the Mehta integrals in their formulas. [Theorem 1.2](paper.pdf#page=3) gives the limiting log moment generating function of the intrinsic volumes and a relative saddle point equivalent. [Theorem 6.1](paper.pdf#page=16) gives the exponential rate for every feasible sequence of normalized rank-stratified integrals, including the two Pataki boundaries. [Theorem 7.1](paper.pdf#page=18) gives a relative equivalent throughout the open proportional region, covering sequences in which the two spectral intervals meet. The general saddle point formulas retain a finite partition function. The next results replace it with a deterministic expression on several parts of this region.

[Corollary 5.2](paper.pdf#page=15) proves the [orthant comparison proposed in the N122 working notes](https://github.com/paatai/nazarov-problems/blob/8abd88bf7e698958e2afd8e67dc9e24935ae2c0b/targets/constant-width-minimal/SKETCH.md#L93) for all sufficiently large semidefinite cones, simultaneously for every nonnegative argument. Strict inequality holds except at one.

## Relative asymptotics and local limits

For a fixed number $m\ge1$ of equations, [Theorem 10.1](paper.pdf#page=30) gives the attainment probability as an explicit multiple of $n^{3m/2}v_0$ to relative error tending to zero, where $v_0$ is the solid angle of the cone. Every fixed rank $l\ge1$ with $l+\beta l(l-1)/2\le m$ has positive limiting conditional probability. The list of normalized positive eigenvalues converges in total variation to an explicit mixture.

[Theorem 11.1](paper.pdf#page=34) evaluates the half-line Gaussian normalizations, including the solid angle, by gamma products and one-dimensional integrals. For limiting rank fraction $0<\alpha<1$, [Theorem 12.1](paper.pdf#page=38) removes the finite matrix partition function whenever the limiting dimension fraction differs from $p(\pi\alpha)$. This includes both Pataki boundaries and every approach to either boundary. [Corollary 12.5](paper.pdf#page=47) gives a simpler formula up to $o(n^{4/3})$ lattice steps from the boundary. [Theorem 12.6](paper.pdf#page=48) treats a range of sparse ranks.

At the center, [Theorem 13.3](paper.pdf#page=51) gives a uniform joint local normal limit for the dimension index and the rank. In particular, when $m=d/2+O(\sqrt d)$, the optimizer rank conditioned on attainment is asymptotically normal with center $n/2$ and scale $\sqrt{\log n/(\beta\pi^2)}$, also at individual lattice points.

[Theorem 13.4](paper.pdf#page=52) proves a discrete midpoint inequality for cumulative particle counts for every $\beta>0$ and arbitrary one-particle weights. It gives multivariate local versions of known count central limit theorems for real-line and circular ensembles.


**Search terms**　Gaussian semidefinite programming, optimal rank, Leigh’s curve, Pataki inequalities, intrinsic volumes of symmetric cones, index-normalized curvature measures, dimension-normalized curvature measures, two-cut log gas, Mehta integral, 半正定锥的内蕴体积，随机半正定规划最优解的秩，曲率测度，秩分布，特征值分布。

## Reproduction

Run `xelatex -no-shell-escape -interaction=nonstopmode -halt-on-error paper.tex` three times with Times New Roman and TeX Gyre Termes Math installed. Run `python verify.py` with Python 3.11 or later. The program uses the standard library. It checks finite formulas and limiting identities. The proofs are in the manuscript.

## 半正定锥的内蕴体积与随机优化解的谱

Amelunxen 在 2018 年对半正定锥的同一张曲率测度表提出两条极限曲线猜想。固定秩时，Leigh 曲线正确。固定约束数时，原拟合式中取任何常数都无法给出整条极限曲线。对实、复和四元数高斯仿射半正定规划，设条件为有限最优解存在，若约束数与实维数之比趋于 p∈(0,1)，则秩占矩阵阶数的比例指数集中在 θ/π，θ 由公式 (1.2) 唯一确定。本文还求出归一化特征值极限分布及光滑谱统计的条件高斯波动。对 Amelunxen–Bürgisser 公式中的每个非零归一化分秩 Mehta 积分，给出指数渐近，在 Pataki 区域内部给出保留有限配分函数的相对误差趋零的鞍点公式。对极限秩比例在 (0,1) 中且离开临界曲线的序列，含两条 Pataki 边界，可进一步消去有限矩阵配分函数。固定 m 个约束时，最优解存在概率与锥立体角之比渐近于显式常数乘 n^(3m/2)。在中央区域给出秩和维数指标的联合格点局部极限定理。对任意 β&gt;0 的直线与圆周对数气体，还证明了累积计数的离散中点不等式。

## Citation

Zirun Nie. Intrinsic volumes of semidefinite cones and the spectrum of a random optimizer. Preprint, version 1.0, 31 December 2026. https://github.com/GhoulRabbit/semidefinite-intrinsic-volumes-rank/tree/v1.0

[Citation file](CITATION.cff) · [File checksums](SHA256SUMS)

```bibtex
@unpublished{Nie2026Semidefinite,
  author = {Nie, Zirun},
  title = {Intrinsic volumes of semidefinite cones and the spectrum of a random optimizer},
  year = {2026},
  note = {Preprint, version 1.0, 31 December 2026},
  url = {https://github.com/GhoulRabbit/semidefinite-intrinsic-volumes-rank/tree/v1.0}
}
```
