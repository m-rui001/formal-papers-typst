== 随机过程的连续性修正、可选 $sigma$-代数与投影极限

#definition[Kolmogorov 条件与 Hölder 正则性][
  设 $(Omega, cal(F), P)$ 为概率空间，$E$ 为度量空间，$T$ 为度量空间的子集。称过程 $X : T -> Omega -> E$ 满足指数为 $(p, q)$、常数为 $M$ 的 Kolmogorov 条件，若 $p > 0$、$q > 1$、$M >= 0$，且
  $ integral norm(X_t - X_s)^p dif P <= M d(s, t)^q $
  对一切 $s, t in T$ 成立；只要求上述估计对几乎处处的参数成立时，得到它的几乎处处形式。设 $gamma > 0$。称 $f : T -> E$ 在 $S subset.eq T$ 上 $gamma$-Hölder 连续，若存在 $C >= 0$ 使 $norm(f(s) - f(t)) <= C d(s, t)^gamma$ 对一切 $s, t in S$ 成立；若每个 $t in T$ 都有邻域 $U$ 使 $f$ 在 $U$ 上 $gamma$-Hölder 连续，则称 $f$ 局部 $gamma$-Hölder 连续。
]

这两种正则性对集合包含与指数都向下封闭，局部 $gamma$-Hölder 的映射在紧集上 $gamma$-Hölder，在 $bb(R)_(>= 0)$ 上等价于在每个 $[0, N]$ 上成立。$t |-> t^2$ 局部 $1$-Hölder 而非全局，$(0, infinity)$ 的特征函数不是局部 $1/2$-Hölder 的。

连续性定理的标准工具是二进骨架。对 $a < b$，令 $D_n([a, b])$ 为第 $n$ 层二进点 $a + k 2^(-n) (b - a)$ 组成的集合，并令 $D([a, b]) = union.big_(n in bb(N)) D_n([a, b])$；它可数且在 $[a, b]$ 中稠密。

#lemma[二进链式估计][
  设 $a < b$，$f : [a, b] -> E$。若存在 $C_0 >= 0$ 与 $n_0$，使对一切 $n >= n_0$ 及第 $n$ 层相邻二进点 $t_(n, k)$、$t_(n, k+1)$ 有
  $ norm(f(t_(n, k+1)) - f(t_(n, k))) <= C_0 2^(-n gamma), $
  则 $f$ 在 $D([a, b])$ 上 $gamma$-Hölder 连续。
]

另一条路线是 Garsia–Rodemich–Rumsey 不等式：设 $Psi$ 与 $p$ 在 $[0, infinity)$ 上连续严格递增且在 $0$ 处为零，$Psi -> infinity$，不要求 $Psi$ 凸。若连续轨道 $phi$ 满足
$ integral.double_([a, b]^2) Psi(norm(phi(t) - phi(s)) / p(abs(t - s))) dif s dif t <= B, $
则当 $p$ 在 $(0, infinity)$ 上可微时，
$ norm(phi(t) - phi(s)) <= integral_0^(abs(t - s)) Psi^(-1)(4 B / u^2) p'(u) dif u. $
取 $Psi(x) = x^q$、$p(u) = u^gamma$ 即回到幂函数形式，此时要求 $q > 2 / gamma$；临界情形 $q <= 2 / gamma$ 下右端积分发散。

#theorem[Kolmogorov–Chentsov 连续性定理][
  设 $E$ 为完备度量空间，过程 $X$ 在紧区间 $[a, b]$ 上满足指数为 $(p, q)$ 的 Kolmogorov 条件。则 $X$ 有修正 $Y$，其样本轨道在 $[a, b]$ 上处处连续，并且对每个 $0 < gamma < (q - 1) / p$ 都是 $gamma$-Hölder 连续的；这样的连续修正在不可区分的意义下唯一。当 $E$ 可分时，$Y$ 的各坐标映射可测。
]
#proof[
  第 $n$ 层相邻增量超过阈值 $2^(-n gamma)$ 的概率可和，由 Borel–Cantelli 引理，几乎每条轨道从某层起满足链式估计的假设，因而在二进骨架上一致 Hölder，再由稠密性延拓到整个区间；唯一性来自稠密可数集上几乎处处相等。
]

同一论证适用于 $bb(R)$ 的任意有界子集 $T$：$T$ 上的 Hölder 映射唯一延拓到 $overline(T)$，即得可测的连续修正。在 $d$ 维立方体上把条件加强为 $q > d$，Hölder 指数的范围变为 $0 < gamma < (q - d) / p$；在 $bb(R)^d$ 与 $bb(R)_(>= 0)$ 上拼接各紧集上的修正，得到整体连续且局部 Hölder 的修正。有界性不可省去：$t |-> t^2$ 在整个 $bb(R)$ 上不是 Hölder 的。

下面转向过程的构造。设 $(alpha_i)_(i in I)$ 为可测空间族，对每个有限子集 $J subset.eq I$ 给定 $product_(j in J) alpha_j$ 上的有限测度 $P_J$；若 $J subset.eq K$ 时 $P_J$ 是 $P_K$ 沿坐标限制的像，则称 $(P_J)$ 为投影测度族。柱集生成的环上的内容量由 $P_J$ 给出；在标准 Borel 坐标空间上，或在边缘测度对闭紧集内正则时，它可数可加。

#theorem[Kolmogorov 投影延拓定理][
  设 $(alpha_i)_(i in I)$ 为标准 Borel 空间，$(P_J)$ 为有限测度的投影测度族。则在乘积空间 $product_(i in I) alpha_i$ 上存在唯一测度 $mu$，使对每个有限集 $J subset.eq I$，$mu$ 沿坐标限制的像恰为 $P_J$。
]
#proof[
  柱内容量在柱集半环上可数可加，由 Carathéodory 延拓定理得到 $mu$；投影性保证相容性，柱集生成的 $sigma$-代数上的唯一性由 $pi$-$lambda$ 论证给出。
]

投影极限沿坐标嵌入与子集限制具有函子性。

称 $K : T times T -> bb(R)$ 为协方差核，若每个有限 Gram 矩阵都半正定；此时 $K$ 对称、对角元非负，并满足 $abs(K(s, t))^2 <= K(s, s) K(t, t)$。

#theorem[典范高斯过程][
  设 $m : T -> bb(R)$，$K$ 为 $T$ 上的协方差核。则在路径空间 $T -> bb(R)$ 上存在测度 $mu_(m, K)$，使坐标过程 $(t, omega) |-> omega(t)$ 是均值为 $m$、协方差为 $K$ 的高斯过程；反之，概率空间上可测的高斯过程的路径空间分布由其均值与协方差唯一确定。
]
#proof[
  各有限维高斯边缘构成投影测度族，应用投影延拓定理即可；边缘分布由均值向量与协方差矩阵唯一确定。
]

取 $T = bb(R)_(>= 0)$、$m = 0$、$K(s, t) = op("min")(s, t)$，便得到预布朗运动的坐标分布。预布朗运动 $B$ 的增量 $p$ 阶绝对矩满足
$ integral abs(B_t - B_s)^p dif P = m_p d(s, t)^(p / 2), quad m_p = 2^(p / 2) Gamma((p + 1) / 2) / sqrt(pi), $
于是 Kolmogorov 条件对每个 $p > 0$ 成立，由连续性定理，每个预布朗运动都有处处连续、局部 $gamma$-Hölder（$gamma < 1/2$）的布朗运动修正。带噪声方差 $tau$ 的观测下，条件均值 $m(z) + frac(K(z, x), K(x, x) + tau) (y - m(x))$ 与条件协方差 $K(w, z) - frac(K(w, x) K(x, z), K(x, x) + tau)$ 仍给出路径空间上的高斯后验核，依次更新与批量矩阵公式一致。

最后考虑滤子 $cal(F) = (cal(F)_t)_(t in bb(R)_(>= 0))$。停时射线 $sigma$-代数由一切停时 $tau$ 的闭上射线 $lr(\{ (t, omega) | tau(omega) <= t \})$ 生成；过程对该 $sigma$-代数可测时称为可选的，对可料 $sigma$-代数可测时称为可料的。

#theorem[可选–可料–渐进层次][
  设滤子右连续。则可料 $sigma$-代数含于停时射线 $sigma$-代数，后者与可选 $sigma$-代数相同并含于渐进 $sigma$-代数，停时的随机区间与图像都是可选集。在离散时间 $bb(N)$ 上可选 $sigma$-代数与渐进 $sigma$-代数相同，过程可选当且仅当适应。若 $X$ 是强适应的右连续有左极限过程，则 $X$ 及其左极限过程强可选，跳过程 $Delta X_t = X_t - X_(t-)$ 也强可选。
]
#proof[
  各包含关系通过检验生成元得到：停时射线的指标过程强可选，可料集可由停时射线逼近，可选集在每个有限时段上逐步可测。右连续性保证用振荡停时序列把可选集写成随机区间的可数并；右连续有左极限的轨道在紧时段内的大跳只有有限多个，不连续点至多可数。
]
