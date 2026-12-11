== 覆盖论证、密度拓扑与近似微积分

设 $(X, d)$ 为伪度量空间，其上赋有 $sigma$-代数与测度 $mu$，闭球记为 $overline(B)(x, r)$。

#definition[加倍测度][称 $mu$ 为闭球加倍测度，若存在常数 $gamma >= 1$，使对一切 $x in X$ 与 $r > 0$ 都有
$ 0 < mu(overline(B)(x, r)) < infinity, quad mu(overline(B)(x, 2r)) <= gamma mu(overline(B)(x, r)). $
若上式只在每个 $x$ 的某个小尺度范围内成立，则称 $mu$ 局部加倍；称 $mu$ 渐近加倍，若对 $mu$-几乎处处的 $x$ 有
$ lim sup_(r -> 0) mu(overline(B)(x, 2r)) / mu(overline(B)(x, r)) < infinity. $]

迭代加倍不等式给出二进尺度上的体积增长与球心平移估计。加倍测度是 $sigma$-有限且 Borel 正则的，并迫使 $X$ 可分、第二可数；有限维实赋范空间上的 Haar 测度即其例。球测度的半连续性是覆盖论证的技术基础：$mu(B(x, r))$ 联合下半连续，$mu(overline(B)(x, r))$ 联合上半连续且关于半径右连续。由此可知局部加倍轨迹为闭集，严格的下幂增长轨迹为 $G_delta$ 集。

#theorem[闭球 Lebesgue 密度定理][设 $mu$ 是渐近加倍的 Borel 测度，且在闭球上有限。则对任意子集 $S subset X$，$mu$-几乎处处的 $x in S$ 满足
$ lim_(r -> 0) mu(overline(B)(x, r) inter S) / mu(overline(B)(x, r)) = 1. $]

#proof[把 $X$ 分解为可数个闭的局部加倍片；在每一片上，半径 $r$ 的闭球可被至多 $M^4$ 个半径 $r/2$ 的闭球覆盖，迭代后得到任意相对尺度下的覆盖数估计，再配合 Vitali 型选取即得结论。]

#corollary[密度拓扑][设 $mu$ 满足闭球 Lebesgue 密度性质。称零可测集 $U$ 为密度开集，若 $U$ 中每一点都是 $U$ 沿闭球的密度 $1$ 点。在 $sigma$-有限假设下密度开集对任意并封闭，因而构成细于度量拓扑的密度拓扑。该拓扑是 Baire 的，其无处稠密集恰为零测集。]

#theorem[闭球平均与极大算子][记
$ A_r f(x) = 1 / mu(overline(B)(x, r)) integral_(overline(B)(x, r)) f dif mu. $
在闭球加倍测度下，对 $1 <= p < infinity$ 有 $norm(A_r f)_(L^p(mu)) <= gamma^(1/p) norm(f)_(L^p(mu))$；若测度还 Borel 正则，则对 $f in L^p$ 有 $A_r f -> f$ 几乎处处并在 $L^p$ 中收敛。中心闭球极大算子
$ M f(x) = sup_(r > 0) 1 / mu(overline(B)(x, r)) integral_(overline(B)(x, r)) norm(f) dif mu $
在第二可数度量空间上满足与测度无关的弱型 (1,1) 不等式 $mu(lr(\{ x | M f(x) > t \})) <= N integral norm(f) dif mu / t$，并对 $1 < p < infinity$ 满足强型 (p,p) 估计，常数只依赖于几何重数 $N$ 与 $p$。]

#proof[弱型估计来自半径有界的两测度 Besicovitch 覆盖不等式，强型估计由弱型估计与分层截断得到；加倍情形下则把闭球按二进尺度分解并用加倍性控制相邻尺度的重叠。强型 (1,1) 不可期待：$[0, 1]$ 的特征函数属于 $L^1(bb(R))$，其闭球极大函数却有无穷的 $L^1$ 范数。]

超度量空间中，任意半径有界的闭球族都能抽出两两不交的子族，其 $tau$-扩大仍覆盖原来的并，故局部有限 Borel 测度的微分定理与密度定理无需加倍性。定量 Besicovitch 性质由重数界 $N$ 刻画：有限维实赋范空间满足它，无穷维 Hilbert 空间 $ell^2$ 则对任何有限 $N$ 都不满足。

称 $f : X -> Y$ 在 $x$ 处有 $mu$-近似极限 $y$，若对 $y$ 的每个邻域 $V$，集合 $lr(\{ z | f(z) in.not V \})$ 在 $x$ 处沿闭球的密度为零；近似极限等于 $f(x)$ 时称 $f$ 在 $x$ 处近似连续。Hausdorff 目标空间中近似极限唯一，并对局部几乎处处相等、连续后复合与乘积映射相容。

#theorem[Denjoy–Stepanov 定理][设 $X$ 为第二可数的 Besicovitch 度量空间，$mu$ 为其上局部有限的 Borel 测度，$Y$ 为度量空间。则每个 $mu$-几乎处处可测的映射 $f : X -> Y$ 在 $mu$-几乎处处近似连续。一致局部加倍的局部有限测度下结论同样成立。]

#proof[由密度定理，开集的原像在去掉一个零测集后是密度开集；逐点应用 Lusin–Menchoff 的密度开邻域刻画即可。]

闭球 Lebesgue 点蕴含近似连续性，反之需局部有界性：在二进区间上高度为 $4^(n+1)$ 的尖峰函数属于 $L^1(bb(R))$，在 $0$ 处近似连续，但 $0$ 不是它的闭球 Lebesgue 点。

称 $f : E -> F$ 在 $x$ 处近似可微，导数为 $L$，若对每个 $epsilon > 0$，集合 $lr(\{ y | norm(f(y) - f(x) - L(y - x)) <= epsilon norm(y - x) \})$ 在 $x$ 处密度为 $1$。

#theorem[Whitney 逼近定理与面积公式][设 $U$ 为欧氏空间中的开集，$f$ 为几乎处处强可测映射。则 $f$ 在 $U$ 上几乎处处近似可微，当且仅当对每个 $epsilon > 0$ 存在 $g in C^1$，使 $f$ 与 $g$、$f$ 的近似导数与 $g$ 的导数在一个测度小于 $epsilon$ 的集合之外一致。此外，若 $Phi$ 在 $U$ 上几乎处处近似可微，则对非负可测函数 $h$ 有
$ integral_U abs(op("det") D Phi(x)) h(Phi(x)) dif x = integral_(Phi(U)) h(y) N(Phi, y) dif y, $
其中 $N(Phi, y)$ 为纤维 $Phi^(-1)(y)$ 的基数。]

#proof[紧集上的 Whitney $C^1$ 延拓定理由二进分解与光滑单位分解给出，与 Lusin 度量的完备性结合即得逼近定理。面积公式把 $U$ 分解为可数个近似可微的单射 $C^1$ 片，在每片上应用经典换元公式后求和；不满足 Lusin 条件 (N) 的映射可在零测集上重新定义而保持近似导数。]

覆盖论证还有若干应用。若 $mu$ 在 $K$ 上局部加倍、$mu(X without K) = 0$，且零可测集 $E$ 在 $K$ 的每一点处沿闭球的下密度一致不小于 $c > 0$，则 $mu(E) = mu(X)$。称 $E$ 对加倍测度为薄集，若 $X$ 上每个闭球加倍测度都使它为零测集；一致多孔集、真线性子空间与 Lipschitz 函数的图都是薄集，非空开集都是胖集。Kleinbock–Wang 定理给出 $[0, 1]^d$ 上矩形上极限集具有全测度的充分条件：中心集序列对半径序列局部遍在，且 $sum_k product_i psi_k(i) / rho_k(i)$ 发散。若以 $A$ 中点为中心的闭 $epsilon$-球测度至多为 $M$，则 $mu(A) <= N_epsilon(A) M$。
