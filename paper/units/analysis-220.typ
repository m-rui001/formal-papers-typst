== 亚纯函数差分域与相空间上的辛表示

设 $cal(M)(bb(C))$ 为复平面上的亚纯函数域。对每个步长 $c in bb(C)$，平移 $z arrow.r.bar z + c$ 是双全纯映射，拉回给出 $bb(C)$-代数自同构 $T_c$，并满足 $T_c T_d = T_(c+d)$。由此得到差分算子 $Delta_c = T_c - upright("id")$、移位比 $Q_c(f) = T_c f / f$ 与对数差分 $L_c(f) = Delta_c f / f$。对 $c != 0$，伸缩 $z arrow.r.bar c z$ 同样诱导代数自同构，并把 $T_c$ 交织为单位步长平移 $T_1$。

#definition[周期子域与有理函数嵌入][
固定 $c in bb(C)$，周期子域是不动点域
$ cal(P)_c = lr(\{ f in cal(M)(bb(C)) | T_c f = f \}) $。
坐标函数 $z_cal(M)(z) = z$ 属于 $cal(M)(bb(C))$，而代入给出典范的代数嵌入
$ iota : bb(C)(X) arrow.r.hook cal(M)(bb(C)) $。
]

#theorem[周期子域上的线性无关与一阶差分方程][
设 $c != 0$。
(1) 有限组 $f_0, dots, f_(n-1) in cal(M)(bb(C))$ 的 Casorati 行列式非零，当且仅当它们在 $cal(P)_c$ 上线性无关。因此 $m$ 阶齐次线性差分方程的解空间在 $cal(P)_c$ 上的维数不超过 $m$，并且等于 $m$ 当且仅当其中有 $m$ 个解的 Casorati 行列式非零。
(2) 乘法差分方程 $T_1 f = z_cal(M) f$ 的亚纯解恰为 $f = p Gamma_cal(M)$，其中 $p in cal(P)_1$ 且由 $f$ 唯一确定；这里 $Gamma_cal(M)$ 为 Euler 的 Gamma 函数在亚纯函数域中的元素，满足 $T_1 Gamma_cal(M) = z_cal(M) Gamma_cal(M)$。特别地，$Gamma_cal(M)$ 不是有理函数。
(3) 对任意非零多项式 $P in bb(C)[X]$ 与任意非零有理函数 $R in bb(C)(X)$，存在单位 $u in cal(M)(bb(C))^times$ 分别满足 $T_1 u = P(z_cal(M)) u$ 与 $T_1 u = iota(R) u$；一般步长的情形由伸缩得到。
]

#proof[Casorati 行列式是系数在周期子域中的线性递推的 Wronski 型行列式，按最后一列展开即得线性无关的判别，维数界随之而来。乘法方程的解由商 $f / Gamma_cal(M)$ 的周期性读出；秩一情形则借助平移 Gamma 函数的有限乘积逐因子地构造单位解。]

记 $N(r, f)$、$m(r, f)$ 与 $T(r, f) = m(r, f) + N(r, f)$ 分别为亚纯函数 $f$ 的极点计数函数、迫近函数与 Nevanlinna 特征函数。称 $f$ 的增长级不超过 $sigma$，若对每个 $sigma' > sigma$ 都有 $T(r, f) = O(r^(sigma'))$；其增长级 $rho(f)$ 是所有这类非负指数的下确界，取值于 $[0, infinity]$。

#theorem[特征函数的平移、复合与增长级][
设 $f : bb(C) -> bb(C)$ 亚纯。
(1) 若 $f$ 不在离散集之外为常数，则存在常数 $C$ 使 $log r - C <= T(r, f)$ 对一切 $r >= 1$ 成立，特别地 $T(r, f) -> infinity$；反之，$T(dot, f) = O(1)$ 当且仅当 $f$ 在某个离散集之外为常数。
(2) 设 $P, Q in bb(C)[X]$ 非零且互素。若 $Q(f)$ 在每一点具有有限亚纯阶，则
$ T(r, (P(f)) / (Q(f))) = max(op("deg") P, op("deg") Q) T(r, f) + O(1) $；
当 $f$ 非常数时该有限阶条件自动成立。多项式情形有精确的极点计数恒等式 $N(r, P(f)) = op("deg") P · N(r, f)$。
(3) 给定步长 $c$ 与 $lambda > 1$，令 $r_0 = max(1, frac(2 lambda - 1, lambda - 1) norm(c))$。则当 $r >= r_0$ 时，平移函数 $z arrow.r.bar f(z + c)$ 的计数函数与特征函数都被 $f$ 在半径 $lambda r$ 处的相应函数控制，常数只依赖于 $lambda$ 与 $c$；多重差分与迭代单步差分也有相应的最终估计。
(4) 增长级在平移下不变：$rho(f(z + c)) = rho(f)$，而差分、对数差分与多重差分的增长级均不超过 $rho(f)$。对整函数，Nevanlinna 增长级与最大模增长级等价，并由 Poisson--Jensen 内点最大不等式给出：$log^+ norm(f(w)) <= frac(R + norm(w), R - norm(w)) T(R, f)$，其中 $R > norm(w)$。若 $f$ 为有限增长级且满足自治差分 Riccati 方程 $f(z + c) = P(f(z)) / Q(f(z))$，其中 $P, Q$ 互素且 $max(op("deg") P, op("deg") Q) >= 2$，则 $f$ 必为有理函数。
]

以下设 $E = bb(R)^iota$ 为有限维实欧氏空间，$cal(S)(E)$、$L^p(E)$ 与 $cal(S)'(E)$ 分别为其上的 Schwartz 空间、Lebesgue 空间与缓增分布空间。二次 chirp 乘子 $gamma_C(t) = exp(pi i lr(chevron.l t, C t chevron.r))$（$C$ 为实矩阵）模长恒为 $1$，且各阶导数具有多项式增长，故逐点乘法给出 $cal(S)(E)$ 的连续线性自同构与 $L^2(E)$ 的等距自同构；它与 Fourier 变换复合即得上剪切生成元。

#definition[相空间与对称时频平移][
相空间 $E times E$ 的元素记作 $z = (x, omega)$，其标准辛形式为
$ [z_1, z_2] = lr(chevron.l x_1, omega_2 chevron.r) - lr(chevron.l omega_1, x_2 chevron.r) $；
实线性映射为辛的，当且仅当它保持该形式。设 $M_omega$ 为乘以调制特征 $t arrow.r.bar exp(2 pi i lr(chevron.l omega, t chevron.r))$ 的算子，$T_x$ 为平移 $f(t) arrow.r.bar f(t - x)$，则对称时频平移
$ rho(x, omega) = T_(x/2) M_omega T_(x/2) $
在 $cal(S)(E)$、$L^p(E)$（$1 <= p <= infinity$）与 $cal(S)'(E)$ 上分别给出自同构，并满足射影合成律
$ rho(z_1 + z_2) = exp(pi i [z_1, z_2]) rho(z_1) rho(z_2) $。
]

#theorem[缓增分布的核定理与不变分布][
设 $E_1, E_2, E_3$ 为有限维实内积空间。Schwartz 空间上的张量积 $f times.o g$，即 $(f times.o g)(z_1, z_2) = f(z_1) g(z_2)$，是双连续的，其线性扩张给出完备射影张量积 $cal(S)(E_1) times.o cal(S)(E_2)$ 与 $cal(S)(E_1 times E_2)$ 之间的拓扑同构，且初等张量的线性张成在右端稠密；$L^2$ 情形有相应的张量积，范数满足 $norm(f times.o g) = norm(f) norm(g)$。进一步，弱星连续的线性算子 $cal(S)(E_1) -> cal(S)'(E_2)$ 与缓增分布 $cal(S)'(E_1 times E_2)$ 典范地线性同构，而分别弱星连续的双线性映射 $cal(S)(E_1) times cal(S)(E_2) -> cal(S)'(E_3)$ 由唯一的缓增分布核表示。平移不变的缓增分布恰为 Lebesgue 测度的标量倍，调制不变的缓增分布恰为原点处 Dirac 分布的标量倍。
]

#theorem[不可约性与 metaplectic 算子][
设 $E$ 非平凡。
(1) 对任意非零 $F_0 in cal(S)(E)$，轨道 $lr(\{ rho(z) F_0 | z in E times E \})$ 的线性张成在 $cal(S)(E)$ 中稠密，在 $L^2(E)$ 中的像按范数稠密；特别地，当 $1 <= p < infinity$ 时不存在非零的 $L^p$ 特征分布。
(2) 与所有 $rho(z)$ 交换的连续线性算子 $cal(S)(E) -> cal(S)'(E)$ 是典范嵌入的标量倍；$L^2(E)$ 上与所有 $rho(z)$ 交换的线性等距自同构是单位模标量的倍数。
(3) 对每个实辛矩阵 $A$，存在相容的 metaplectic 算子 $hat(A)$，分别是 $cal(S)(E)$ 的连续线性自同构、$L^2(E)$ 的线性等距自同构与 $cal(S)'(E)$ 的自同构，满足 $hat(A) rho(z) hat(A)^(-1) = rho(A z)$；当 $A$ 不是恒等矩阵时这些算子均非平凡。
]

#proof[二次 chirp 乘子、Fourier 变换与上剪切生成元分别与下剪切、旋转与上剪切等辛变换相交织；任一辛矩阵可分解为五个辛剪切的乘积，逐个复合即得 $hat(A)$，交织关系沿复合传递。轨道稠密性则由射影合成律以及 Fourier 变换把平移变为调制、把调制变为平移得到。]
