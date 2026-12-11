== 振荡积分估计、Schauder 框架与扇形算子演算

#definition[振荡积分][设 $E$ 为复赋范空间，$phi : bb(R) -> bb(R)$ 为实值相位，$psi : bb(R) -> E$ 为振幅。称
$ I(xi) = integral_a^b e^(i xi phi(x)) psi(x) dif x $
为相位 $phi$、振幅 $psi$ 在区间 $[a, b]$ 上的振荡积分。]

相位非退化时，振荡积分随频率衰减，衰减阶由最低阶的非退化导数决定。

#theorem[Van der Corput 估计][设 $xi != 0$。若 $phi$ 在 $[a, b]$ 上二阶连续可微且 $abs(phi'(x)) >= m > 0$，则
$ norm(I(xi)) <= C m^(-1) abs(xi)^(-1) norm(psi)_infinity $；
若 $abs(phi''(x)) >= mu > 0$，则衰减阶为 $abs(xi)^(-1/2)$。一般地，若 $phi$ 为 $C^k$ 且第 $k$ 阶导数满足 $abs(phi^((k))(x)) >= mu$，则衰减阶为 $abs(xi)^(-1/k)$。]

#proof[一阶情形对相位作分部积分并利用 $abs(phi')$ 的下界；高阶情形反复分部积分，直至归结为二阶导数的情形。向量值振幅只需将纯相位积分的子区间估计与 $psi$ 的一阶导数控制结合起来。]

作为应用，一维频带化色散核
$ K(t, x) = integral_a^b e^(i (t omega(xi) + x xi)) psi(xi) dif xi $
在群速度导数一致非零时对 $x$ 一致地满足 $norm(K(t, x)) <= C abs(t)^(-1/2)$。平直相位 $phi = 0$ 时积分恒不衰减，说明曲率假设不可省。

#definition[Schauder 框架][设 $bb(K)$ 为非平凡赋范域，$E$ 为其上的赋范空间。对 $E$ 中的序列 $(a_n)$ 与连续对偶中的序列 $(b_n^*)$，令 $S_n x = sum_(k < n) b_k^*(x) a_k$。若对每个 $x in E$ 有 $S_n x -> x$，则称 $(a_n, b_n^*)$ 为 $E$ 的 Schauder 框架；若级数 $sum_n b_n^*(x) a_n$ 无条件收敛于 $x$，则称为无条件 Schauder 框架。]

#theorem[框架的基本性质][设 $E$ 完备，$(a_n, b_n^*)$ 为 Schauder 框架。则部分和算子范数一致有界，框架常数 $K = sup_n norm(S_n)$ 满足 $K >= 1$；框架向量的闭线性张成等于 $E$，从而 $E$ 可分。若部分和逐点收敛到连续线性同构 $S$，则 $(S^(-1) a_n, b_n^*)$ 以及把对偶序列与 $S^(-1)$ 复合所得的序列都是 Schauder 框架；在完备空间上，这一条件也等价于部分和逐点收敛到某个双射。]

#proof[一致有界性由 Banach–Steinhaus 定理给出；张成性由部分和的极限落在闭线性张成之中得到；同构搬运则是把 $S^(-1) S_n x -> x$ 改写为新的展开式。]

局部化核 $(1 + abs(x - y))^(-s)$ 的行和由常数 $C_s = 2 sum_(k >= 0) (k + 1)^(-s)$ 控制：该级数在 $s > 1$ 时收敛，在 $s <= 1$ 时发散；对 $delta$-分离集 $Q$，有 $sum_(n in Q, n != m) (1 + abs(n - m))^(-s) <= C_s / delta^s$。若一对 $(a_n, b_n^*)$ 满足 $abs(b_n^*(a_n)) >= c > 0$ 且 $abs(b_n^*(a_m)) <= A (1 + abs(n - m))^(-s)$，则称之内蕴局部化；此时它可分成有限多个对角占优子族，因此内蕴局部化的有界下界近似 Schauder 框架是近似 Riesz 序列，而一般框架则未必如此。按 $l^p$ 分析与合成算子的有界性与双射性，可依次定义 $p$-近似 Bessel 对、$p$-近似 Schauder 框架、$p$-近似 Riesz 基与 $p$-正交规范基。在 Hilbert 空间中，若无条件 Schauder 框架的两族向量范数都有正下界，则它们各自成为 Hilbert 框架。

#definition[扇形算子][设 $X$ 为复赋范空间，$A$ 为闭稠定线性算子。称 $A$ 为角 $omega in [0, pi)$ 的扇形算子，若其谱含于闭扇形 $overline(Sigma)_omega = lr(\{0\} union \{ z in bb(C) | abs(arg z) <= omega \})$，且对每个 $omega < theta < pi$，在闭扇形 $overline(Sigma)_theta$ 之外有 $norm(z R(z, A)) <= K_theta$。]

#theorem[遍历分解与对偶][设 $A$ 为复 Banach 空间 $X$ 上角 $omega$ 的扇形算子。则 $op("ker") A$ 与 $overline(op("ran") A)$ 的交为 $\{0\}$；若 $X$ 自反，则 $X = op("ker") A plus.o overline(op("ran") A)$，且 $A$ 单射当且仅当其值域稠密。在 Hilbert 空间中，伴随 $A^dagger$ 仍是同角的扇形算子；在自反 Banach 空间中，反双对偶伴随 $A^*$ 亦然。]

#proof[负实轴上的归一化预解式 $-t(-t - A)^(-1)$ 在 $t -> infinity$ 时强收敛于恒等算子，在 $t -> 0^+$ 时于 $overline(op("ran") A)$ 上强收敛于 $0$；自反性保证两个闭子空间之和为全空间。对偶的结论由预解式的伴随关系得到。]

记 $Sigma_theta$ 为开扇形，$H^infinity_0(Sigma_theta)$ 为其中在 $0$ 与 $infinity$ 两处以多项式速率衰减的全纯函数构成的理想。取 $omega < gamma < theta$，沿扇形边界 $Gamma_gamma$ 的 Dunford 积分
$ f(A) = (2 pi i)^(-1) integral_(Gamma_gamma) f(z) R(z, A) dif z $
与角度无关，并与限制到较窄扇形相容，满足乘法性 $(f g)(A) = f(A) g(A)$。把它扩张到含单位元的子代数 $H^infinity_0(Sigma_theta) plus.o "span" lr(\{1, R_(-1)\})$，扩张演算把预解式符号映为算子预解式；$A$ 具有有界 $H^infinity(Sigma_theta)$ 演算当且仅当该扩张演算连续。

#theorem[解析半群与扇形生成元][设 $S$ 为复 Banach 空间上的复线性 $C_0$-半群，$G$ 为其复生成元，$0 <= omega < pi/2$。则 $-G$ 为角 $omega$ 的扇形算子当且仅当 $S$ 有界且可延拓为开扇形 $Sigma_(pi/2 - omega)$ 上的有界全纯算子族；特别地，$S$ 为有界解析半群当且仅当 $-G$ 为某个角 $omega in (0, pi/2)$ 的扇形算子。]

#proof[扇形一侧由 Dunford–Hankel 轮廓积分构造 $e^(-z A)$：它在 $Sigma_(pi/2 - gamma)$ 上全纯，在较小扇形上一致有界，在 $0^+$ 处强连续，并满足生成元方程。反向则由解析延拓的 Cauchy 估计与半群律推出预解式的扇形界。]

沿轮廓积分求导可得热单项式演算恒等式 $G_k(z A) x = (-z)^k frac(d^k, d z^k)(e^(-z A) x)$，其中 $G_k(z) = z^k e^(-z)$；相应地，有界解析半群满足抛物光滑化估计 $t norm(G S(t)) <= M$。在迭代定义域空间 $D_k(G)$（赋以图范数 $sum_(j=0)^k norm(G^j x)$）中，轨道 $t |-> S(t) x$ 属于 $C^(k-j)([0, infinity), D_j(G))$。虚轴上的预解式界 $norm(omega R(i omega, G)) <= K$ 则给出有界解析性的判别；扩张符号在 $bb(C) union \{infinity\}$ 上的取值与无界 Fredholm 谱、扩张本质谱一起，统一了预解式的谱映射与 $infinity$ 处的性态。
