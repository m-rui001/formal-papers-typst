== 格点上的离散 Sobolev 理论、遍历变换与原子能量的渐近

设 $N >= 1$。在整数格点 $bb(Z)^N$ 上，两点相邻当且仅当其 $ell^1$ 距离为 $1$；每个顶点恰有 $2N$ 个邻点，所得最近邻图是连通的。对格点函数 $u, v : bb(Z)^N -> bb(R)$，逐点定义离散梯度型与能量如下。

#definition[离散梯度型与 Dirichlet 能量][
  $ Gamma(u, v)(x) = frac(1, 2) sum_(y tilde x) (u(y) - u(x))(v(y) - v(x)) $，$ cal(E)(u) = sum_(x in bb(Z)^N) Gamma(u, u)(x) $，
  离散 Laplace 算子为 $ (Delta u)(x) = sum_(y tilde x) (u(y) - u(x)) $；$H^1(bb(Z)^N)$ 是由平方可和函数连同能量内积构成的完备空间。
]

能量在平移下不变，等于各坐标方向差分平方之和，并被 $4N norm(u)_(ell^2)^2$ 控制。分部积分公式 $ sum_x Gamma(u, v)(x) = sum_x (-Delta u)(x) v(x) $ 对平方可和函数成立；有限区域上则有带边界法向导数项的 Green 恒等式。

#theorem[格点上的离散 Sobolev 与 Gagliardo–Nirenberg 不等式][
  设 $N >= 3$，则对任意 $u in ell^2(bb(Z)^N)$ 有
  $ sum_(x in bb(Z)^N) abs(u(x))^(2N/(N-2)) <= C_N cal(E)(u)^(N/(N-2)) $；
  对任意 $N >= 1$ 有
  $ sum_(x in bb(Z)^N) abs(u(x))^(2+4/N) <= K_N cal(E)(u) (sum_(x in bb(Z)^N) u(x)^2)^(2/N) $。
  这里 $C_N = frac(4 (N-1)^2, N (N-2)^2)$，而 $K_N$ 在 $N = 1, 2$ 时分别等于 $1$ 与 $1/2$，在 $N >= 3$ 时等于 $C_N$。
]

#proof[
  先对有限支撑函数沿每个坐标方向作一维望远镜估计，再用离散 Loomis–Whitney 不等式控制各方向差分的几何平均。能量在 $H^1(bb(Z)^N)$ 中连续，故由稠密性推广到一般平方可和函数。
]

同一方法还给出 $ell^1$ 型的整格点 Sobolev 不等式，其常数是尖锐的；反过来，常值函数说明平方可和性不可省略，且格点上不存在齐次的 $ell^2$ 型 Poincaré 不等式。

重排理论依赖于整数轴的螺旋枚举 $0, 1, -1, 2, -2, dots.h$：其初始段恰为连续区间，并在给定基数下使两集合的最近邻对数达到最大。称非负且每个正超水平集有限的函数为可容许的，一维 Schwarz 重排保持超水平集的基数、$ell^p$ 成员资格与 $ell^p$ 范数，使内积不减，并在螺旋序上单调不增。沿各坐标依次迭代即得高维重排；它保持可容许性，一次迭代即达到对称并且幂等。对称函数在原点取到最大值，且其空间紧嵌入到指标更大的 $ell^q$ 空间。

#theorem[离散 Pólya–Szegő 不等式][
  设 $u in ell^2(bb(Z)^N)$ 非负，$u^*$ 为其迭代离散 Schwarz 重排，则
  $ cal(E)(u^*) <= cal(E)(u) $，且 $norm(u^*)_(ell^2) = norm(u)_(ell^2)$。
]

#proof[
  一维情形中把两个集合换成螺旋初始段不减少最近邻对数，于是对示性函数逐层比较差分平方；一般情形由逐坐标迭代得到。
]

设 $(X, mu)$ 为有限测度空间，$T$ 为保测变换。对可测集 $A$，点 $x$ 的首次返回时间为 $tau_A(x) = inf { n >= 1 : T^n x in A }$，取值于 $bb(N) union {infinity}$；轨道扫掠集为 $union.big_(k >= 0) T^(-k)(A)$。

#theorem[Kac 公式][
  设 $T$ 保持有限测度 $mu$，$A$ 可测。则
  $ integral_A tau_A(x) dif mu = mu(union.big_(k >= 0) T^(-k)(A)) $。
  特别地，若 $T$ 遍历且 $mu(A) > 0$，则右端等于 $mu(X)$。
]

#proof[
  按首次返回时间把扫掠集分层，各层是 $A$ 的原像的不交并，且保测性使每层测度与 $A$ 中相应部分的测度相同，对层数求和即得。
]

遍历时扫掠集为全测度，由返回时间定义的诱导变换在 $A$ 上也保持限制测度并遍历。极大遍历定理断言 $integral_(lr(\{ x : exists n >= 1, S_n f(x) > 0 \})) f dif mu >= 0$；Birkhoff 逐点遍历定理则断言时间平均几乎处处收敛到关于不变 $sigma$ 代数的条件期望，遍历时即为空间平均。

#theorem[遍历性的退相关刻画][
  设 $T$ 保持有限测度 $mu$。则下列条件等价：$T$ 遍历；$ell^2(mu)$ 中 $T$ 的不动向量几乎处处为常数；对任意可测集 $A, B$，
  $ frac(1, n) sum_(k=0)^(n-1) abs( mu(T^(-k)(A) inter B) - frac(mu(A) mu(B), mu(X)) ) -> 0 $；
  任意两个正测度可测集在某个正步迭代下相交。
]

#proof[
  对示性函数应用逐点遍历定理与极大不等式，再由简单函数逼近；反向推论由不变集的指示函数立即得到。
]

强混合蕴含弱混合，弱混合蕴含遍历；弱混合又等价于乘积变换 $T times T$ 遍历。强混合在保测半共轭与直积下封闭，单侧 Bernoulli 移位是其典型例子。

最后考虑非相对论多体库仑体系。库仑核可写成重叠球示性函数的正叠加：当 $x != y$ 时
$ frac(1, norm(x - y)) = frac(1, pi) integral_0^infinity frac(dif r, r^5) integral_(bb(R)^3) bold(1)_(B_r(z))(x) bold(1)_(B_r(z))(y) dif z $，
在 $x = y$ 处两边同为无穷。半经典 Thomas–Fermi 常数为 $C_d^"TF" = 4 pi frac(d, d+2) Gamma(1 + d/2)^(2/d)$，它来自相空间单位球积分的精确求值与尺度优化，。

多体波函数取自位置与自旋乘积空间上的反对称闭子空间。多电子库仑算子的核心由光滑紧支撑反对称函数组成，它有下界 $-2 Z^2 N$，其 Friedrichs 扩张给出自伴的原子 Hamiltonian。对正迹类单体密度矩阵 $gamma$，单体密度 $rho_gamma(x) = sum_n lambda_n abs(phi_n(x))^2$ 与谱分解的选取无关，其积分为 $gamma$ 的迹范数，而动能由动量空间密度给出：$"Tr"(-Delta gamma) = integral norm(p)^2 rho_(hat(gamma))(p) dif p$。

Hoffmann–Ostenhof 不等式断言
$ integral_(bb(R)^3) norm(nabla sqrt(rho_gamma))^2 dif x <= "Tr"(-Delta gamma) $，
且当 $gamma$ 是到非负实函数上的秩一投影时取等。Hartree–Fock 泛函与 Müller 泛函在粒子数不超过 $N$ 的可容许密度矩阵类上都有统一下界 $-(4 Z^2 + 2) N$。氢原子的 Thomas–Fermi 基态能量严格为负。

#theorem[中性原子基态能量的三阶渐近][
  固定自旋重数 $q >= 1$，设 $E_"Q"(q, Z)$、$E_"HF"(q, Z)$ 与 $E_"M"(q, Z)$ 分别为量子、Hartree–Fock 与 Müller 的中性原子基态能量。则当 $Z -> infinity$ 时
  $ E_"Q"(q, Z) = E_"FS"(q, Z) + o(Z^(5/3)) $，其中
  $ E_"FS"(q, Z) = (q/2)^(2/3) e_"TF" Z^(7/3) + frac(q, 4) Z^2 - frac(9 + q, 11) (q/2)^(1/3) c_"S" Z^(5/3) $；
  并且这三个基态能量两两相差 $o(Z^(5/3))$。
]

#proof[
  下界来自 Fefferman–Seco 的三阶渐近估计，上界来自变分原理与 Hardy 型估计；Müller 泛函对 Hartree–Fock 泛函的夹逼给出后一结论。
]

当 $q = 2$ 时回到 $e_"TF" Z^(7/3) + frac(1, 2) Z^2 - c_"S" Z^(5/3)$；$Z = 0$ 时两端取等，参数为正这一条件是尖锐的。
