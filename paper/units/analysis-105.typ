== 椭圆型方程的先验估计与 Dirichlet 可解性

设 $Omega subset.eq bb(R)^n$（$n >= 1$）为有界开集。给定矩阵值函数 $a = (a_(i j))$、向量值函数 $b$ 与标量函数 $c$，考虑非散度型算子
$ L u = sum_(i,j) a_(i j)(x) partial_i partial_j u + sum_i b_i(x) partial_i u + c(x) u. $
称 $L$ 在 $Omega$ 上一致椭圆，若存在常数 $0 < lambda <= Lambda$，使对几乎处处的 $x in Omega$ 及一切 $xi in bb(R)^n$ 都有
$ lambda norm(xi)^2 <= sum_(i,j) a_(i j)(x) xi_i xi_j <= Lambda norm(xi)^2. $

#definition[零迹空间][对 $1 < p < infinity$，记
$ X_p(Omega) = W^(2,p)(Omega) inter W_0^(1,p)(Omega), $
即二阶弱导数属于 $L^p(Omega)$、且一阶部分具有零迹的函数所成的空间。它是 $W^(2,p)(Omega)$ 的闭子空间，并对加法与数乘封闭。]

区域的边界几何为这些估计提供局部坐标。称 $Omega$ 为 $C^1$ 域，若每个边界点附近都有 $C^1$ 微分同胚把边界拉直；此时单位外法向 $nu$ 在边界上连续，若区域是 $C^(1,1)$ 的则 $nu$ 还是整体 Lipschitz 的。对有界凸 $C^1$ 域，支撑超平面存在且唯一，而严格凸性可以由支撑超平面与闭包恰交于一点来刻画。若区域是 $C^2$ 的，则存在一致宽度的内部边界环带，其上到边界的距离函数 $d$ 为 $C^2$，满足 $norm(nabla d) = 1$ 且 $D^2 d (nabla d) = 0$。

内部估计是一切全局估计的起点。

#lemma[内部 Calderón–Zygmund 估计][设 $a$ 在 $Omega$ 上连续且逐点椭圆，$b$、$c$ 可测且有界，$1 < p < infinity$。若 $u in W^(2,p)(Omega)$，则对任意紧集 $K subset Omega$ 存在常数 $C$，只依赖于 $n$、$p$、$lambda$、$Lambda$、系数界以及 $K$ 到 $partial Omega$ 的距离，使得
$ norm(D^2 u)_(L^p(K)) <= C ( norm(L u)_(L^p(Omega)) + norm(u)_(L^p(Omega)) ). $
此外，同心球上有尺度不变的插值：对任意 $epsilon > 0$，
$ norm(nabla u)_(L^p(B_r)) <= epsilon norm(D^2 u)_(L^p(B_(2 r))) + C(epsilon) norm(u)_(L^p(B_(2 r))), $
其中 $C(epsilon)$ 与半径 $r$ 无关。]

若 $Omega$ 为 $C^(1,1)$ 域，则在每个边界点附近用 $C^(1,1)$ 坐标把边界拉直，化为半空间上的零迹问题；再借助奇延拓与常系数预解式的 Neumann 级数吸收变系数部分，得到相应的边界估计。结合内部估计、有限覆盖以及 Haar 测度的伸缩性，即得全局估计。

#theorem[全局强解的存在唯一性][设 $Omega$ 为有界 $C^(1,1)$ 域，$1 < p < infinity$，$L$ 一致椭圆且 $c <= 0$ 几乎处处成立。则对每个 $f in L^p(Omega)$，齐次 Dirichlet 问题
$ cases(L u = f & "在" Omega "中", u = 0 & "在" partial Omega "上") $
存在唯一解 $u in X_p(Omega)$，并存在常数 $C$ 使
$ norm(u)_(W^(2,p)(Omega)) <= C norm(f)_(L^p(Omega)). $
非齐次边界值 $g in W^(2,p)(Omega)$ 的情形同样可解，且解关于 $(f, g)$ 连续依赖。]

有界 $C^(1,1)$ 域上的一致估计还给出零阶项符号的必要性：若 $c$ 在单位区间上恒为 $pi^2 > 0$，则第一个 Dirichlet 特征函数给出齐次问题的非零解，全局强制性失效。

#proof[把内部估计与边界估计拼成全局先验估计，再沿从 Laplace 算子到 $L$ 的仿射同伦得到一致的强制估计。$t = 0$ 时的可解性由 Lax–Milgram 定理与 $W^(2,2)$ 正则性的逐次提升给出，于是连续性方法给出存在性；唯一性则由强制估计得到。]

有界 $C^(1,1)$ 域同时是 Lipschitz 域，因而继承通常的 Sobolev 理论：嵌入 $W^(1,p)(Omega) arrow.r.hook L^q(Omega)$ 在 $1/p <= 1/q + 1/n$ 时成立，$W_0^(1,p)(Omega)$ 上有 Poincaré 不等式，而遗忘最高阶弱导数的算子 $W^(k+1,p)(Omega) -> W^(k,p)(Omega)$ 是紧的。这些事实保证了零迹子空间的闭性与弱解的紧性极限。

提高系数与区域的正则性，同一方法给出 Schauder 型结论。

#theorem[全局 Schauder 估计与可解性][设 $Omega$ 为有界 $C^(2,alpha)$ 域，$0 < alpha < 1$，系数属于 $C^(0,alpha)(Omega)$ 且 $c <= 0$。则 Dirichlet 问题 $L u = f$、$u = phi$ 在 $C^(2,alpha)(overline(Omega))$ 中存在唯一解，且
$ norm(u)_(C^(2,alpha)(Omega)) <= C ( norm(f)_(C^(0,alpha)(Omega)) + norm(phi)_(C^(2,alpha)(Omega)) ). $]

#corollary[Laplace 算子][特别地，对有界 $C^(2,alpha)$ 域，每个 $f in C^(0,alpha)(Omega)$ 都有唯一的 $u in C^(2,alpha)(Omega) inter C^0(overline(Omega))$ 满足 $Delta u = f$ 且在 $partial Omega$ 上为零；调和函数的 Dirichlet 问题亦唯一可解。]

散度型拟线性方程需要另一套工具。设 $A : Omega times bb(R)^N -> bb(R)^N$ 满足 Carathéodory 条件：对每个 $xi$，映射 $x |-> A(x, xi)$ 可测；对几乎处处的 $x$，映射 $xi |-> A(x, xi)$ 连续，并且存在 $C_1, C_2 > 0$ 使
$ lr((A(x, xi), xi)) >= C_1 norm(xi)^p, quad norm(A(x, xi)) <= C_2 (1 + norm(xi)^(p - 1)), quad A(x, 0) = 0. $

#proposition[弱 Harnack 不等式与截断原理][设 $1 < p < infinity$，$u >= 0$ 是 $-op("div") A(x, nabla u) >= 0$ 在 $bb(R)^N$ 上的局部弱上解。则当 $p < N$ 时，对任意 $0 < q < N (p - 1) / (N - p)$ 及任意球 $B(x_0, 2 r)$，有
$ op("ess inf")_(B(x_0, r)) u >= C ( 1 / abs(B(x_0, 2 r)) integral_(B(x_0, 2 r)) u^q dif x )^(1/q), $
其中 $C$ 只依赖于 $N$、$p$、$q$、$C_1$、$C_2$。此外，若 $op("div") A(x, nabla v) >= a$，则 $v_+ = max(v, 0)$ 满足 $op("div") A(x, nabla v_+) >= 1_(lr(\{ x | v(x) > 0 \})) a$。]

#proof[前一结论由 Moser 迭代给出：球上的尺度不变 Sobolev 不等式与对数型 BMO 估计互相配合，先降低指数再升高指数。后一结论则由正部截断的弱梯度逐点等于原梯度在正集上的限制得到。]

一阶形式理论给出平行的结论。设 $cal(D)^+ = d + delta$、$cal(D)^- = d - delta$ 为外微分形式上的 Hodge–Dirac 算子。若 $F in H^1(Omega; Lambda bb(R)^n)$ 满足 $cal(D)^- F = M cal(D)^+ F$，其中 $norm(M)_(L^infinity(Omega)) <= M_0 < 1$，则对任意截断函数 $psi in C_c^infinity(Omega)$，有 Caccioppoli 型不等式
$ norm(psi cal(D)^+ F)_(L^2(Omega))^2 + norm(psi cal(D)^- F)_(L^2(Omega))^2 <= C norm(F)_(L^2(Omega))^2, $
其中 $C$ 只依赖于 $n$、$M_0$ 与 $psi$ 的导数界；特别地，解在相对紧子区域上的 $H^1$ 范数由其 $L^2$ 范数控制。解的集合对限制到子区域、数乘与取负封闭，而零形式总是解。
