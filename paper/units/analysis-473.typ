== 右半平面 Hardy 空间、模型空间与近不变子空间

设 $bb(T)$ 为单位圆周并赋归一化 Haar 测度 $m$，$H^2(bb(T))$ 为其 Hardy 空间，$S$ 与 $S^dagger$ 分别为移位算子及其伴随。对 $theta in L^infinity(bb(T))$，以 $T_theta$ 记符号为 $theta$ 的 Toeplitz 算子。称子空间 $M subset H^2(bb(T))$ 是近 $S^dagger$-不变的，如果对每个 $f in M$，由 $F_f(0) = 0$ 可推出 $S^dagger f in M$；这等价于：凡满足 $S g in M$ 的 $g$ 必属于 $M$。更一般地，对有界线性算子 $T$ 称 $M$ 近 $T$-不变，如果 $T g in M$ 蕴含 $g in M$；这一性质对有限多个算子的幂的乘积封闭，并在相似变换下保持不变，对单参数算子族也有相应的半群版本。特别地，每个 Toeplitz 核 $"ker" T_F$ 对任意内乘子 $theta$ 近 $T_theta$-不变，因而在 $ker T_F$ 中除以 $theta$ 仍然留在 $ker T_F$ 中。

#definition[Cayley 变换与右半平面 Hardy 空间][
映射 $c(z) = (1 - z)/(1 + z)$ 是单位圆盘 $bb(D)$ 到开右半平面 $bb(C)_+ = lr(\{ s in bb(C) | "Re" s > 0 \})$ 的对合全纯双射，其逆为 $c(s) = (1 - s)/(1 + s)$。它在边界上诱导可测嵌入 $bb(R) arrow.r.hook bb(T)$，把 $y$ 送到 $-"arctan"(y)/pi$ 模 $1$ 的剩余类，其逆在 $(-1/2, 1/2]$ 上由 $t |-> -"tan"(pi t)$ 给出，并满足相应的变量替换公式。右半平面 Hardy 空间 $H^2(bb(C)_+)$ 定义为圆盘 Hardy 空间在酉同构 $V : L^2(bb(T), m) tilde.eq L^2(bb(R), dif y)$ 下的像；它是 $L^2(bb(R), dif y)$ 的闭子空间。
]

同一映射给出 $L^infinity$ 上的等距星代数同构，把圆盘乘子代数变为半平面乘子代数 $H^infinity(bb(C)_+)$。半平面 Toeplitz 算子满足 $T_b^dagger = T_(bar(b))$ 与 $norm(T_b) = norm(b)_infinity$，当 $b$ 为内乘子时 $T_b$ 是等距算子。每个 $g in H^2(bb(C)_+)$ 经 $c$ 延拓为 $bb(C)_+$ 上的全纯函数，此延拓唯一决定 $g$，并满足精确的点态估计 $abs(g(s)) <= norm(g)/(2 sqrt(pi "Re" s))$；若 $g(s)$ 沿 $bb(C)_+$ 趋于 $i y$ 时对几乎处处的 $y$ 收敛于 $b(y)$，则 $b$ 是 $g$ 在 $L^2(bb(R), dif y)$ 中的边界代表。

#theorem[再生核与导数核][
对 $w in bb(C)_+$，Szegő 核 $k_w in H^2(bb(C)_+)$ 的全纯延拓为 $s |-> 1/(2 pi (s + bar(w)))$，满足 $chevron.l k_w, f chevron.r = f(w)$、$chevron.l f, k_w chevron.r = bar(f(w))$ 与 $norm(k_w)^2 = 1/(4 pi "Re" w)$，并在边界上取几乎处处值，给出积分形式的 Cauchy 再生公式。对每个 $n in bb(N)$，导数核 $k_(w,n)$ 满足 $chevron.l k_(w,n), f chevron.r = ((-1)^n)/(n!) f^((n))(w)$，$n = 0$ 时它与 $k_w$ 重合。特别地，$r_n(s) = (1 + s)^(-(n + 1))$ 属于 $H^2(bb(C)_+)$，$norm(r_0)^2 = pi$，而它在圆盘上对应 $(sqrt(pi)/2^n)(1 + z)^n$。
]

#proof[这些核由圆盘上的 Szegő 核与导数核经 $c$ 搬运得到，范数公式由边界变量替换直接算出。]

#theorem[模型空间的结构][
设 $theta in L^infinity(bb(T))$，令 $K_theta = ("ran" T_theta)^perp$。则 $f in K_theta$ 当且仅当 $T_(bar(theta)) f = 0$；若 $theta$ 为内乘子，则 $K_theta^perp = "ran" T_theta$，$K_theta$ 上的正交投影为 $I - T_theta T_(bar(theta))$，且 $K_theta = \{0\}$ 当且仅当 $theta$ 是模为 $1$ 的常数。对两个内乘子有正交分解 $K_(theta_1 theta_2) = K_(theta_1) plus.o T_(theta_1)(K_(theta_2))$。模型空间在 $S^dagger$ 下不变；反之，每个真闭 $S^dagger$-不变子空间都是某个内乘子的模型空间。
]

#proof[分解由 $T_(theta_1)$ 的等距性与值域的正交补刻画得到；不变性与反向刻画是 Beurling 定理的对偶形式。]

压缩移位 $S_theta = P_theta S bar.v_(K_theta)$ 满足 $S_theta^dagger = S^dagger bar.v_(K_theta)$，其幂是 $S^n$ 的压缩，并且 $norm((S_theta^dagger)^n f) -> 0$；映射 $phi |-> phi(S_theta) = P_theta T_phi bar.v_(K_theta)$ 给出 $H^infinity(bb(T))$ 的函数演算。反线性等距对合 $C_theta f(zeta) = theta(zeta) bar(zeta f(zeta))$ 满足 $C_theta S_theta = S_theta^dagger C_theta$。再生核 $k_w^theta = P_theta k_w$ 在 $K_theta$ 上再生函数值，并满足 $norm(k_w^theta)^2 = (1 - abs(F_(T_theta e_0)(w))^2)/(1 - abs(w)^2)$，由此得到 $K_theta$ 上的精确点态估计；单项式模型空间给出 $K_(e_n) = "span"\{e_0, dots, e_(n - 1)\}$。

#theorem[Hitt 刻画定理][
设 $M subset H^2(bb(T))$ 为闭的近 $S^dagger$-不变子空间，$M_0 = M inter "ran" S$。若 $M != \{0\}$，则 $M_0$ 是 $M$ 的真子空间，且 $M = M_0 plus.o bb(C) u$，其中 $u$ 是与 $M_0$ 正交的唯一单位向量，且 $F_u(0)$ 为正实数。Hitt 压缩 $W f = S^dagger (f - chevron.l u, f chevron.r u)$ 是 $M$ 上的压缩，而 $J : M -> H^2(bb(T))$，$hat(J f)(j) = chevron.l u, W^j f chevron.r$，是压缩并刻画 $M$。反之，给定满足 $F_u(0) != 0$ 的 $u$、闭 $S^dagger$-不变子空间 $K$ 以及到 $H^2(bb(T))$ 的线性等距 $Phi$，按此方式构造的子空间是闭的近 $S^dagger$-不变子空间。
]

#proof[亏损空间 $M without M_0$ 的维数为一由近不变性与 $S^dagger$ 的核为一维得到；压缩性与反向构造由 $W$ 的定义与 $S^dagger$-不变性直接验证。]

#theorem[Frostman 定理][
设 $phi$ 为内函数，$w in bb(D)$，其 Frostman 位移为 $phi_w(z) = (phi(z) - w)/(1 - bar(w) phi(z))$，它仍为内函数。则对每个 $s in (0, 1)$ 与几乎处处的角度，$phi_(s e^{i theta})$ 是 Blaschke 乘积；对面积几乎处处的 $zeta in bb(D)$，$phi_zeta$ 是 Blaschke 乘积，取负的位移 $z |-> (zeta - phi(z))/(1 - bar(zeta) phi(z))$ 时结论相同。判据为：内函数 $phi$ 是 Blaschke 乘积，当且仅当存在 $r_n -> 1$ 使圆周平均 $(1/(2 pi)) integral_0^(2 pi) log abs(phi(r_n e^{i theta})) dif theta$ 趋于 $0$；对 Blaschke 乘积，该平均沿 $r -> 1$ 收敛于 $0$。若 $phi$ 非常数且不是圆盘自同构，则对面积几乎处处的 $zeta$，$phi^(-1)(zeta) inter bb(D)$ 至少含有两个点。
]

#proof[平均对数模判据由 Jensen 公式与内函数的边界性质给出；圆周上的结论由该判据与径向极限得到，圆盘情形再经极坐标积分推出。]

在边界乘子的语言中，若 $theta in L^infinity(bb(T))$ 为内乘子，则 $t |-> (theta(t) - w)/(1 - bar(w) theta(t))$ 仍为内乘子，且对面积几乎处处的 $zeta$ 它是 Blaschke 乘子；非恒定的内乘子恰是圆盘函数把 $bb(D)$ 映入 $bb(D)$ 的那些。

#corollary[Paley–Wiener 变换与 Lax 定理][
Laplace 变换给出酉同构 $cal(L) : L^2(0, infinity) tilde.eq H^2(bb(C)_+)$，把右移半群 $S(t) f(x) = f(x - t)$ 变为乘法半群 $M(t) = T_(e^{-i t y})$，后者在 $bb(C)_+$ 上是乘以 $e^{-t s}$ 的等距算子；圆盘一侧对应的是由奇异内函数 $z |-> exp(-t (1 - z)/(1 + z))$ 生成的等距半群。闭子空间 $M subset H^2(bb(C)_+)$ 对所有 $M(t)$ 不变，当且仅当它是某个内乘子 $b$ 的半平面模型空间 $K_b = ("ran" T_b)^perp$；圆盘一侧有以 $K_theta$ 表述的对偶刻画。
]

#proof[酉性是 Plancherel 定理在半轴上的形式；Lax 的刻画由半群不变性归结为 Beurling 定理的对偶形式。]
