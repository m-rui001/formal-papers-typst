== 索伯列夫空间中的尖锐不等式与边界恒等式

设 $E$ 为 $n$ 维实内积空间，$Omega subset E$ 为开集。对 $1 <= p < infinity$，记 $W^(1,p)_0(Omega)$ 为 $C_c^infinity(Omega)$ 在 $W^(1,p)(Omega)$ 中的闭包。固定极点 $x_0 in Omega$，Hardy 算子把 $u$ 送到函数 $x mapsto u(x) / norm(x - x_0)$。

#definition[整数阶 Hilbert–Sobolev 空间][
对 $k in bb(N)$，$H^k(Omega)$ 是 $W^(k,2)(Omega)$ 配上弱迭代梯度的 Hilbert–Schmidt 范数所成的实 Hilbert 空间。第 $j+1$ 阶弱梯度取值于 $j$ 阶迭代梯度空间，后者由 $E$ 及其上的连续线性算子空间递归构成，内积由算子的 Hilbert–Schmidt 内积给出；$H^k(Omega)$ 与该嵌套空间线性等距同构。
]

降阶映射 $H^k(Omega) -> H^m(Omega)$（$m <= k$）以及到各阶梯度所在 $L^2$ 空间的投影都是连续线性的。设 $Omega subset bb(R)^d$ 为有界 Lipschitz 域，当 $d < 2k$ 时，$H^k(Omega)$ 到 $C_b(bar(Omega))$ 的二阶射流求值算子及其在 $bb(R)^d$ 上的零延拓都是紧算子。

#theorem[Hardy 不等式的尺度必要性与临界失效][
设 $2 <= n$，$1 <= p <= infinity$。若存在常数 $C$，使得对所有支集紧于 $E without \{0\}$ 的测试函数 $phi$ 都有
$ norm(phi(x) / norm(x)^alpha)_(L^p) <= C norm(D phi)_(L^p) $，
则必有 $alpha = 1$。又若 $phi in C_c^infinity(Omega)$ 且 $phi(x_0) != 0$，则
$ integral_Omega norm(phi(x) / norm(x - x_0))^n dif x = infinity $；
特别地，在临界指标 $p = n$ 处不存在有限的 Hardy 常数。
]
#proof[对 $phi$ 作伸缩 $phi_lambda (x) = lambda^((n-1)/p) phi(lambda x)$ 并令 $lambda -> infinity$，两侧的尺度平衡迫使 $alpha = 1$。在临界情形中，$phi$ 在 $x_0$ 附近不变为零，权 $norm(x - x_0)^(-n)$ 在该点的积分对数发散。]

#theorem[最佳 $L^2$ Hardy 常数不可达到][
设 $3 <= n$。对每个 $u in W^(1,2)_0(Omega)$ 都有
$ ((n - 2) / 2)^2 integral_Omega (u(x) / norm(x - x_0))^2 dif x <= integral_Omega norm(nabla u)^2 dif x $，
且等号成立当且仅当 $u = 0$。
]
#proof[等号要求 $u$ 在 $x_0$ 之外与 $norm(x - x_0)^(2 - n)$ 成比例，而该函数在极点处不属于 $W^(1,2)_0(Omega)$；先用截断逼近再取极限，即可排除非零等号情形。]

更一般地，当 $1 <= p < n$ 时，Hardy 算子在每个非零的 $u in W^(1,p)_0(Omega)$ 上严格为正，因而上述不等式对所有非零元素都严格成立。

设 $E$ 的维数 $m >= 2$，并记 $n = m + 1 >= 3$。在上半空间 $H_+ = lr(\{ (t, x') in bb(R) times E | t > 0 \})$ 上取
$ w(t, x') = integral_0^infinity tau^((m - 1)/2 - 1) ((t + tau)^2 + norm(x')^2)^(-(n - 2)/2) dif tau $。
它是 $H_+$ 内的正调和函数，并在边界上满足 $- partial_1 w(epsilon, x') / w(epsilon, x') -> c_n / norm(x')$（$x' != 0$），其中
$ c_n = 2 Gamma(n / 4)^2 / Gamma((n - 2)/4)^2 $。
该常数的计算归结为 Beta 积分 $ integral_0^infinity s^(a - 1) / (1 + s)^(a + b) dif s = Gamma(a) Gamma(b) / Gamma(a + b) $；例如 $c_4 = 2 / pi$。

#theorem[Kato 尖锐迹 Hardy 不等式][
设 $m >= 2$，$n = m + 1$。对每个 $u in W^(1,2)(H_+)$，其边界迹满足
$ c_n integral_E (op("Tr") u (x'))^2 / norm(x') dif x' <= integral_(H_+) norm(nabla u)^2 dif x $。
若 $phi : E -> bb(R)$ 是 $K$-Lipschitz 函数，则在图域 $lr(\{ (t, x') in bb(R) times E | t > phi(x') \})$ 上有
$ c_n / (1 + K)^2 integral_E (op("Tr") u (x'))^2 / norm(x') dif x' <= integral norm(nabla u)^2 dif x $。
]
#proof[把 $w$ 平移为 $w_epsilon (x) = w(x + (epsilon, 0))$，对 $phi / w_epsilon$ 代入 Picard 型恒等式，再令 $epsilon -> 0^+$，法向导数的边界极限给出常数 $c_n$。图域的情形由双 Lipschitz 变换拉回上半空间。]

Lipschitz 域具有良好的测度论正则性。有界 Lipschitz 域是正则开集，即等于其闭包的内部；两个几乎处处相等的有界 Lipschitz 域处处相等。每个有界 Lipschitz 域具有有限的 De Giorgi 周长与局部有限周长，其约化边界与拓扑边界在 $cal(H)^(d-1)$ 意义下几乎处处重合。开球是有界 Lipschitz 域，而去心单位球虽与单位球几乎处处相等，却不是正则开集，因而不属于此类。

#theorem[Lipschitz 域上的 Gauss–Green 公式][
设 $Omega subset bb(R)^d$ 为有界 Lipschitz 域，$U supset.eq bar(Omega)$ 为开集。若 $F in C^1(U; bb(R)^d)$，则
$ integral_Omega op("div") F dif x = integral_(partial^* Omega) lr(chevron.l F(y), nu_Omega (y) chevron.r) dif cal(H)^(d-1)(y) $，
其中 $nu_Omega$ 是外单位法向。对任意整体 $C^1$ 的向量场 $F$ 都有
$ abs(integral_Omega op("div") F dif x) <= integral_(partial Omega) norm(F(y)) dif cal(H)^(d-1)(y) $。
]
#proof[用 Lipschitz 图卡局部化，并对上图的散度不等式作光滑逼近；约化边界与拓扑边界的几乎处处重合使两种边界积分一致。球上的公式可由径向向量场的散度公式直接验证。]

该公式可推广到 Lipschitz 权与 $C^1$ 向量场的乘积 $psi W$，并给出梯度形式的分部积分；三维情形还给出旋度的分部积分。一维时，区间 $(a, b)$ 上的 Gauss–Green 公式退化为两个端点值之差。

#theorem[Sobolev 分部积分与迹的紧性][
设 $Omega subset bb(R)^d$ 为有界 Lipschitz 域。存在连续线性迹算子 $gamma_Omega : W^(1,2)(Omega) -> L^2(partial Omega, sigma_Omega)$，使对 $u, v in W^(1,2)(Omega)$ 与每个坐标方向 $j$ 有
$ integral_Omega u partial_j v dif x = - integral_Omega partial_j u v dif x + integral_(partial Omega) gamma_Omega u gamma_Omega v (nu_Omega)_j dif sigma_Omega $。
向量值迹算子与偏迹算子在 $H^1(Omega; bb(R)^d)$ 的任何闭子空间上都是紧的。
]
#proof[对光滑函数应用 Gauss–Green 公式，再用稠密性与迹算子的连续性取极限；向量值与对称张量形式由分量求和得到，紧性由边界图卡上的局部化与有界域上的紧嵌入给出。]
