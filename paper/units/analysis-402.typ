== 一阶 Sobolev 空间的格运算、迹算子与加权不等式

设 $E$ 为有限维实内积空间，$Omega subset E$ 为开集，$mu$ 为 $E$ 上的加法 Haar 测度。对 $1 <= p < infinity$，以 $W^(1,p)(Omega, mu)$ 记一阶弱 Sobolev 空间，其元素由函数值与弱梯度 $nabla u$ 几乎处处确定。以下格运算无需假设 $Omega$ 测度有限或边界正则。

#definition[格运算][对 $u, v in W^(1,p)(Omega, mu)$，逐点定义正部 $u^+ = max(u, 0)$、负部 $u^- = (-u)^+$、模 $abs(u) = u^+ + u^-$、逐点最大 $max(u, v) = v + (u - v)^+$ 以及逐点最小。这些运算都仍在 $W^(1,p)(Omega, mu)$ 中。]

#theorem[格运算的性质][取模保持 $W^(1,p)$ 范数，且 $norm(nabla abs(u)) = norm(nabla u)$ 几乎处处成立。对任意 $u, v$ 有能量恒等式
$ norm(max(u, v))^p + norm(min(u, v))^p = norm(u)^p + norm(v)^p. $
取正部、取负部、取模与取逐点最大均关于 $W^(1,p)$ 范数连续。]

#proof[把逐点公式代入弱导数的定义，并用截断函数逼近；几乎处处等式由阶梯函数逼近得到，范数连续性则由能量恒等式与紧性推出。]

截断是把格运算用于非线性复合的桥梁。设 $a <= 0 <= b$，令 $T_(a, b)(u) = min(max(u, a), b)$。更一般地，对以原点为锚的角样条
$ G(t) = G_0(t) + sum_i c_i max(t - a_i, 0) + sum_j d_j max(-t - b_j, 0), $
其中 $G_0$ 光滑、导数有界且 $G_0(0) = 0$，可以在 $W^(1,p)$ 中定义复合 $G(u)$。

#theorem[截断与角样条复合][几乎处处有 $nabla T_(a, b)(u) = nabla u$ 于 $lr(\{a < u < b\})$ 上，在其外为零；角样条复合的弱梯度由 $G'(u) nabla u$ 给出，并在水平集 $lr(\{u = a_i\})$ 上几乎处处为零。截断是 $W^(1,p)$ 范数收缩且连续，并且当 $k -> infinity$ 时 $T_(-k, k)(u) -> u$。这些运算都保持零边界子空间。]

#proof[对阶梯函数验证链式法则，再用格运算的连续性与稠密性取极限；$T_(-k, k)(u) -> u$ 由单调逼近与控制收敛得到。]

下面转向边界迹。设 $H$ 为半空间，$Omega subset bb(R)^m$ 为有界 Lipschitz 区域，$partial Omega$ 上赋曲面测度 $sigma$，以 $gamma u$ 记 $u$ 的边界迹。

#theorem[乘法迹不等式][设 $1 < p < infinity$。对半空间上的 $u in W^(1,p)(H)$，
$ norm(gamma u)_(L^p(partial H)) <= p^(1 / p) norm(u)_(L^p(H))^(1 - 1 / p) norm(nabla u)_(L^p(H))^(1 / p). $
对 $K$-Lipschitz 上图区域，常数换成 $(p (1 + K))^(1 / p)$；在有界 Lipschitz 区域上存在只依赖区域的常数 $C$ 使
$ norm(gamma u)_(L^p(partial Omega)) <= C norm(u)_(L^p(Omega))^(1 - 1 / p) norm(u)_(W^(1,p)(Omega))^(1 / p). $
]

#proof[先由带参数的加权 Young 迹不等式
$ norm(gamma u)_(L^p(partial H))^p <= epsilon^(-1) (p - 1) norm(u)_(L^p(H))^p + epsilon^(p - 1) norm(nabla u)_(L^p(H))^p $
出发，对 $epsilon$ 取最优值即得半空间情形；经局部坐标变换与单位分解搬到 Lipschitz 区域。]

#theorem[次临界迹算子的紧性][设 $1 < p < infinity$，$1 <= q < infinity$，且 $m / p < (m - 1) / q + 1$。则存在紧算子 $gamma_q : W^(1,p)(Omega) -> L^q(partial Omega, sigma)$，它与通常的 $L^p$ 迹在 $partial Omega$ 上几乎处处一致；若 $u$ 在 $overline(Omega)$ 上连续，则 $gamma_q u$ 等于 $u$ 在边界上的限制。]

#proof[乘法迹不等式先给出 $L^p$ 迹算子的紧性，再由 $L^p$ 插值与区域内部的 Rellich–Kondrachov 紧嵌入延拓到次临界指数 $q$。]

向量值情形按分量构造。设 $N in bb(N)$，以 $W^(1,p)(Omega; bb(R)^N)$ 记各分量 $W^(1,p)(Omega, mu)$ 的 $ell^2$ 乘积，以 $W_0^(1,p)(Omega; bb(R)^N)$ 记各分量都属于标量零边界空间的闭子空间；局部空间 $W_"loc"^(1,p)(Omega; bb(R)^N)$ 则由“在每个相对紧开子集上属于 $W^(1,p)$”刻画，光滑向量场均属于其中。

#theorem[向量值 Poincaré 不等式与自反性][设 $1 < p < infinity$。空间 $W^(1,p)(Omega; bb(R)^N)$ 自反，因而每个有界序列有弱收敛子列，且零边界的仿射 Dirichlet 子空间弱序列闭。若 $Omega subset B(c, R)$，则每个分量满足 $norm(u_alpha)_(L^p) <= 2 R norm(nabla u_alpha)_(L^p)$，从而 $norm(u) <= sqrt(N) (2 R + 1) norm(nabla u)$；对一般有界区域存在只依赖区域的常数 $C$ 使 $norm(u) <= C norm(nabla u)$ 对一切 $u in W_0^(1,p)(Omega; bb(R)^N)$ 成立。特别地，弱梯度为零的零边界函数恒为零。]

#proof[逐分量应用标量 Poincaré 不等式并对 $ell^2$ 乘积求和；自反性由 Milman–Pettis 定理给出。]

最后考虑带指数权的估计。对 $rho in bb(R)$，令
$ norm(f)_(rho) = sup_(t >= 0) e^(rho t) abs(f(t)), $
并称 $f$ 属于 $cal(E)_rho$，若 $t |-> e^(rho t) f(t)$ 属于 $W^(1, infinity)(0, infinity)$；整体线上的版本用权 $e^(rho abs(x))$。此类函数有连续代表，当 $rho > 0$ 时还属于 $L^1$ 与 $L^2$。

#theorem[Laplace 变换的衰减][设 $f in cal(E)_rho$，记 $hat(f)(z) = integral_0^infinity e^(-z t) f(t) dif t$。则 $hat(f)$ 在半平面 $lr(\{ z in bb(C) | -rho < "Re" z \})$ 上全纯，且
$ norm(hat(f)(z)) <= norm(f)_(rho) / ("Re" z + rho). $
若弱导数满足 $e^(rho t) abs(f'(t))$ 有界，则分部积分给出 $norm(hat(f)(z)) <= C / norm(z)$；其导数在任意严格较小的速率 $rho' < rho$ 下满足同型衰减。]

#proof[逐点加权估计保证积分在右半平面内闭一致收敛，从而可在积分号下求导；$1 / norm(z)$ 型估计由分部积分与权在严格小速率下的增长余量得到。]

自相关也保持这一结构：若 $0 < rho$ 且 $q in cal(E)_rho$，则对每个 $rho_1 < rho$，自相关 $t |-> integral q(x + t) q(x) dif x$ 属于半直线上的 $cal(E)_(rho_1)$，而临界速率 $rho_1 = rho$ 处有反例；例如 $x |-> e^(-abs(x))$ 属于 $cal(E)_1$，而常函数不属于半直线上的 $cal(E)_1$。

对有界区间 $[a, b]$ 上的 Borel 测度 $mu, nu$、权 $w$ 与 Young 函数 $Phi$，定义 Poincaré 核
$ K_x(y) = nu([a, x]) chi_([x, b])(y) - nu([x, b]) chi_([a, x])(y). $
当 $p = 1$ 时，加权 Orlicz–Poincaré 常数由 $K_x$ 的 Luxemburg 范数与 $w(x)$ 之比在 $(a, b)$ 上的上确界给出；当 $p > 1$ 时，由两侧 Muckenhoupt–Hardy 型积分给出充分性常数 $K_(p, Phi)$ 与必要性常数 $tilde(K)_(p, Phi)$。

#theorem[一维加权 Orlicz–Poincaré 不等式][设 $Phi$ 可逆且次乘性，$t |-> Phi(t^(1 / p))$ 在 $[0, infinity)$ 上凸，且 $K_(p, Phi) < infinity$。则对 $[a, b]$ 上每个 Lipschitz 函数 $f$，
$ norm(f - frac(1, nu([a, b])) integral_([a, b]) f dif nu)_(L^Phi(mu_(lr([a, b])))) <= K_(p, Phi) norm(f')_(L^p((a, b), w dif x)). $
反之，若该不等式以常数 $C$ 成立，则 $tilde(K)_(p, Phi) <= 2 C$，特别地 $tilde(K)_(p, Phi) < infinity$。]

#proof[充分性基于核的积分表示
$ f(y) - frac(1, nu([a, b])) integral_([a, b]) f dif nu = frac(1, nu([a, b])) integral_((a, b)) K_x(y) f'(x) dif x $
以及 $p = 1$ 时对核范数取上确界、$p > 1$ 时对两侧分别使用 Muckenhoupt–Hardy 不等式；必要性则用阶梯函数逼近核，并借助反射 $t |-> a + b - t$ 把右端估计化为左端估计。]

在次乘性假设下恒有 $tilde(K)_(p, Phi) <= K_(p, Phi)$，对幂型 Young 函数两者相等；该假设不可去掉，取 $Phi(t) = t^2 / 2$ 限制在 $[0, 1]$ 上时不等式反向。
