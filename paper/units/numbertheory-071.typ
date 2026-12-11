== L 函数的阿基米德因子、零点分布与显式公式

Tate 论文与 Langlands 分类中出现的复阿基米德部分，可以统一地写成下面的特征与因子。

#definition[复阿基米德特征与 Artin 因子][设 $t in bb(C)$、$k in bb(Z)$。对 $z in bb(C)$，令 $psi_(t,k)(z) = norm(z)^(2t) (z / norm(z))^k$，并在 $z = 0$ 处取 $0$。与之相配的复阿基米德因子为 $ L_bb(C)(u, psi_(t,k)) = Gamma_bb(C)(u + t + abs(k) / 2) $。]

该特征在 $bb(C)^times$ 上是乘法函数，同时取负参数即取逆。若 $p, q in bb(Z)$，则对 $z != 0$ 有 $psi_((p + q) / 2, p - q)(z) = z^p overline(z)^q$，可见代数特征被这一族参数穷尽。伽马因子的基本关系是 $Gamma_bb(C)(s) / Gamma_bb(C)(s + 1) = 2 pi / s$。相应地，秩一交织核 $(1 + norm(z)^2)^(-s-1)$ 在 $0 < op("Re") s$ 时可积，且 $ integral_(bb(C)) (1 + norm(z)^2)^(-s - 1) dif z = pi / s $，对自对偶测度 $2 dif x dif y$ 则为 $2 pi / s$。因子 $L_bb(C)(u, psi_(t,k))$ 全纯当且仅当 $u + t + abs(k) / 2$ 不是非正整数。

Riemann zeta 的函数方程因子由实伽马因子给出。

#theorem[函数方程因子][令 $X(s) = Gamma_bb(R)(1 - s) / Gamma_bb(R)(s)$。则 $zeta(s) = X(s) zeta(1 - s)$，$X(1 - s) = X(s)^(-1)$，$X(overline(s)) = overline(X(s))$；$X$ 在全平面亚纯，在每个正奇数处有单极点，在 $op("Re") s < 1$ 上全纯，在非正偶数处取零，在临界线上 $norm(X(s)) = 1$。]

#proof[由 $Gamma_bb(R)$ 的函数方程与表示 $X(s) = 2^s pi^(s - 1) op("sin")(pi s / 2) Gamma(1 - s)$ 逐项读出；零点的完整刻画以及 $X(2) = - 2 pi^2$ 等具体取值由同一表示直接验证。]

在有界竖带 $a <= sigma <= b$、$t >= 1$ 上，Stirling 渐近一致地给出
$ X(1 - (sigma + i t)) = e^(- i pi / 4) (t / (2 pi))^(sigma - 1 / 2) op("exp")(i t op("log")(t / (2 pi e))) (1 + O(1 / t)) $，
从而 $norm(X(1 - (sigma + i t))) <= C t^(sigma - 1 / 2)$；下半平面的情形由共轭对称性得到。

#theorem[成对 Hadamard 部分分式][设 $Lambda_0$ 为阶不超过 $1$ 的自对偶完备 $L$ 函数，其零点 $rho$ 的重数记为 $m(rho)$。则在 $Lambda_0$ 的零点之外，对数导数可展成关于 $rho$ 与 $1 - rho$ 成对的收敛部分分式级数；若 $1 < op("Re") s$ 且零点都满足 $0 <= op("Re") rho <= 1$，则 $ op("Re") (Lambda_0' / Lambda_0)(s) = sum_rho m(rho) op("Re") (1 / (s - rho)) $。]

#proof[关键在于 $sum_rho m(rho) norm(rho)^(-p)$ 对每个 $p > 1$ 收敛，于是 $sum_rho m(rho) (w - rho)^(-2)$ 绝对收敛；对其积分并利用自对偶性把 $rho$ 与 $1 - rho$ 配对，即得所述展开。]

转向 Dirichlet 情形。设 $chi$ 为模 $q$ 的非主本原特征，其 $L$ 函数记为 $L(s, chi)$。在 $op("Re") s >= 2$ 上有 $1 / 4 <= norm(L(s, chi))$；在任意竖带上有多项式界 $norm(L(s, chi)) <= C (q (abs(t) + 4))^A$，常数与 $q$、$chi$ 无关。零点 $rho$ 或者满足 $0 < op("Re") rho < 1$，或者是非正实轴上的平凡零点（偶特征在 $0$、奇特征在 $-1$ 处各有一个单零点）；重数在 $rho |-> 1 - overline(rho)$ 下保持不变。闭球 $overline(B)(3 + i t, 5)$ 中零点的重数和不超过 $C op("log")(q (abs(t) + 4))$，单位高度带内的计数同样如此。对数导数的局部部分分式展开与水平线避零技巧，都以这一计数为输入。

#theorem[截断显式公式][设 $chi$ 为模 $q$ 的非主本原特征，$psi_0(x, chi)$ 为在素数幂处取半跃变的特征扭曲 Chebyshev 函数。则存在绝对常数 $C$，使对 $x >= 2$、$T >= 2$，
$ norm(psi_0(x, chi) + sum_(abs(op("Im") rho) <= T) m(rho) x^rho / rho - C^*(chi) + (1 + chi(-1)) / 2 op("log") x) <= C E(x, T, q) $，
其中 $C^*(chi) = (L' / L)(1, overline(chi)) + op("log")(q / (2 pi)) - gamma$，而 $E$ 是截断 Perron 公式的定量误差。]

#proof[将截断 Perron 积分从 $op("Re") s = 2$ 左移并逐个收集零点处的留数；$s = 0$ 处的留数按奇偶性统一为上述常数，左半平面的贡献由对数导数的一致界控制，最近素数幂的距离给出误差中的额外节省。]

竖直方向的振荡积分则以函数方程因子为核。

#theorem[Gonek 积分的鞍点渐近][对 $1 / 100 <= c <= 2$、$T >= 1$、$r > 0$，令 $ R(r, c, T) = (2 pi)^(-1) integral_1^T r^(-c - i t) X(1 - c - i t) dif t $。则当 $r <= T / (2 pi)$ 时主项为 $e^(- 2 pi i r)$，否则主项为 $0$，且主项与 $R(r, c, T)$ 之差不超过 $C r^(-c) (T^(c - 1 / 2) + 1)$。]

#proof[把 $X(1 - c - i t)$ 写成 Stirling 主因子乘以 $1 + O(1 / t)$，其相位在 $t_0 = 2 pi r$ 处驻定；远离鞍点处用分部积分得到 $O(T^(c - 1 / 2) + 1)$，鞍点附近用 Fresnel 型估计，振幅替换的误差由对数导数控制。$c < 1 / 2$ 时边界项不可省。]

上述工具进一步给出零点自由区域与各类矩估计。模素数幂的本原特征的 $L$ 函数有 Korobov–Vinogradov 型零点自由区域，由 3-4-1 三角不等式与 Blaschke–Borel–Carathéodory–Landau 引理推出；对固定的 $q$，有四次矩上界 $sum_(chi mod q) integral_(-T)^T norm(L(1 / 2 + i t, chi))^4 dif t <= C(epsilon) (q T)^(1 + epsilon)$，以及本原特征上短 Dirichlet 多项式扭曲的二次矩渐近。Riemann zeta 在 $op("Re") s >= 1 - 2^(-ell)$ 上有 Hardy–Littlewood–Weyl 次凸界。条件性结果包括：广义 Riemann 假设等价于光滑紧支检验函数加权的扭曲 von Mangoldt 和的平方根量级估计，以及 Legendre 符号在素数上的对数分布定理；$L$ 函数倒数的界则由零点自由区域与广义准 Riemann 假设分别给出。
