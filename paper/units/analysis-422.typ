== 雅可比椭圆函数、不完全椭圆积分与不完全贝塔函数

设 $k in bb(R)$ 且 $k^2 < 1$，记 $K(k)$ 为第一类完全椭圆积分，$k_1' = sqrt(1 - k_1^2)$ 为模 $k_1$ 的余模，$q(k) = exp(-pi K(k') / K(k))$ 为椭圆 nome。第一类不完全椭圆积分的三角形式为 $ F(phi, k) = integral_0^phi frac(dif theta, sqrt(1 - k^2 sin^2 theta)) $；在 $k^2 sin^2 theta < 1$ 的区间上它关于振幅严格递增，在正振幅处取正值，半角代换则把 $integral_0^phi dif theta / sqrt(cos theta)$ 化为模 $sqrt(2)$ 的同类积分。实雅可比椭圆函数 $"sn"(u, k)$、$"cn"(u, k)$、$"dn"(u, k)$ 满足 $"sn"^2 + "cn"^2 = 1$、$"dn"^2 + k^2 "sn"^2 = 1$ 以及 $frac(dif, dif u) "sn" = "cn" "dn"$、$frac(dif, dif u) "dn" = -k^2 "sn" "cn"$。它们的零点与符号由周期完全决定：$"sn"(u, k) = 0$ 当且仅当 $u = 2 n K(k)$，$"sn"$ 在 $[-K, K]$ 上严格递增并把 $(0, K)$ 双射到 $(0, 1)$，$"cn"$ 在 $(-K, K)$ 上为正；有序对 $("sn", "cn")$ 在两点取值相同当且仅当两点之差属于 $4 K(k) bb(Z)$，并在一个基本周期内跑遍单位圆。

#definition[Glaisher 附属函数][
Glaisher 记号下的九个商函数与倒数函数由 $"sn"$、$"cn"$、$"dn"$ 生成，例如 $"ns" = 1 / "sn"$、$"sc" = "sn" / "cn"$、$"cd" = "cn" / "dn"$、$"ds" = "dn" / "sn"$，其余由交换分子与分母得到。
]

#theorem[四分之一周期平移与和差公式][
$ "sn"(u + K, k) = frac("cn"(u, k), "dn"(u, k)) $，$ "cn"(u - K, k) = frac(k' "sn"(u, k), "dn"(u, k)) $；对任意实数 $y, delta$，记 $B(k, delta) = frac(k^2 "sn"(delta, k)^2, "dn"(delta, k)^2)$，则
$ "sn"(y + delta, k) + "sn"(y - delta, k) = frac(2 "sn"(y, k) "cn"(delta, k), "dn"(delta, k) (1 + B(k, delta) "cn"(y, k)^2)) $
且公共分母 $1 + B(k, delta) "cn"(y, k)^2$ 严格为正。
]
#proof[把加法定理分别代入 $u + K$ 与 $u - K$，再用 $"sn"(K) = 1$、$"cn"(K) = 0$、$"dn"(K) = k'$ 化简；和差公式由加法定理相加减后通分得到。]

$"cn"$、$"dn"$ 的和差公式、减法公式、双线性乘积恒等式以及半角公式 $"sn"(u / 2, k)^2 = frac(1 - "cn"(u, k), 1 + "dn"(u, k))$ 及其变体均由同一加法定理给出。把 $u$ 换成 $n u$ 反复迭代，便得到倍元公式。

#theorem[倍元公式][
对每个 $n in bb(N)$ 存在多项式 $P_n, Q_n, S_n in bb(R)[X]$，使
$ "cn"(n u, k) = frac(P_n("cn"(u, k)), Q_n("cn"(u, k))) $，$ "sn"(n u, k) "dn"(n u, k) = frac("sn"(u, k) "dn"(u, k) S_n("cn"(u, k)), Q_n("cn"(u, k))^2) $，
且 $Q_n("cn"(u, k)) > 0$。
]
#proof[对 $n$ 归纳，每一步用加法定理把 $"sn"(u) "dn"(u)$ 表成 $"cn"(u)$ 的代数函数；分母的正性来自 $1 - k^2 (1 - "cn"(u, k)^2)^2 > 0$ 及其高次推广。]

例如 $P_2 = k^2 X^4 + 2 (1 - k^2) X^2 + k^2 - 1$，$Q_2 = 1 - k^2 (1 - X^2)^2$；在双纽线情形 $k^2 = 1 / 2$ 下倍角公式进一步化简，因为 $1 + 2 "cn"^2 - "cn"^4$ 恒为正。

Landen 变换用模的代数变换改变周期。下降变换把 $k_1$ 送到 $(1 - k_1') / (1 + k_1')$，上升变换把 $k$ 送到 $2 sqrt(k) / (1 + k)$，并有
$ K(frac(1 - k_1', 1 + k_1')) = frac(1 + k_1', 2) K(k_1) $，$ K(frac(2 sqrt(k), 1 + k)) = (1 + k) K(k) $。
当 $0 < k_1 < 1$ 时下降变换使 nome 平方。函数关系由
$ "sn"((1 + k_1') u, k) = frac((1 + k_1') "sn"(u, k_1) "cn"(u, k_1), "dn"(u, k_1)) $
给出，振幅的和与差则分别由 $"am"((1 + k_1') u, k)$ 与 $arcsin(k "sn"((1 + k_1') u, k))$ 表达。Glaisher 附属函数满足二次恒等式与一阶方程，例如 $(frac(dif, dif u) "ds")^2 = ("ds"^2 - (1 - k^2)) ("ds"^2 + k^2)$；$"sn"$、$"cn"$、$"sd"$、$"ds"$ 各自满足 Duffing 型二阶方程，在 $k^2 = 1 / 2$ 时退化为三次方程。

#theorem[复雅可比椭圆函数][
由 theta 函数乘积之商定义的 $"sn"(z, k)$、$"cn"(z, k)$、$"dn"(z, k)$ 在实轴上与实函数一致，在 $k = 0$ 时化为 $sin z$、$cos z$、$1$。当 $0 < k^2 < 1$ 时它们在 $bb(C)$ 上亚纯，极点恰好是 $2 m K + (2 n + 1) K' i$，并在极点之外满足加法定理与两条勾股型恒等式。
]
#proof[theta 函数的零点给出极点格；实轴上的一致性由 theta 乘积取实值得到，复恒等式则由解析延拓从实轴推到全平面。]

在极点之外，三条函数在两点取值同时相同当且仅当两点之差属于周期格 $4 K bb(Z) + 4 K' i bb(Z)$；若 $z_1 + z_2 + z_3 + z_4 = 0$，则 $bb(C)^3$ 中的四点 $("cn"(z_j, k), "sn"(z_j, k), "dn"(z_j, k))$ 共面。以 theta 函数实现时，模 $k(tau) = theta_(10)(tau, 0)^2 / theta_(00)(tau, 0)^2$ 在 $S(tau) = -1 / tau$ 与 $T(tau) = tau + 1$ 下分别变为 $k'(tau)$ 与 $i k(tau) / k'(tau)$，相应地 $"sn"(z, k(-1 / tau)) = -i "sc"(i z, k(tau))$，$"sn"(k'(tau) z, k(tau + 1)) = k'(tau) "sd"(z, k(tau))$。

作为对实函数的整体延拓，对任意实模 $k$ 可定义 $"sn"$、$"cn"$、$"dn"$：$k^2 = 1$ 时取 $tanh u$ 与 $1 / cosh u$，$k^2 > 1$ 时用倒数模 $k^(-1)$ 归约，此时仍有 $"sn"^2 + "cn"^2 = 1$、$"dn"^2 + k^2 "sn"^2 = 1$ 与 $abs("sn") <= 1$。当 $k^2 != 1$ 时，$"cn" "sn"$、$"sn" "dn"$、$"dn" "cn"$、$"sn"^2$ 与 $1$ 在任一非退化紧区间上线性无关；在 $k^2 = 1$ 时 $"cn" = "dn"$，此时仅 $tanh / cosh$、$tanh^2$ 与 $1$ 构成无关组。

#definition[不完全贝塔函数][
对实数 $a, b, z$，亚纯不完全贝塔函数定义为
$ B_z(a, b) = z^a sum_(j = 0)^infinity frac((1 - b)_j, j! (a + j)) z^j $，
其中 $(c)_j$ 为 Pochhammer 符号；其第一参数缩放伴随为 $tilde(B)_z(a, b) = z^a {}_2F_1(a, 1 - b; a + 1; z)$。
]

#theorem[不完全贝塔函数的积分表示、导数与反射][
设 $a + n != 0$ 对一切 $n in bb(N)$ 成立。若 $0 < a$ 且 $0 <= z < 1$，则对任意实数 $b$ 有 $ B_z(a, b) = integral_0^z t^(a - 1) (1 - t)^(b - 1) dif t $；在 $(0, 1)$ 上 $ frac(dif, dif z) B_z(a, b) = z^(a - 1) (1 - z)^(b - 1) $；若 $b$ 不是整数，则 $ B_z(a, b) + B_(1 - z)(b, a) = frac(Gamma(a) Gamma(b), Gamma(a + b)) $。
]
#proof[把二项式级数逐项积分并与欧拉积分比较，导数公式由定义级数逐项求导得到，反射恒等式则由两个积分在代换 $t |-> 1 - t$ 下拼接而成。]

同一展开还给出递推 $(a + b) B_z(a + 1, b) + z^a (1 - z)^b = a B_z(a, b)$ 与缩放关系 $a B_z(a, b) = tilde(B)_z(a, b)$；例如 $B_(1/2)(1, -1/2) = 2 sqrt(2) - 2$。与之平行，正则化 Kummer 合流超几何函数 $ tilde(M)(a; b; x) = sum_(n = 0)^infinity frac((a)_n, n! Gamma(b + n)) x^n $ 对一切实参数绝对收敛，并在 Gamma 函数的非正整数极点处保持解析；它满足 Kummer 变换 $tilde(M)(a; b; x) = e^x tilde(M)(b - a; b; -x)$ 与求导公式 $frac(dif, dif x) tilde(M)(a; b; x) = a tilde(M)(a + 1; b + 1; x)$。当 $a > 0$ 时，指数型生成级数给出 $ sum_(n = 0)^infinity frac(x^n, n!) (1 - a - n)_k = (-1)^k Gamma(a) tilde(M)(a; a - k; x) $，而未正则化的 $M(a; a - k; x)$ 在 $k -> infinity$ 时趋于 $1$。

最后一组对象来自自旋玻璃模型。Ising 超立方体 $cal(Q)_N = \{ -1, 1 \}^N$ 上有单点自旋翻转 $F_j$ 与归一化重叠 $ r_N(sigma, tau) = frac(1, N) sum_(j = 1)^N sigma_j tau_j $；对严格递增的 $p$ 元组 $1 <= j_1 < dots < j_p <= N$ 取中心化高斯耦合便得到 $p$-自旋哈密顿量，经典随机能量模型与量子随机能量模型的压力在热力学极限下都有确定的极限。
