== Rudin–Shapiro 多项式的刚性、矩与均匀分布

设 $P_0 = Q_0 = 1$，并由耦合递推 $P_(k+1) = P_k + X^(2^k) Q_k$、$Q_(k+1) = P_k - X^(2^k) Q_k$ 归纳定义两列复系数多项式。称 $p$ 为参数 $n$ 的酉模多项式，若 $"deg" p <= n$ 且 $abs(p_j) = 1$（$0 <= j <= n$）；此时 $p$ 恰为 $n$ 次，其系数向量的 $ell^2$ 范数等于 $sqrt(n + 1)$。$P_k$ 是参数 $2^k - 1$ 的酉模多项式，故 $X P_k$ 是 $2^k$ 次 Littlewood 多项式。

#theorem[单位圆上的范数恒等式][对任意 $abs(z) = 1$，有 $abs(P_k(z))^2 + abs(Q_k(z))^2 = 2^(k+1)$；等价地，对一切实数 $t$ 有 $abs(P_k(e^(i t)))^2 + abs(Q_k(e^(i t)))^2 = 2^(k+1)$。]

#proof[对 $k$ 归纳：递推式在单位圆上给出 $abs(P_(k+1)(z))^2 + abs(Q_(k+1)(z))^2 = 2 (abs(P_k(z))^2 + abs(Q_k(z))^2)$，而初值为 $2$。]

由反演关系 $Q_k(-z) = (-1)^(k-1) z^(2^k - 1) P_k(z^(-1))$（$k >= 1$）得 $abs(Q_k(-z)) = abs(P_k(z))$，因而 $P_k$ 与 $Q_k$ 的 $L^q$ 范数相等，Mahler 测度也相等。令 $u_k(t) = P_k(e^(i t)) / sqrt(2^(k+1))$，$v_k(t) = Q_k(e^(i t)) / sqrt(2^(k+1))$，则 $(u_k(t), v_k(t))$ 恒在单位球面上，$u_k$ 连续且以 $2 pi$ 为周期。二进谱由如下消失现象刻画：双次数为 $(a, b)$ 的单项式 $u^i v^(a - i) overline(u)^j overline(v)^(b - j)$ 与 $e^(- i ell 2^k t)$ 之积的积分，在 $ell$ 落在 $lr([-b, a])$ 之外时为零。实系数多项式的模平方水平集总是有限的：若 $p(0) != 0$ 且 $"deg" p >= 1$，则 $abs(p(e^(i t)))^2 = c$ 在 $lr([0, 2 pi))$ 内的解不超过 $2 "deg" p$ 个；特别地，$abs(P_k(e^(i t)))^2 = c$ 在一个周期内至多有 $2^(k+1) - 2$ 个解。

双齐次形式 $F(u, v, u', v') = sum_(i, j) c_(i j) u^i v^(a - i) u'^j v'^(b - j)$ 的系数表按 Bombieri 权 $sqrt(binom(a, i) binom(b, j))$ 正交化。

#definition[Bombieri 空间与 Walsh 替换][双次数 $(a, b)$ 的双齐次形式空间在内积 $lr((F, G)) = sum_(i, j) overline(c_(i j)) d_(i j) / (binom(a, i) binom(b, j))$ 下是有限维复 Hilbert 空间，记作 $cal(B)_(a, b)$。把 $(u, v, u', v')$ 换成 $((u + v) / sqrt 2, (u - v) / sqrt 2, (u' + v') / sqrt 2, (u' - v') / sqrt 2)$ 所诱导的代入算子 $U_(a, b)$ 保持该内积，因而是酉算子。]

#theorem[函数方程的刚性][设 $d >= 1$ 且 $abs(mu) = 1$。若有限支撑的 Laurent 族 $F_ell$（$ell in s$）由 $d$ 次齐次形式组成，且 $sum_(ell in s) mu^ell F_ell(x, y)$ 满足齐次 Rudin–Shapiro 函数方程，则 $F_ell = 0$ 对一切 $ell in s$ 成立；$d = 0$ 时非零常数已给出反例。设 $abs(zeta) = 1$，若双次数为 $(a, b)$ 的 Laurent 族 $Psi_ell$ 满足双齐次函数方程，则当 $a != b$ 时 $Psi_ell = 0$ 对一切 $ell$ 成立；当 $a = b$ 时该族仅在 $ell = 0$ 处非零，且 $Psi_0 = c (u u' + v v')^a$。]

#proof[齐次情形由 $d + 1$ 个形式 $(x + y)^(d - r) (x - y)^r$ 的线性无关性及齐次多项式系数的唯一性推出。双齐次情形先注意：沿斜对角线 $(x, y, -y, x)$ 消失的双次数 $(a + 1, b + 1)$ 形式必以 $u u' + v v'$ 为因子，比较系数即得非对角结论；对角情形唯一的不变形式是 $(u u' + v v')^a$。]

把各频率层拼成 $cal(W)_(a, b) = plus.o.big_(ell = -b)^a cal(B)_(a, b)$，并以 $Pi_r$ 记权为 $(a - i) - (b - j) = r$ 的单项式所张成子空间上的正交投影。定义转移算子 $(T_(a, b) x)_ell = U_(a, b) (sum_(r = -b)^a Pi_r x_(2 ell - r))$。

#lemma[Bombieri 转移算子][算子 $T_(a, b)$ 是收缩：$norm(x)^2 - norm(T_(a, b) x)^2$ 等于所有满足 $2 divides.not (m + r)$ 的分量 $Pi_r x_m$ 的范数平方之和。因此 $T_(a, b)$ 的酉模特征向量恰对应函数方程的解：$a != b$ 时不存在非零者；$a = b$ 时它们都是零频率上的向量 $E_a$（对应 $(u u' + v v')^a$）的倍数，特征值为 $1$。]

记 $Phi_k$ 为第 $k$ 个二进傅里叶矩向量，其第 $ell$ 层的系数为 Bombieri 权乘以 $u_k^i v_k^(a - i) overline(u_k)^j overline(v_k)^(b - j)$ 与 $e^(- i ell 2^k t)$ 之积的积分平均。递推关系 $Phi_(k+1) = T_(a, b) Phi_k$ 给出 $Phi_k = T_(a, b)^k Phi_0$。有限维空间上的收缩算子若没有模为 $1$ 的特征值，则其迭代趋于零；结合上述分类，并注意 $lr((E_a, Phi_0)) = 1$ 与 $norm(E_a)^2 = a + 1$，即得如下定理。

#theorem[Rodgers 混合矩定理][当 $k -> infinity$ 时，
$ 1 / (2 pi) integral_0^(2 pi) u_k(t)^a overline(u_k(t))^b dif t -> delta_(a, b) / (a + 1). $]

#corollary[闭圆盘上的连续均匀分布与 Saffari 渐近][设 $overline(D)$ 为闭单位圆盘。对任意连续函数 $f : overline(D) -> CC$，有
$ 1 / (2 pi) integral_0^(2 pi) f(u_k(t)) dif t -> 1 / pi integral_(overline(D)) f(z) dif A(z). $
特别地，对任意 $q > 0$ 有 $M_q(P_k) / sqrt(2^(k+1)) -> (q / 2 + 1)^(-1 / q)$。]

#proof[圆盘上的单项式积分满足 $1 / pi integral_(overline(D)) z^a overline(z)^b dif A(z) = delta_(a, b) / (a + 1)$，故混合矩定理经多项式逼近推广到连续函数；取 $f(z) = abs(z)^q$ 并作径向代换即得 $L^q$ 渐近。]

连续性假设还可以减弱。若 $E$ 是开单位圆盘内的 Jordan 可测集（边界面积为零），则 $u_k(t) in E$ 的时刻集合的测度趋于 $2 m_2(E)$，这就是 Montgomery 均匀分布定理；其平方模形式断言，对 $0 <= alpha <= beta <= 1$，$abs(u_k(t))^2 in lr([alpha, beta])$ 的时刻测度趋于 $2 pi (beta - alpha)$，从而 $abs(P_k(e^(i t)))^2$ 最终集中在 $2^k$ 附近。Jordan 可测性不可去掉：存在测度为零的 Borel 集 $E$，使 $u_k$ 与 $v_k$ 落入其中的时刻集合的测度都不趋于零。
