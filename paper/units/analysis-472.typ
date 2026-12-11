== 单位圆盘上的 Hardy 空间与 Bergman 空间

设 $bb(D) = lr(\{ z in bb(C) | abs(z) < 1 \})$ 为开单位圆盘，$dif A$ 为其面积测度，$bb(T)$ 为单位圆周，$dif sigma$ 为 $bb(T)$ 上的归一化弧长测度。对圆盘上的全纯函数 $f$ 及 $0 <= r < 1$，记圆周 $L^p$ 均值
$ M_p(r, f) = frac(1, 2 pi) integral_0^(2 pi) abs(f(r e^(i theta)))^p dif theta. $

#definition[Hardy 空间][设 $0 < p < infinity$。$H^p(bb(D))$ 是由所有满足 $sup_(0 <= r < 1) M_p(r, f) < infinity$ 的全纯函数组成的 $bb(C)$-线性空间，赋拟范数 $norm(f) = (sup_(0 <= r < 1) M_p(r, f))^(1/p)$。当 $1 <= p < infinity$ 时它是 Banach 空间；当 $0 < p < 1$ 时它按距离 $norm(f - g)^p$ 成为完备的平移不变 F-空间。]

点值泛函总是连续的：对 $z in bb(D)$ 有
$ abs(f(z)) <= lr((frac(1 + abs(z), 1 - abs(z))))^(1/p) norm(f). $
此外每个 $f in H^p(bb(D))$ 均可写成 $f = u_1 u_2$，其中 $u_1, u_2 in H^(2p)(bb(D))$ 且 $norm(u_j) <= norm(f)^(1/2)$。该分解把一般指数的问题化为平方可积情形。

#theorem[径向边界极限][设 $0 < p < infinity$ 且 $f in H^p(bb(D))$。则当 $r$ 递增趋于 $1$ 时，$f(r e^(i theta))$ 对几乎处处的 $theta$ 收敛于边界函数 $f^*$，且 $f^* in L^p(bb(T))$，
$ norm(f)^p = integral_(bb(T)) abs(f^*(zeta))^p dif sigma(zeta), quad integral_(bb(T)) abs(f(r zeta) - f^*(zeta))^p dif sigma(zeta) -> 0. $]
#proof[借助平方根分解可设 $p$ 足够大；此时由径向切片的一致有界性与 Fatou 定理得到几乎处处的极限，边界函数的可积性以及切片按 $L^p$ 收敛则由有界全纯函数的逼近与单调性推出。]

#theorem[Littlewood–Paley 公式][设 $1 <= p < infinity$，$f$ 在 $bb(D)$ 上全纯。则 $f in H^p(bb(D))$ 当且仅当函数
$ z mapsto abs(f(z))^(p - 2) abs(f'(z))^2 log frac(1, abs(z)) $
关于面积测度可积；此时
$ norm(f)^p = abs(f(0))^p + frac(p^2, 2) integral_(bb(D)) abs(f(z))^(p - 2) abs(f'(z))^2 log frac(1, abs(z)) dif A(z). $]
#proof[在半径 $r$ 的圆盘上对 $M_p(r, f)$ 作分部积分，得到含对数面积积分的定量恒等式，再令 $r$ 趋于 $1$。]

由此得到一串连续嵌入：Dirichlet 空间 $D^2(bb(D))$ 连续嵌入 BMOA 空间，BMOA 空间连续嵌入每个 $H^p(bb(D))$。

#definition[加权 Bergman 空间][设 $alpha > -1$，$1 <= p < infinity$。在 $bb(D)$ 上取测度 $dif A_alpha (z) = (1 - abs(z)^2)^alpha dif A(z)$，其总质量为 $frac(1, alpha + 1)$。$A_alpha^p(bb(D))$ 是由所有满足 $integral_(bb(D)) abs(f)^p dif A_alpha < infinity$ 的全纯函数组成的 Banach 空间，范数取 $L^p$ 范数。]

点值估计
$ abs(f(z)) <= (alpha + 1)^(1/p) (1 - abs(z)^2)^(-(alpha + 2)/p) norm(f) $
是最佳的，单项式的范数可由 Gamma 函数精确算出。函数由其在原点的 Taylor 级数唯一决定，解析多项式在其中稠密，径向膨胀算子 $f mapsto (z mapsto f(r z))$ 是收缩算子并随 $r$ 趋于 $1$ 强连续。$H^p(bb(D))$ 以范数不超过 $(alpha + 1)^(-1/p)$ 的方式连续嵌入 $A_alpha^p(bb(D))$。

#theorem[复合算子的范数][设 $phi$ 是 $bb(D)$ 的全纯自映射。则 $C_phi f = f compose phi$ 是 $A_alpha^p(bb(D))$ 上的有界算子，并且
$ lr((frac(1, 1 - abs(phi(0))^2)))^((alpha + 2)/p) <= norm(C_phi) <= lr((frac(1 + abs(phi(0)), 1 - abs(phi(0)))))^((alpha + 2)/p). $
特别地，若 $phi(0) = 0$，则 $norm(C_phi) = 1$。]
#proof[上界由保原点自映射情形的 Littlewood 从属原理与 Möbius 共轭给出；下界取归一化的核函数作为检验函数。]

在 $p = 2$ 时这些空间具有 Hilbert 结构。

#theorem[加权 Bergman 投影][设 $alpha > -1$。则 $A_alpha^2(bb(D))$ 是 $L^2(bb(D), dif A_alpha)$ 的闭子空间，
$ K_alpha (z, w) = (alpha + 1) (1 - bar(z) w)^(-(alpha + 2)) $
是其再生核，而 $n$ 阶导数的再生核由 $w^n (1 - bar(z) w)^(-(alpha + n + 2))$ 乘以相应常数给出。正交投影 $P_alpha$ 是范数等于 $1$ 的自伴幂等算子。]
#proof[单项式 $z^n$ 在该空间中两两正交且范数可精确计算，由此得到完备正交基与核函数的展开；闭性由点值泛函的连续性得到。]

更一般地，对几乎处处可测、严格正且有限、倒数局部可积的权 $w$，令 $dif mu_w = w dif A$；测度加权的解析与调和 Bergman 空间 $A^2(w)$、$b^2(w)$ 都是 Hilbert 空间，并具有 Riesz 再生核。对标准径向权 $w(z) = (alpha + 1)(1 - abs(z)^2)^alpha$，调和空间中的每个元素唯一地分解为 $g + bar(h)$，其中 $g, h$ 全纯且 $g(0) = 0$。

Taylor 系数在 $H^p$ 中满足 $abs(hat(f)(n)) <= C (n + 1)^(1/p) norm(f)$，$p = 2$ 时有 Parseval 恒等式。对 $0 < p <= 2$，置 $s = 1/p - 1/2$，则加权平方和 $sum_(n >= 0) (1 + n^2)^(-s) abs(hat(f)(n))^2$ 收敛，且指数 $s$ 不能减小。复合与 Nevanlinna 计数函数相联系：若 $phi$ 是圆盘的全纯自映射，则对 $g in H^2(bb(D))$，
$ norm(g compose phi)^2 = abs(g(phi(0)))^2 + 2 integral_(bb(D)) abs(g'(w))^2 N_phi (w) dif A(w), $
其中 $N_phi$ 按零点重数计数。

边界值还给出算子理论：对 $1 < p < infinity$，M. Riesz 投影 $P_+$ 是 $L^p(bb(T))$ 上的有界算子，它保持非负 Fourier 模态并在 $H^p(bb(D))$ 的边界值上恒等。于是对每个 $phi in L^infinity(bb(T))$，Toeplitz 算子 $T_phi f = P_+(phi f^*)$ 在 $H^p(bb(D))$ 上有界；当符号为解析函数时它是乘法算子，当符号为共轭解析函数时它按符号的乘法性质复合。在 $p = 2$ 时其范数不超过符号范数。

边界奇性由幂函数给出：$z mapsto (1 - z)^(-s)$ 属于 $H^p(bb(D))$ 当且仅当 $Re s < 1/p$，属于 $A^p(bb(D))$ 当且仅当 $p Re s < 2$。多项式在 $H^p(bb(D))$ 中稠密，但在 $H^infinity(bb(D))$ 中不稠密。若把圆周均值限制在一段弧 $[A, B]$ 上，则得到局部化 Hardy 空间 $H^p_[A, B]$；它与各指数的交空间都是完备的 Baire 空间，弧长不小于 $2 pi$ 时与通常的 $H^p$ 空间等价。
