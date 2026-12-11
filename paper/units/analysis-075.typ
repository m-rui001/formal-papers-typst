== 加权解析函数空间与加权复合算子

设 $bb(D) = lr(\{ z in bb(C) | abs(z) < 1 \})$ 为开单位圆盘。圆盘上的径向权是指在 $[0, 1)$ 上严格正、连续、不增并且在 $t -> 1$ 时趋于 $0$ 的函数 $v$；附加 $v(0) = 1$ 时称其为规范化的。整函数情形所用的权是 $[0, infinity)$ 上严格正、连续、不增，并且对每个 $k$ 都有 $t^k v(t) -> 0$ 的函数。权序列则从另一个方向给出这族权的来源。

#definition[权与加权空间][
对同一类的两个权 $v_1, v_2$，若存在 $C >= 1$ 使 $v_2(t) <= C v_1(t)$ 处处成立，记 $v_1 prec v_2$；互相控制时记 $v_1 tilde.eq v_2$。称权为对数凸的，若 $t |-> -log v(e^t)$ 在其定义域上是凸函数；圆盘权还常换成平移权 $w(t) = (1 - t) v(t)$。

设 $M = (M_p)_(p in bb(N))$ 为正数序列，满足 $M_0 = 1$ 与 $M_p^(1/p) -> infinity$。称 $M$ 为对数凸的，若对 $p >= 1$ 有 $M_p^2 <= M_(p-1) M_(p+1)$；称其具有适度增长性，若存在 $C >= 1$ 使 $M_(p+q) <= C^(p+q+1) M_p M_q$。它的伴随函数定义为 $omega_M(t) = sup_p log frac(M_0 t^p, M_p)$（$t > 0$），由此得到整函数权 $v_M(t) = e^(-omega_M(t))$ 与圆盘权 $v_(M,bb(D))(t) = e^(-omega_M(1/(1-t)))$。序列之间的比较由 $(M_p/N_p)^(1/p)$ 是否有界以及是否趋于 $0$ 给出，分别称为增长控制与严格增长控制。Gevrey 序列 $(p!)^s$ 是规范化的对数凸权序列，而常值序列 $1$ 不是权序列。

给定权 $v$，$H_v^infinity(bb(D))$ 是圆盘上全纯且 $abs(f(z)) v(abs(z))$ 有界的函数所成的空间，$H_v^0(bb(D))$ 是其中加权模在 $abs(z) -> 1$ 时趋于 $0$ 的函数构成的闭子空间；整函数的情形同样定义 $H_v^infinity(bb(C))$ 与 $H_v^0(bb(C))$。
]

#theorem[加权空间的基本性质][
每个 $H_v^infinity$ 与 $H_v^0$ 都是完备的，$H_v^0$ 等距地嵌入 $H_v^infinity$，单项式 $z |-> z^n$ 属于这两个空间。若 $v_1 prec v_2$，则有连续的线性包含 $H_(v_1)^infinity arrow.r.hook H_(v_2)^infinity$。在整函数的情形，范数收敛蕴含逐点收敛，点值映射 $f |-> f(z)$ 连续且其范数不超过 $v(abs(z))^(-1)$，多项式在 $H_v^0(bb(C))$ 中按范数稠密。
]

更一般地，可以取圆盘上连续且严格正的权 $nu$。此时 $H_nu^infinity(bb(D))$ 是使 $norm(f)_nu = sup_(z in bb(D)) nu(z) abs(f(z))$ 有限的全纯函数空间，它仍是 Banach 空间，逐点估计 $abs(f(z)) <= nu(z)^(-1) norm(f)_nu$ 在每个紧子集上一致成立。取 $nu(z) = (1 - abs(z)^2)^alpha$ 得到增长空间 $A^(-alpha)(bb(D))$；取常值权 $1$ 则回到 $H^infinity(bb(D))$，其中的单项式范数恒为 $1$。

当 $-1 < alpha$ 时，规范化的加权面积测度 $dif A_alpha(z) = frac(alpha + 1, pi) (1 - abs(z)^2)^alpha dif A(z)$ 是圆盘上的概率测度，其径向矩由 Beta 积分给出。相应的加权 Bergman 空间 $A_alpha^p(bb(D))$（$0 < p < infinity$）是完备的准 Banach 空间；当 $p >= 1$ 时，它与未规范化的加权 Bergman 空间只相差一个依赖于 $alpha$ 的常数因子。

圆盘上的对合自同构 $sigma_a(z) = frac(a - z, 1 - overline(a) z)$ 交换 $a$ 与 $0$，并满足 $1 - abs(sigma_a(z))^2 = frac((1 - abs(a)^2)(1 - abs(z)^2), abs(1 - overline(a) z)^2)$。以它为基础的检验函数为 $f_(a, gamma, k)(z) = (frac(1 - abs(a)^2, (1 - overline(a) z)^2))^gamma sigma_a(z)^k$。

#theorem[检验函数、单项式与乘子][
函数 $f_(a, gamma, k)$ 关于 $(a, z)$ 连续且关于 $z$ 全纯，它在 $a$ 处低于 $k$ 阶的导数消失，而 $k$ 阶导数满足
$ f_(a, gamma, k)^((k))(a) = (-1)^k k! (1 - abs(a)^2)^(-(k + gamma)) $.
取 $gamma = 0$ 与 $gamma = alpha$ 分别得到 $H^infinity(bb(D))$ 与 $A^(-alpha)(bb(D))$ 中的检验函数，后者的范数与 $(k + 1)^(-alpha)$ 同阶。

在 $A_alpha^p(bb(D))$ 中，点值与各阶导数均有按 $(1 - abs(z)^2)^(-(k + (alpha + 2)/p))$ 衰减的估计，单项式范数满足 $norm(z^m) asymp (m + 1)^(-(alpha + 1)/p)$。当 $p = 2$ 时有 Parseval 恒等式 $norm(f)^2 = sum_n c_(alpha, n) abs(a_n)^2$，其中 $a_n$ 为 Taylor 系数，$c_(alpha, n) = n! frac(Gamma(alpha + 2), Gamma(n + alpha + 2))$；并且 $alpha$ 增大时 $L^2(dif A_alpha)$ 范数不增。

设 $-1 < alpha <= beta$。全纯函数 $g$ 是 $A_alpha^2(bb(D))$ 到 $A_beta^2(bb(D))$ 的逐点乘子，当且仅当 $g in A^(-(beta - alpha)/2)(bb(D))$；径向膨胀 $z |-> g(a z)$（$abs(a) < 1$）不增大乘子范数。模型乘子 $g_0(z) = (1 - z^2)^(-(beta - alpha)/2)$（$alpha < beta$）的乘子范数满足
$ norm(g_0)_M^2 <= 2^(-(beta - alpha)) frac(Gamma(beta + 2), Gamma(alpha + 2)) (frac(Gamma(1 + alpha/2), Gamma(1 + beta/2)))^2 $.
]

#proof[点值与导数估计由圆盘上的 Cauchy 估计给出，单项式范数的阶则由径向积分的 Beta 矩公式算出，Parseval 恒等式来自单项式系的正交性。乘子的刻画在增长空间与核函数检验之间互相转换；模型乘子的界归结为 Legendre 的 Gamma 倍元公式与 Gauss 超几何求和定理。]

设 $H^2$ 为单位圆盘上的 Hardy 空间，$k_w$ 为 Szegő 再生核。对 $psi in H^infinity(bb(D))$ 与圆盘的全纯自映射 $phi$，解析 Toeplitz 算子 $T_psi$ 由 $(T_psi x)(z) = psi(z) x(z)$ 唯一确定，加权复合算子定义为 $W_(psi, phi) = T_psi C_phi$。旋转给出的酉共轭把 $W_(psi, phi)$ 变为符号旋转后的同类算子，因而谱在旋转下不变。

#theorem[加权复合算子的谱][
算子范数满足 $norm(T_psi) = sup_(z in bb(D)) abs(psi(z))$，伴随算子在再生核上的作用为 $T_psi^* k_w = overline(psi(w)) k_w$ 与 $W_(psi, phi)^* k_w = overline(psi(w)) k_(phi(w))$。复合算子 $C_phi$ 可逆当且仅当 $phi$ 有全纯的双侧逆；$W_(psi, phi)$ 可逆当且仅当 $T_psi$ 与 $C_phi$ 均可逆。

若迭代 $phi^((n))$ 在圆盘上一致收敛于 $a$，则 $0$ 属于 $W_(psi, phi)$ 的谱；若 $psi$ 在 $a$ 处连续，则 $sigma(W_(psi, phi)) subset sigma(psi(a) C_phi)$。对每个 $n$ 还有
$ sigma(W_(psi, phi)) union \{0\} = sigma(W_(psi^((n)), phi)) union \{0\} $.
若 $psi(a) != 0$，则 $psi(a) C_phi$ 的每个特征值都属于 $W_(psi, phi)$ 的近似点谱；若 $C_phi$ 的点谱在谱中稠密，则两个谱相等。
]

#proof[伴随作用由再生核的再生性质直接算出，范数公式的下界取自再生核、上界来自 $H^infinity$ 的乘子作用。谱包含关系利用符号替换 $psi |-> psi^((n))$（其中 $psi^((n)) = psi compose phi^((n))$）下迭代算子之间的关系，并结合近似点谱在一致收敛下的稳定性；可逆性部分则由分解 $W_(psi, phi) = T_psi C_phi$ 与复合算子可逆性的刻画得到。]
