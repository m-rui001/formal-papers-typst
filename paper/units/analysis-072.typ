== 度限制多项式凸包、径向 Bergman 空间与径向极限代数

设 $iota$ 为有限指标集，$K subset bb(C)^iota$，$d$ 为自然数或无穷。$K$ 的 $d$-多项式凸包 $cal(P)_d(K)$ 由总次数不超过 $d$ 的多项式刻画：$z in cal(P)_d(K)$ 当且仅当对每个这样的多项式 $P$ 及实数 $c$，只要 $abs(P(w)) <= c$ 对一切 $w in K$ 成立，就有 $abs(P(z)) <= c$。

#definition[几何凸包与 Oka 凸包][几何 $d$-凸包 $cal(P)^g_d(K)$ 由这样的 $z_0$ 组成：对每个在 $z_0$ 处消失、次数不超过 $d$ 的多项式 $P$，存在 $r >= 0$ 使 $lr(\{ z | P(z) = r \}) inter K$ 非空。Oka $d$-凸包 $cal(P)^"Oka"_d(K)$ 进一步对连续依赖于参数 $t >= s$、各切片为次数不超过 $d$ 的多项式的代数超曲面族 $F_t$ 提出要求：若 $F_s(z_0) = 0$，且超曲面 $lr(\{ z | F_t(z) = 0 \})$ 随 $t -> infinity$ 逃向无穷，则存在 $t >= s$ 使该超曲面与 $K$ 相交。]

称 $K$ 为 $d$-多项式凸，若 $cal(P)_d(K) subset K$；若存在有限的 $d$ 使之成立，则称 $K$ 有限多项式凸。

#theorem[Stolzenberg 特征][设 $K subset bb(C)^iota$ 紧。则
$ cal(P)(K) = cal(P)_infinity(K) = cal(P)^g_infinity(K) = cal(P)^"Oka"_infinity(K) = inter.big_(d in bb(N)) cal(P)_d(K) = inter.big_(d in bb(N)) cal(P)^"Oka"_d(K). $
特别地，$K$ 多项式凸当且仅当对每个 $z_0 in.not K$ 存在逃向无穷的代数超曲面族把 $z_0$ 与 $K$ 分离。]

#proof[可数交等式由多项式次数的有限性得到；Oka 方向的包含关系是 Stolzenberg 的超曲面族构造，其余方向由定义与最大值原理直接推出。]

当 $d = 1$ 时，$cal(P)_1(K)$ 恰为 $K$ 的实凸包。平面上，若 $K$ 紧且多项式凸，则 $cal(P)^"Oka"_1(K) = K$。

设 $omega$ 为 $[0, 1)$ 上的有限正 Borel 测度。若存在 $C > 0$ 使 $omega([r, 1)) <= C omega([(1+r)/2, 1))$ 对一切 $r in [0, 1)$ 成立，则称 $omega$ 属于径向倍增类 $hat(cal(D))$。此类测度在 $(0, 1)$ 上有严格正的尾：只要 $omega([0, 1)) > 0$，就有 $omega([r, 1)) > 0$ 对每个 $0 < r < 1$ 成立。

#theorem[矩倍增刻画][设 $omega$ 为 $[0, 1)$ 上的有限 Borel 测度，且对每个 $0 < r < 1$ 有 $omega([r, 1)) > 0$。以 $omega_n$ 记 $omega$ 的 $n$ 阶径向矩。则 $omega in hat(cal(D))$ 当且仅当存在 $C > 0$ 使 $omega_n <= C omega_(2n)$ 对一切 $n$ 成立。]

#proof[两个方向都是把尾区间上的质量与矩互相估计。]

Lebesgue 测度以常数 $2$ 属于该类；$0$ 处的点质量虽满足矩不等式，却不属于该类。

#definition[测度加权 Bergman 空间][设 $mu$ 为集中在单位圆盘上的有限 Borel 测度。$L_a^2(mu)$ 由单位圆盘上全纯且平方可积的函数组成，圆盘外以零延拓。若全纯子空间在 $L^2(mu)$ 中闭，且在每个紧子集上点值由 $L^2(mu)$ 范数一致控制，则称 $mu$ 具有 Bergman 再生核 Hilbert 空间性质。]

在此条件下 $L_a^2(mu)$ 是 Hilbert 空间，点值泛函连续，其再生核 $K_mu$ 满足 $f(w) = integral f(z) overline(K_mu(z, w)) dif mu(z)$，具有 Hermite 对称性，并由全纯性与平方可积性唯一确定。给定 $[0, 1)$ 上的有限 Borel 测度 $omega$，令 $omega times m$ 为单位圆盘上的径向测度 $dif(omega times m)(r e^(i theta)) = dif omega(r) dif theta / pi$。单项式在其下正交：当 $m = n$ 时 $integral overline(z^m) z^n dif(omega times m) = 2 integral_0^1 r^(2n+1) dif omega$，否则积分为零。

#theorem[径向 Bergman 核][设 $omega$ 为 $[0, 1)$ 上的有限 Borel 测度。则 $omega times m$ 具有 Bergman 再生核 Hilbert 空间性质，当且仅当对每个 $0 < r < 1$ 有 $omega([r, 1)) > 0$。此时
$ K_(omega times m)(z, w) = sum_(n=0)^infinity c_n (z overline(w))^n, quad c_n^(-1) = 2 integral_0^1 r^(2n+1) dif omega. $]

取 $omega$ 为 Lebesgue 测度即得面积测度，其核为 $(1 - z overline(w))^(-2)$。

设 $f$ 在单位圆盘上全纯且导数处处不为零，则称 $f$ 局部单叶；其预 Schwarz 导数为 $P_f = f'' / f'$，预 Schwarz 范数为 $norm(P_f) = sup_(abs(z) < 1) (1 - abs(z)^2) abs(P_f(z))$。

#theorem[预 Schwarz 估计][单位圆盘上每个规范化单叶函数满足 $(1 - abs(z)^2) abs(P_f(z)) <= 6$，从而 $norm(P_f) <= 6$；函数 $z / (1+z)$ 的范数恰为 $4$。阶 $alpha >= 0$ 的星形函数是规范单叶的，因而局部单叶并满足同一界。]

若 $p$ 在单位圆盘上全纯且 $alpha <= op("Re") p <= beta$，则 $(1 - abs(z)^2) abs(p'(z)) <= 2 (beta - alpha) / pi$，差商形式及其 Bloch 型收缩的对数导数变体有相同的界。

在多圆盘一侧，令 $bb(T)^d$ 上的测度为归一化 Haar 概率测度，$H^2(bb(T)^d)$ 是 $L^2(bb(T)^d)$ 中由非负多重指标 Fourier 模生成的闭子空间；它恰由至少一个坐标为负的 Fourier 系数全为零的元素组成，并以 $e_alpha$ 为标准正交基。对 $f in H^2(bb(T)^d)$，内部幂级数 $F(z) = sum_alpha hat(f)(alpha) product_i z_i^(alpha_i)$ 在单位多圆盘上绝对收敛，满足 $abs(F(z)) <= norm(f) product_i (1 - abs(z_i)^2)^(-1/2)$，且由 $F$ 唯一确定 $f$。

对 $phi in L^infinity(bb(T)^d)$，Toeplitz 算子 $T_phi$ 是乘以 $phi$ 后再向 $H^2(bb(T)^d)$ 作正交投影；其矩阵元为 $chevron.l e_alpha, T_phi e_beta chevron.r = hat(phi)(alpha - beta)$，伴随为 $T_(overline(phi))$，且 $norm(T_phi) <= norm(phi)_infinity$。坐标移位 $T_(z_i)$ 是等距算子，两两交换并与彼此的伴随交换，而且是纯的：$((T_(z_i))^*)^n f -> 0$。在双圆盘上，$H^2(bb(T)^2)$ 等距同构于 $ell^2(bb(N), H^2(bb(T)))$，每个元素按第一坐标的次数作正交纤维展开。

圆盘 Bergman 空间 $A^2(bb(D))$ 以 $epsilon_n = sqrt(n+1) z^n$ 为标准正交基，其移位 $M_z$ 满足 $M_z epsilon_n = sqrt((n+1)/(n+2)) epsilon_(n+1)$ 与 $1/sqrt(2) norm(f) <= norm(M_z f) <= norm(f)$。对有界线性算子 $T$ 与闭子空间 $cal(M)$，游荡子空间为 $cal(W)_T(cal(M)) = cal(M) inter (T cal(M))^perp$；当 $T$ 有下界时，$cal(M)$ 是 $cal(W)_T(cal(M))$ 与 $T cal(M)$ 的正交直和。对 Bergman 移位存在严格递减的闭不变子空间链，其游荡空间由稀疏指标集生成。

最后考虑径向极限代数。$H^infinity_"r"(bb(C)_+)$ 是闭上半平面上有界、内部全纯、边界值由竖直平移的极限给出的函数所成的赋范闭 Banach 代数。它有 Poisson 表示 $f(w) = integral_(-infinity)^infinity P_w(t) f(t) dif t$，实轴迹几乎处处相同即推出函数相同，并且 $norm(f) = sup_(x in bb(R)) abs(f(x))$；边界上一致收敛的序列仍在代数中，平方和型的 Poisson 不等式亦成立。连续边界代数 $C_"A,infinity"(bb(C)_+)$ 等距嵌入其中，其中在无穷远处有有限极限的函数构成闭子代数 $C_"A"(bb(C)_+)$，它经 Cayley 变换 $z |-> (z - i)/(z + i)$ 与圆盘代数等距同构。函数 $1/(z+i)$ 属于后者，$e^(i z)$ 属于前者却不属于后者。

两个变量的理论以 Osgood 定理为基础：若 $G times V$ 上的函数对每个变量分别全纯且局部有界，则它联合全纯。据此定义 $H^infinity_"r"(bb(D)^2)$ 与切片圆盘代数 $C^S_"A"(bb(D)^2)$：前者由 distinguished boundary $bb(T) times bb(T)$ 唯一确定，范数等于该边界上的上确界；径向压缩把它映入后者，并给出二维 Poisson 积分表示。上半平面的二元情形有平移卷积形式的相应理论。
