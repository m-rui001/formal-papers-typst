== 内积空间上的算子结构与正则化

设 $H$ 为实或复内积空间，$cal(B)(H)$ 为其上的有界线性算子。实内积空间 $A$ 上的有界对称算子构成实向量空间；当 $A$ 有限维时，其上有 Frobenius 内积与 Loewner 偏序，而对称化 $T arrow.r.bar (T + T^*)/2$、合同变换 $M arrow.r.bar L^* M L$ 与迹泛函 $M arrow.r.bar lr(chevron.l M, 1 chevron.r)_F$ 都是连续线性的。

#definition[对称算子的 Frobenius 结构][对有限维实内积空间 $A$ 上的对称算子 $M, N$，令 $lr(chevron.l M, N chevron.r)_F = op("tr")(M N)$；沿任一标准正交基 $(e_i)$ 有 $lr(chevron.l M, N chevron.r)_F = sum_i lr(chevron.l M e_i, N e_i chevron.r)$。]

#theorem[Fejér 迹定理][若 $A$ 有限维，$M$ 与 $N$ 是半正定对称算子，则 $lr(chevron.l M, N chevron.r)_F >= 0$。]

#proof[在标准正交基下展开，并对半正定算子 $N$ 逐项应用 Cauchy–Schwarz 不等式。]

此非负性是尖锐的：在 $bb(R)^2$ 上存在半正定的 $M$ 与不定的 $N$ 使 $lr(chevron.l M, N chevron.r)_F < 0$。合同变换保持半正定性；若 $U subset op("ker") T$，则 $U$ 上的对称算子经正交投影嵌入后与 $T$ Frobenius 正交。

张量积与对称幂给出同一代数结构的完备化版本。若 $(e_i)$ 是 $E$ 的有限标准正交基，则 $E times.o F$ 线性等距同构于 $ell^2$ 直和 $plus.o.big_i F$，$x times.o y$ 映为 $(lr(chevron.l e_i, x chevron.r) y)_i$。因此一个因子有限维而另一个为 Hilbert 空间时，代数张量积完备；两个无限维 Hilbert 空间的代数张量积则不完备。有限维 $E$ 的 $k$ 次对称幂上有由纯对称张量的内积 $lr(chevron.l u, v chevron.r)^k$ 生成的 Hilbert 结构，其对称幂函子保持伴随与正性，并与算子模及实分数次幂可交换。

#theorem[球面矩恒等式][设 $sigma$ 为 $bb(C)^n$ 单位球面上的归一化旋转不变测度。对任意复矩阵 $A$ 与 $k in bb(N)$，
$ integral lr(chevron.l xi, A xi chevron.r)^k dif sigma(xi) = binom(n+k-1, k)^(-1) op("tr")(op("Sym")^k A) $，
并且 $1 <= p$ 时 $norm(op("Sym")^k A)_p <= norm(A)_1^k$。]

正则化的主线是 Tikhonov 泛函 $J_beta(u) = norm(L u - y)^2 + beta norm(u - F)^2$，其中 $L : H -> K$ 为实 Hilbert 空间之间的有界线性算子。

#theorem[Tikhonov 极小化][设 $beta > 0$。$J_beta$ 有唯一全局极小点 $u_beta$，它由变分方程 $lr(chevron.l L u_beta - y, L v chevron.r) + beta lr(chevron.l u_beta - F, v chevron.r) = 0$（对一切 $v in H$）刻画，等价于 $L^* L u_beta + beta u_beta = L^* y + beta F$，并满足超额恒等式 $J_beta(u) - J_beta(u_beta) = norm(L(u - u_beta))^2 + beta norm(u - u_beta)^2$。]

#proof[双线性型 $(u, v) arrow.r.bar lr(chevron.l L u, L v chevron.r) + beta lr(chevron.l u, v chevron.r)$ 是 $beta$-强制的，由 Lax–Milgram 定理得唯一解；将变分方程代入平方展开即得超额恒等式。]

由此得到关于数据与先验的 Lipschitz 稳定性：$norm(L(u_1 - u_2))^2 + beta norm(u_1 - u_2)^2 <= norm(y_1 - y_2)^2 + beta norm(F_1 - F_2)^2$；当 $L u_* = y$ 时还有 $norm(L(u_beta - u_*)) <= sqrt(beta) norm(u_* - F)$。算子层面，正则化算子 $R_lambda = (T^* T + lambda)^(-1) T^*$ 的偏差为 $lambda (T^* T + lambda)^(-1) x$：当 $lambda -> 0^+$ 时，$R_lambda(T x)$ 强收敛于 $x$ 在 $(op("ker") T)^perp$ 上的正交投影，$T$ 单射时即收敛于 $x$；带噪数据时总误差由偏差与 $delta / sqrt(lambda)$ 型噪声项组成，在 $lambda -> 0$ 且 $delta / sqrt(lambda) -> 0$ 时强收敛。

把二次罚项换成范数罚项 $alpha norm(D x)$，泛函 $1/2 norm(K x - y)^2 + alpha norm(D x)$ 在 $op("ker") K inter op("ker") D = bot$ 且 $alpha > 0$ 时有全局极小点，$K$ 单射时唯一；罚算子列 $D_k -> D_0$ 具有公共核且 $delta_k^2 / alpha_k -> 0$ 时，极小点列的每个收敛子列趋于 $D_0$-极小解。截断谱分解与加权伪逆是它的线性化对应：截断对角矩阵的伪逆满足四条 Penrose 方程，其系数向量在最小二乘解中使 $norm(L c)$ 最小；加权伪逆 $R_B^dagger = B^(-1/2)(R B^(-1/2))^dagger$ 是唯一满足 $R R_B^dagger = P_(op("ran") R)$、$R_B^dagger R R_B^dagger = R_B^dagger$ 且 $R_B^dagger R$ 关于 $B$-内积自伴的算子，并在解集上极小化 $B$-范数。

弱收敛有三种表现。映射 $g : Omega -> H$ 弱可积，是指每个配对 $omega arrow.r.bar lr(chevron.l g(omega), h chevron.r)$ 可积且其积分被 $C norm(h)$ 控制；此时存在唯一弱积分，使 $lr(chevron.l integral g dif mu, h chevron.r) = integral lr(chevron.l g(omega), h chevron.r) dif mu(omega)$，范数不超过 $C$，并与有界算子及 Bochner 积分相容。同一框架下，自伴算子 $S$ 若满足 $A norm(x)^2 <= op("Re") lr(chevron.l S x, x chevron.r) <= B norm(x)^2$（$0 < A <= B$），则可逆，其逆为正且 $norm(S^(-1)) <= A^(-1)$。

#theorem[弱贪心算法的收敛判据][设 $cal(D)$ 是 $H$ 中单位向量的稠密张成族，$(tau_k)$ 为非负弱化序列。若级数 $sum_k tau_k / (k+1)$ 发散，则弱贪心算法的残差对一切实现强收敛于零；对取值于 $[0,1]$ 的单调弱化序列，该条件也是必要的。]

#proof[充分性由残差范数的单调性与能量恒等式 $norm(f)^2 = sum_(k<m) abs(lr(chevron.l phi_k, r_k chevron.r))^2 + norm(r_m)^2$ 得到，必要性则由构造使残差不趋于零的字典与实现。]

若复 Hilbert 空间上 $L$ 的幂弱收敛于零而 $1 in op("spec") L$，则 $L$ 一致幂有界且谱含于闭单位圆盘，但单个弱轨道 $op("Re") lr(chevron.l L^j eta, eta chevron.r)$ 可以任意慢地衰减：对任意趋于零的正数列 $(a_j)$ 与 $delta > 0$，存在 $eta$ 使该弱轨道逐点超过 $a_j$，而 $norm(eta)$ 被 $(a_j)$ 上确界的平方根量级控制，该指数是尖锐的。

加权结构给出另一组不等式。设 $0 <= K$ 为 $H$ 上的正算子，$K$-变形内积 $lr(chevron.l xi, K eta chevron.r)$ 半正定并诱导半范数 $norm(xi)_K = sqrt(op("Re") lr(chevron.l xi, K xi chevron.r))$；称 $X'$ 为 $X$ 的 $K$-变形伴随，若 $lr(chevron.l X' xi, K eta chevron.r) = lr(chevron.l xi, K X eta chevron.r)$。

#theorem[Krein 不等式][若 $0 <= K$ 且 $X'$ 是 $X$ 的 $K$-变形伴随，则 $norm(X xi)_K <= sqrt(norm(X) norm(X')) norm(xi)_K$，相应的 $K$-变形算子半范数也不超过 $sqrt(norm(X) norm(X'))$。]

#proof[对半正定形式 $lr(chevron.l dot, K dot chevron.r)$ 应用 Cauchy–Schwarz 不等式，并代入变形伴随的定义。]

其余是几何与谱的构造：向量到子空间的主正弦为 $norm(x - P_Y x)/norm(x)$，在单调子空间列上满足 Eiermann–Ernst 递推与乘积公式；正权正交投影和的核是各子空间上确界的正交补；编织框架理论统一了 Hilbert 空间与 Krein 空间中的框架稳定性；Weyl 正则对易关系的酉表示表明，若某方向的 Weyl 算子有特征向量 Hilbert 基，则不共线的方向没有同时特征向量基；可数全序列的递减尾子空间 $H_n$ 满足 $dim(H_n inter H_(n+1)^perp) <= 1$，可交织出正交分解序列；正迹类算子的有效维数 $sum_j s_j / (s_j + lambda)$ 由其迹控制。
