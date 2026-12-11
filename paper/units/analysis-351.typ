== 伪微分算子的象征演算与对称双曲方程组的适定性

设 $V$、$W$ 为复希尔伯特空间，$n$ 为正整数，并记 $lr(chevron.l xi chevron.r) = sqrt(1 + norm(xi)^2)$。象征类与量子化如下。

#definition[一致 Hörmander 象征类][设 $m, rho, delta in bb(R)$。光滑映射 $a : bb(R)^n times bb(R)^n -> cal(L)(V, W)$ 属于 $S^m_(rho, delta)$，若对任意多重指标 $alpha$、$beta$ 存在常数 $C_(alpha, beta) >= 0$，使
$ norm(partial_x^alpha partial_xi^beta a(x, xi)) <= C_(alpha, beta) lr(chevron.l xi chevron.r)^(m - rho abs(beta) + delta abs(alpha)) $
对一切 $x, xi in bb(R)^n$ 成立。其 Kohn–Nirenberg 量子化先在 Schwartz 函数上定义为
$ "Op"(a) u(x) = integral.double e^(2 pi i lr(chevron.l xi, x - y chevron.r)) a(x, xi) u(y) dif y dif xi $.]

这些类具有单调性：当 $m_1 <= m_2$、$rho_2 <= rho_1$、$delta_1 <= delta_2$ 时有 $S^(m_1)_(rho_1, delta_1) subset S^(m_2)_(rho_2, delta_2)$。逐点复合、逐点伴随以及具有相应导数界的光滑乘子都在这些类中封闭，而 $S^0_(0, 0)$ 恰由混合导数一致有界的光滑象征组成。

#theorem[Calderón–Vaillancourt 定理][设 $0 <= delta <= rho$ 且 $delta < 1$，$a in S^0_(rho, delta)$。则 $"Op"(a)$ 由 Schwartz 函数唯一地延拓为有界线性算子
$ L^2(bb(R)^n; V) -> L^2(bb(R)^n; W) $,
其算子范数只依赖于 $a$ 的有限个导数的一致界。特别地，$S^0_(0, 0)$ 中的象征给出 $L^2$ 有界算子。]

#proof[将象征按频率作二进分解，每一块通过酉伸缩化归为 $S^0_(0, 0)$ 的定量估计；右端的正交性由放大的 Fourier 乘子得到，左端的几乎正交性由积分分部给出。$S^0_(0, 0)$ 的定量界也可由 Gabor 再生公式和相空间原子之间矩阵元的衰减得到，并且对相位参数一致。]

指标是尖锐的：当 $n >= 1$ 且 $m > 0$ 时，Bessel 位势象征 $(1 + norm(xi)^2)^(m/2)$ 不可能有 $L^2$ 有界延拓；坐标乘子 $x_0$ 则不满足 $S^0_(0, 0)$ 的一致估计，因而也不给出 $L^2$ 有界算子。

为了把演算搬到 Sobolev 空间上，记 $H^s(bb(R)^n, V)$ 为 Bessel 位势空间。Bessel 平移 $Lambda^m : H^s -> H^(s - m)$ 是等距算子，在 Schwartz 函数上表现为 Fourier 乘子 $lr(chevron.l xi chevron.r)^m$；沿 $v$ 的方向导数是有界算子 $H^s -> H^(s - 1)$，范数不超过 $2 pi norm(v)$。当维数小于 $2 s$ 时有嵌入 $H^s -> C_0$。

#definition[Sobolev 延拓][设 $s, r in bb(R)$。连续线性算子 $L : H^s(bb(R)^n, V) -> H^r(bb(R)^n, W)$ 称为象征 $a$ 的 Sobolev 延拓，若对任意 Schwartz 函数 $u$ 与 $phi$ 有
$ lr(chevron.l L u, phi chevron.r) = lr(chevron.l "Op"(a) u, phi chevron.r) $.]

这样的延拓若存在则唯一，因为 Schwartz 函数在 $H^s$ 中稠密。

#theorem[一致 Kohn–Nirenberg 象征演算][设 $V$ 为有限维复希尔伯特空间，$m, s in bb(R)$，$a in S^m_(1, 0)$。则存在唯一的连续线性算子
$ L : H^s(bb(R)^n, V) -> H^(s - m)(bb(R)^n, V) $
为 $"Op"(a)$ 的 Sobolev 延拓。此外，若 $a in S^(m_1)_(1, 0)$、$b in S^(m_2)_(1, 0)$，则存在 $c in S^(m_1 + m_2)_(1, 0)$ 使相应算子的复合由 $c$ 表示；每个 $a$ 有同阶的形式 $L^2$ 伴随象征；若 $p$ 一致椭圆，则有光滑阶为任意负数的全局参数拟基本解，并成立相应的先验正则性估计。]

#proof[唯一性由稠密性得到。存在性先在 $L^2$ 上由 Calderón–Vaillancourt 定理给出，再与 Bessel 平移共轭；复合、伴随与参数拟基本解的构造是象征的渐近展开，其各阶余项由 Schrödinger 型的导数估计控制，最后用稠密性延拓到所有 $s$。]

线性对称双曲组是这套演算的主要应用。设 $cal(A)_0(t, x)$ 与 $cal(A)_j(t, x)$ 为 $[0, T] times bb(R)^d$ 上的光滑矩阵函数，各阶导数一致有界，$cal(A)_0$ 为 Hermite 矩阵且满足 $0 < c_0 <= cal(A)_0(t, x) <= C_0$，$cal(A)_j$ 为 Hermite 矩阵，$cal(B)$ 为任意光滑矩阵函数。

#theorem[Friedrichs–Kato 定理][在上述假设下，设 $s >= 1$，$F in C([0, T]; H^s(bb(R)^d, bb(C)^M))$，$U_0 in H^s(bb(R)^d, bb(C)^M)$。则初值问题
$ partial_t U + sum_j cal(A)_j(t) partial_j U + cal(B)(t) U = F(t), quad U(0) = U_0 $
在 $[0, T]$ 上存在唯一的解 $U in C([0, T]; H^s) inter C^1([0, T]; H^(s - 1))$。]

#proof[以 Fourier 象征 $(epsilon^2 norm(xi)^2 + 1)^(-1)$ 定义的 Friedrichs 磨光子 $J_epsilon$ 把方程正则化为 Banach 空间中的线性常微分方程，其 $H^r$ 能量估计关于 $epsilon$ 一致；令 $epsilon -> 0$ 并利用能量关于极限的下半连续性得到解，$L^2$ 差估计给出唯一性。]

最后考虑拟线性情形：系数矩阵 $cal(A)_j$ 与源项 $cal(F)$ 依赖于未知函数 $U$ 的值，并在含原点的开集上光滑。

#theorem[Kato–Majda 局部适定性][设 $s > d / 2 + 1$，初值属于 $H^s(bb(R)^d, bb(C)^M)$ 且取值于某个紧子集。则拟线性对称双曲组存在局部时间 $T > 0$ 上的唯一解 $U in C([0, T]; H^s) inter C^1([0, T]; H^(s - 1))$，它连续依赖于初值，并且是经典意义下 $C^1$ 的。若解在有限区间上保持 $H^s$ 范数及其梯度的一致有界，则它可以延拓。]

#proof[先用频率磨光把方程化为常微分方程组，以带权 $H^s$ 能量和关于磨光参数一致的 Kato–Ponce 型交换子估计、Meyer–Moser 复合估计得到一致的能量微分不等式和一致的生存时间；再取弱极限并由能量下半连续性和 $L^2$ 差估计得到强收敛与唯一性。延拓判据由关于 $norm(U)_(H^s)^2$ 线性的先验估计得到。]
