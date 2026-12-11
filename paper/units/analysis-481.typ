== 一阶椭圆微分算子与 Ornstein 非不等式

设 $E$、$V$、$W$ 为有限维实内积空间。一阶齐次常系数微分算子由其符号刻画：符号是一个连续线性映射 $A : E -> L(V, W)$，它对每个频率 $xi in E$ 给出一个线性映射 $A xi : V -> W$。取 $E$ 的一组标准正交基 $e_1, dots, e_m$，算子对光滑映射 $u : E -> V$ 的作用为
$ A(D)u(x) = sum_i A(e_i)(nabla u(x)(e_i)) $，
该表达式与正交基的选取无关。作用于平面波 $phi(lr(chevron.l xi, y chevron.r)) v$ 时，算子给出 $phi(lr(chevron.l xi, y chevron.r)) A xi v$，因此符号恰好记录了算子对各个频率的响应。

#definition[椭圆符号][称符号 $A$ 是椭圆的，如果对每个非零频率 $xi != 0$，线性映射 $A xi : V -> W$ 都是单射。]

在有限维情形，椭圆性有定量形式：存在 $c > 0$，使
$ norm(A xi v)^2 >= c norm(xi)^2 norm(v)^2 $
对一切 $xi in E$、$v in V$ 成立。记 $A xi$ 的伴随为 $(A xi)^* : W -> V$，则法符号 $(A xi)^* compose A xi$ 在 $xi != 0$ 时可逆，由此得到参数符号
$ M(xi) = lr((A xi)^* compose A xi)^(-1) compose (A xi)^* $，
并在 $xi = 0$ 处取零；$M$ 在原点之外光滑且负一次齐次。对每个 $v in E$，梯度恢复符号 $Sigma_v(xi) = lr(chevron.l xi, v chevron.r) M(xi)$ 在原点之外光滑且零次齐次，它把 $A(D)u$ 还原为 $nabla u$ 的各个分量。

#theorem[$L^p$ 椭圆 Korn 不等式][设 $A$ 为椭圆符号，$1 < p < infinity$。则存在只依赖于 $A$ 与 $p$ 的常数 $C$，使得对所有 $u in C_c^infinity(E; V)$，
$ norm(nabla u)_(L^p(E; V)) <= C norm(A(D)u)_(L^p(E; W)) $。
经磨光后，同一估计对 $C_c^1(Omega; V)$ 中的场也成立，且常数与开集 $Omega$ 无关。]
#proof[由强制性，法符号可逆，故梯度恢复符号把 $nabla u$ 表示为 $A(D)u$ 的零次齐次伪微分作用；该符号在原点之外光滑，由 Calderón–Zygmund 理论即得 $L^p$ 估计。$C^1$ 情形用磨光逼近得到。]

三个典型符号是：全梯度符号 $(xi, v) |-> (h |-> lr(chevron.l xi, h chevron.r) v)$，它在任何维数下都椭圆；对称梯度符号，它在每个维数都椭圆，并给出 $C_c^1(Omega; E)$ 上 $1 < p < infinity$ 的完整 Korn 不等式；无迹对称梯度符号，它在 $op("dim") E >= 2$ 时椭圆，而在一维时不是椭圆符号。当 $op("dim") E >= 2$ 时，全梯度符号不能经任何线性映射分解为对称梯度符号的复合；一维时二者重合，分解由恒等映射给出。

转到 $bb(R)^n$ 上 $k$ 阶齐次变系数线性微分算子。记 $k$ 阶多重指标集为 $lr(\{ alpha in bb(N)^n | abs(alpha) = sum_i alpha_i = k \})$，一阶多重指标与坐标方向一一对应。给定系数场 $A_alpha : bb(R)^n -> L(V, W)$，算子作用于光滑场 $phi$ 的方式为
$ A(D)phi(x) = sum_(abs(alpha) = k) A_alpha(x)(partial^alpha phi(x)) $。
对两个这样的算子 $A_1(D)$、$A_2(D)$，若存在 $c >= 0$ 使
$ norm(A_2(D)phi)_(L^1(bb(R)^n)) <= c norm(A_1(D)phi)_(L^1(bb(R)^n)) $
对所有光滑紧支测试场 $phi$ 成立，则称 $A_1(D)$ 全局 $L^1$ 控制 $A_2(D)$。若存在几乎处处强可测的算子场 $C : bb(R)^n -> L(W, X)$，使几乎处处有 $A_2(alpha, x) = C(x) compose A_1(alpha, x)$ 且 $norm(C(x)) <= c$，则称存在 $L^infinity$ 系数分解。系数分解是充分的：逐点代入并积分即可得到 $L^1$ 控制估计。对任意实赋范空间之间的一阶常系数符号，存在几乎处处的 $L^infinity$ 系数分解等价于存在一个常值连续线性算子 $C : W -> X$，使 $A_2 xi = C compose A_1 xi$ 对所有 $xi$ 成立。

#theorem[Kirchheim–Kristensen 分解定理][设 $V$、$W$、$X$ 为有限维实赋范空间，$A_1(D)$、$A_2(D)$ 为系数局部可积的 $k$ 阶齐次变系数线性微分算子。若 $A_1(D)$ 以常数 $c$ 全局 $L^1$ 控制 $A_2(D)$，则存在范数被 $c$ 控制的几乎处处 $L^infinity$ 系数分解。]
#proof[零阶常系数情形与一维对称梯度情形作为基础情形单独验证，一般情形通过局部化与极限过程归结于这些基础情形。]

对一阶常系数符号，该定理给出 $bb(R)^n$ 上的结论；借助开集重标度引理，结论可搬到任意非空开集 $Omega subset.eq bb(R)^n$ 上。

#corollary[对称梯度的 Ornstein 非不等式][设 $Omega subset.eq bb(R)^n$ 为非空开集。当 $n >= 2$ 时，不存在常数 $c$ 使
$ norm(nabla phi)_(L^1(Omega)) <= c norm(S(D)phi)_(L^1(Omega)) $
对所有光滑紧支场 $phi$ 成立，其中 $S$ 为对称梯度；对无迹对称梯度（取 Hilbert–Schmidt 范数），同样的结论在 $n >= 1$ 时成立。]

这些结论的维数条件是尖锐的：一维时对称梯度与全梯度相同，故分解与常数 $1$ 的 $L^1$ 估计均成立。零阶常系数情形中，$L^1$ 控制估计与 $L^infinity$ 系数分解等价。固定常数的蕴含则不成立：取 $ell_1^3$ 中零和超平面 $H$ 的等距嵌入与恒等算子，常数 $1$ 的 $L^1$ 控制估计成立，但 $ell_1^3$ 到 $H$ 的每个连续线性收缩的算子范数至少为 $4 / 3$，因而不存在范数不超过 $1$ 的 $L^infinity$ 系数分解。
