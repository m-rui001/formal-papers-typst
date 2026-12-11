== 伪微分双曲方程的符号演算与适定性

设 $V$、$W$ 为复赋范空间，记 $cal(S)(bb(R)^n, V)$ 为 Schwartz 函数空间，$H^s(bb(R)^n, V)$ 为 $L^2$ 型 Sobolev 空间。把位置与频率拼成相空间点 $z = (x, zeta) in bb(R)^(2n)$，其上带有辛形式 $sigma(z, w) = chevron.l x_z, zeta_w chevron.r - chevron.l zeta_z, x_w chevron.r$，这一分解保持 Lebesgue 测度与欧氏内积。

#definition[全局一致符号与 $tau$-量子化][
称光滑函数 $a(x, xi) : bb(R)^n times bb(R)^n -> cal(L)(V, W)$ 属于全局一致符号类 $S^m_"unif"$，若对任意多重指标 $alpha$、$beta$ 与紧集 $K subset.eq bb(R)^n$，存在常数 $C_(alpha beta K)$ 使 $norm(partial_x^alpha partial_xi^beta a(x, xi)) <= C_(alpha beta K) chevron.l xi chevron.r^(m - abs(alpha))$ 对一切 $x in K$ 成立。对 $tau in bb(R)$ 与 $u, v in cal(S)(bb(R)^n, bb(C))$，$tau$-Wigner 分布 $W_tau(u, v)$ 是由 $u$、$v$ 沿相反方向平移之积经频率方向的 Fourier 积分得到的相空间函数；将它与二次型符号在相空间上积分即得 $tau$-量子化二次型，$tau = 1 slash 2$ 时即为 Weyl 量子化。
]

光滑乘子是最简单的伪微分算子，其在任意实指数 Sobolev 空间上的有界性由导数的一致界控制。

#lemma[一致有界导数的空间乘子][
设 $r >= 0$，$a : bb(R)^d -> bb(C)$ 为缓增光滑函数，且存在 $M >= 0$ 使 $norm(partial^alpha a)_(L^infinity) <= M$ 对一切 $abs(alpha) <= floor(r) + 1$ 成立。则逐点乘法延拓为有界线性算子 $H^r(bb(R)^d, bb(C)) -> H^r(bb(R)^d, bb(C))$，且 $norm(M_a) <= (2 + d)^(floor(r) + 1) M$。
]

#proof[
在频率一侧作 Fourier 变换并用 Leibniz 法则展开，各余项由阶数不超过 $floor(r) + 1$ 的导数控制；这些导数一致有界，故所得常数只依赖 $d$ 与 $r$。
]

该乘子在缓增分布上与逐点乘法一致，并与 Sobolev 嵌入及 $L^2$ 上的逐点乘法相容；它对乘子函数可加，而两个乘子算子的复合对应于乘子的逐点相乘。

#proposition[全局一致符号演算][
设 $a in S^(m')_"unif"(bb(R)^n; cal(L)(W, U))$，$b in S^m_"unif"(bb(R)^n; cal(L)(V, W))$。则存在阶为 $m' + m$ 的一致复合符号，以及阶为 $m' + m - N$ 的一致余项；对 $a in S^m_"unif"(bb(R)^n; cal(L)(V, W))$，同样存在阶为 $m - N$ 的一致伴随余项与阶为 $m$ 的形式伴随符号。若 $V = W$，则 $a$ 唯一地诱导连续线性映射 $H^s(bb(R)^n, V) -> H^(s - m)(bb(R)^n, V)$；空间常值符号 $chevron.l xi chevron.r^r = (1 + norm(xi)^2)^(r slash 2) I$ 由此给出可逆算子 $chevron.l D_x chevron.r^r : H^s(bb(R)^n, V) -> H^(s - r)(bb(R)^n, V)$。
]

#proof[
用光滑紧支截断把符号切成空间局部化的片，证明各片的余项随格点一致衰减，再对格点求和并以一致半范数控制级数；伴随情形完全相同。
]

在 Weyl 情形，相空间平移与调制、空间正交变换以及辛剪切 $(x, zeta) mapsto (x, zeta + S x)$ 都给出二次型的精确酉对称，这些对称与坐标切片恒等式是维数归纳的基础。此外，$W_tau(u, v)$ 关于位置与频率的导数可由被积函数求导得到，关于 $tau$ 的导数可由两次相空间积分精确表出，而其快速衰减在 $tau$ 的任一紧区间上一致。

记 $H^infinity(bb(R)^n, V) = inter.big_(s in bb(R)) H^s(bb(R)^n, V)$。一致伪微分算子保持 $H^infinity$，而 $H^infinity$ 中的每个元素都由一个在几乎处处意义下唯一的光滑函数代表。带时间参数的符号族按全局一致半范数定义连续性与可微性后，即可在 Sobolev 尺度上研究发展方程。

#theorem[上三角双曲伪微分系统的各向异性适定性][
设 $P$ 与 $L$ 分别为 $[0, T]$ 上取值于 $m times m$ 上三角矩阵值的一阶与零阶一致符号族，满足可容许条件：对角元实值且一阶椭圆，次对角元满足 Levi 条件 $L_(i j) in S^(j - i)$。则对任意 $s in bb(R)$、初值 $V_(0, k) in H^(s + k)(bb(R)^n, bb(C))$ 与外力 $F_k in C([0, T], H^(s + k)(bb(R)^n, bb(C)))$，初值问题 $D_t V = P(t, x, D_x) V + L(t, x, D_x) V + F(t)$ 在 $[0, T]$ 上存在唯一的解 $V_k in C([0, T], H^(s + k)(bb(R)^n, bb(C)))$。
]

#proof[
利用上三角结构对分量自下而上归纳：每一步的方程已是单个一阶双曲伪微分方程，可由一致符号的 Sobolev 映射与能量估计求解，再把已得分量代入更高分量作为外力。
]

上述条件不可省略：若对角元纯虚且椭圆（例如 $P_(0 0) = - i chevron.l xi chevron.r$），则问题不再适定；若取 $m = 2$、$P = mat(delim: "(", 0, chevron.l xi chevron.r; 0, 0)$ 而次对角元 $L_(1 0) = -1$ 不属于 $S^(-1)$，同样失效。作为基例，零算子系统的解由 Duhamel 公式 $V_k(t) = V_(0, k) + i integral_0^t F_k(tau) dif tau$ 给出，齐次对角系统 $D_t V = - V$ 的解为 $e^(- i t) V_0$。当 $V_0 in H^infinity$ 且外力连续地取值于每个 $H^r$ 时，解在各 Sobolev 尺度上唯一，因而给出光滑解。

#theorem[Friedrichs–Kato–Majda 适定性][
设 $(A_0, A, B)$ 为 $[0, T] times bb(R)^d$ 上一致强制的光滑线性对称双曲系统，$s >= 1$。则存在只依赖系统而与初值、外力无关的常数，使每个经典解满足指数型 $H^s$ 能量估计；特别地，初值问题存在唯一的经典 $H^s$ 解，齐次系统零初值的解恒为零。
]

#proof[
由 $A_0$ 的一致正定性作对称化，对各阶导数逐阶建立能量恒等式并估计交换子，再由所得能量不等式与标准的逼近论证得到存在唯一性。
]

拟线性情形中，设状态域为含零的开集，系数矩阵光滑且 Hermite，$cal(F)(0) = 0$。当 $s > d slash 2 + 1$ 时，Kato–Majda 定理给出局部经典 $H^s$ 解的存在唯一性以及延拓准则：解或整体存在，或在有限时间内离开任一固定紧集，或空间导数爆破；若解始终停留在某个紧集内且空间导数一致有界，则整体解存在。条件的必要性同样由反例说明：一维 Cauchy–Riemann 型的椭圆系统不满足 $H^s$ 适定性，而 $partial_t u = u^2$ 虽为光滑拟线性对称双曲系统，却不存在整体解。
