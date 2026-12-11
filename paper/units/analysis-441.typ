== 傅里叶乘子、Oseen 符号与外域上的散度提升

设 $d >= 1$，$F$ 为复 Hilbert 空间。记 $bb(R)^d_*$ 为各坐标均非零的频率集，它是 $bb(R)^d$ 中的开集。取一维二进区间分解 $bb(R) = union.big_(k in bb(Z)) I_k$，对多重指标 $alpha$ 令 $R_alpha = product_(j=0)^(d-1) I_(alpha_j)$，则这些二进盒两两不交且覆盖 $bb(R)^d_*$。符号 $m : bb(R)^d -> bb(C)$ 的乘子先在 Schwartz 函数上定义为 $T_m phi = cal(F)^(-1)[m dot cal(F) phi]$。乘子与值空间上的连续线性映射以及坐标的正交变换可交换，故 $F$ 值结论可由标量情形推出。

#definition[乘子与 Marcinkiewicz 符号类][
称 $m$ 是 $(L^q, L^s)$ 乘子，若存在 $C >= 0$，使对每个 Schwartz 函数 $phi$ 有 $norm(T_m phi)_(L^s(bb(R)^d; F)) <= C norm(phi)_(L^q(bb(R)^d; F))$。称 $m$ 满足常数 $B$ 的 Marcinkiewicz 条件，若它在每个二进盒上有界，且对二进制多重指标 $alpha in \{0, 1\}^d$ 的混合导数带上权 $xi^alpha$ 后仍被 $B$ 控制；把权换成分数阶的 $abs(xi)^beta$（$0 <= beta < 1$）即得 Lizorkin 条件。
]

常数符号总满足 $beta = 0$ 的 Marcinkiewicz 条件，单位符号是 $(L^q, L^q)$ 乘子；乘子类对算子范数界单调，并对标量乘法与加法封闭。但尺度不变性是本质的：当 $q != s$ 时，单位符号不是任何 $(L^q, L^s)$ 乘子；而在 $beta > 0$ 时任何非零常数符号都不满足 Lizorkin 条件，无界的线性符号 $xi_0$ 也不满足 $beta = 0$ 的条件。

#theorem[Marcinkiewicz 乘子定理][
设 $d >= 1$ 且 $1 < q < infinity$。存在只依赖于 $d, q$ 的常数 $C > 0$，使每个满足常数 $B$ 的 Marcinkiewicz 条件的符号 $m$ 都是 $L^q(bb(R)^d; bb(C))$ 上的乘子，且 $norm(T_m) <= C B$。
]
#proof[把 $m$ 按二进盒分解为半直线投影乘子之差，利用一维投影在 $L^q$ 上的有界性以及 $d$ 维正向、反向 Littlewood–Paley 平方函数不等式，再用 Minkowski 不等式与坐标符号翻转把各盒上的估计合并。]

#theorem[Lizorkin 各向异性乘子定理][
设 $d >= 1$，$1 < q <= s < infinity$ 且 $1/q - 1/s < 1$。若 $m$ 满足某个分数阶 $0 <= beta < 1$ 的 Lizorkin 条件，则 $m$ 是 $(L^q(bb(R)^d), L^s(bb(R)^d))$ 乘子。
]
#proof[把权 $abs(xi)^beta$ 通过重标度吸收到符号中，化为 $beta = 0$ 的 Marcinkiewicz 情形，再应用上一定理。]

在 $bb(R) times bb(R)^3$ 上考虑时空弥散符号 $N(eta, xi) = norm(xi)^2 + i (s + omega eta - lambda xi_0)$。由 $abs(N)^2 = norm(xi)^4 + (s + omega eta - lambda xi_0)^2$ 可知，$xi != 0$ 时 $N$ 不为零。梯度型乘子 $m_(lambda, j)^"grad"(xi) = i xi_j / (norm(xi)^2 + i lambda xi_0)$ 的各向异性权由加权 AM–GM 不等式 $a^(n/(n+1)) b^(1/(n+1)) <= a + b$ 控制，从而 $product_(i=0)^(n-1) abs(xi_i)^(1/(n+1)) abs(m_(lambda, j)^"grad"(xi)) <= sqrt(2) lambda^(-1/(n+1))$；相应的各向异性指数为 $s_1(n, q) = ((n + 1) q)/(n + 1 - q)$ 与 $s_2(q) = (2 q)/(2 - q)$。

#proposition[时空 Oseen 乘子的逐点界与共振放大][
设 $lambda > 0$，$s != 0$，且 $abs(s + omega eta) >= abs(s)/2$。则乘子 $m_0 = i s / N$、$m_1 = i omega eta / N$、$m_2 = - i lambda xi_0 / N$ 满足 $abs(m_0) + abs(m_1) + abs(m_2) <= C (1 + lambda^2 / abs(s))$，而二阶空间乘子 $m_(j l) = - xi_j xi_l / N$ 无条件满足 $abs(m_(j l)) <= 1$。另一方面，对 $lambda, omega > 0$ 不存在 $theta > 0$ 使 $lambda^2 <= theta op("dist")(s, omega bb(Z) without \{s\})$ 对一切 $s in bb(R)$ 成立，因而放大因子 $cal(A)(lambda, omega, s) = (1 + lambda^2 / op("dist")(s, omega bb(Z) without \{s\}))^3$ 在格点附近无界。
]
#proof[前一部分由 $abs(N)$ 的显式表达式以及 $abs(s + omega eta - lambda xi_0)$ 与 $norm(xi)^2$ 的比较得到；共振部分取 $s$ 趋于格点 $omega k$ 的序列即可。]

设 $Omega subset bb(R)^n$ 为开集，其补集紧且非空，则称 $Omega$ 为外域；连通且具有一致 $C^(k, gamma)$ 边界者称为外域 $C^(k, gamma)$ 域。当 $k >= 2$ 时这类域自动是 $C^(1,1)$ 的，球的外补集是其典型例子。截断域 $Omega_R = Omega inter B(0, R)$ 测度有限，而 $Omega$ 本身测度无限；球壳既有有限测度又有正测度。在一致 $C^(1,1)$ 外域的每个边界点处，存在在原点正交且保测的 $C^1$ 展平映射，把局部边界送到半空间，并保持弱梯度与弱 Neumann 恒等式。此外，外域上几乎处处等于某个常向量的 $L^r$ 向量场必为零。

#theorem[环域上的 Bogovskii 散度提升定理][
设 $0 < R_1 < R_2$，$A = lr(\{ x in bb(R)^3 | R_1 < norm(x) < R_2 \})$，$1 < q < infinity$。存在线性连续算子 $cal(B) : L^q_0(A) -> W_0^(1, q)(A; bb(C)^3)$，使 $op("div") cal(B) h = h$ 在分布意义下成立；若 $h in W_0^(1, q)(A)$，则 $cal(B) h in W^(2, q)(A)$；其形式伴随 $cal(B)^*$ 满足 $W^(1, q')$ 估计，其中 $q'$ 是 $q$ 的共轭指数。
]
#proof[用星形锥覆盖球壳并在单位球面上取广度优先生成树，构造单位分解与树流分解，把零均值数据分成支集在星形域上的小片；对每片应用两项非奇异 Bogovskii 积分算子，其核分为 $-2$ 次的 Calderón–Zygmund 部分与弱奇异余项，振荡核的一致 $L^infinity$ 符号界与 Hörmander 估计给出导数的 $L^q$ 界，最后由稠密性延拓并取形式转置。]

#theorem[外域 Stokes–Liouville 定理][
设 $E$ 是维数大于 $1$ 的有限维实内积空间，$Omega subset E$ 为外域。若 $(u, p)$ 是 $Omega$ 上齐次 Stokes 方程 $op("div") u = 0$、$-nu Delta u + nabla p = 0$ 的光滑解，并满足环域通量恒等式所要求的可积性条件，则 $u$ 恒等于零。
]
#proof[将方程与 $u$ 作配对，利用 $op("div")(nabla phi) = Delta phi$、梯度与 Laplace 算子的交换以及伴随导数恒等式 $(D u)^* u = frac(1, 2) nabla(norm(u)^2)$，把应力能量通量的散度化为耗散项，再在球壳上积分并令半径趋于无穷。]
