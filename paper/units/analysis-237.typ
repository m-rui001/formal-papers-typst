== 全非线性抛物方程：Pucci 极值算子、混合范数极大正则性与内部有界性

设 $N >= 1$，记 $bb(S)^N$ 为 $N$ 阶实对称矩阵空间，并赋 Loewner 序：$A <= B$ 当且仅当 $B - A$ 半正定。对任意方阵 $M$，以 $M^"s" = (M + M^T)/2$ 记其对称部分。

#definition[Pucci 可容许系数集与极值算子][固定 $0 < lambda <= Lambda$。可容许系数集定义为
$ cal(A)_(lambda, Lambda) = lr(\{ A in bb(S)^N | lambda 1 <= A <= Lambda 1 \}) $，
其中 $1$ 为单位矩阵。该集合非空：凡 $lambda <= c <= Lambda$，各向同性矩阵 $c 1$ 均属于其中。设 $mu_1, dots, mu_N$ 为 $M^"s"$ 的特征值，定义极大与极小算子
$ cal(M)^+_(lambda, Lambda)(M) = sum_(i=1)^N lr(( Lambda max(mu_i, 0) + lambda min(mu_i, 0) )) $，
$ cal(M)^-_(lambda, Lambda)(M) = sum_(i=1)^N lr(( lambda max(mu_i, 0) + Lambda min(mu_i, 0) )) $。
]

#theorem[极值算子的变分刻画][对任意方阵 $M$，
$ cal(M)^+_(lambda, Lambda)(M) = max_(A in cal(A)_(lambda, Lambda)) op("tr")(A M) $，
$ cal(M)^-_(lambda, Lambda)(M) = min_(A in cal(A)_(lambda, Lambda)) op("tr")(A M) $。
]

#proof[由 $M^"s"$ 的谱分解，$op("tr")(A M)$ 只依赖 $A$ 在各特征方向上的对角元，而这些对角元的可行范围恰为 $lr([lambda, Lambda])$；逐方向取端点即得上、下界，且两端均由对角矩阵达到。]

由此得到 $cal(M)^- (M) = - cal(M)^+(-M)$，以及 $cal(M)^+$ 的次可加性、正齐次性与关于对称部分的 Loewner 单调性；各向同性情形退化为 $cal(M)^+_(lambda, lambda)(M) = lambda op("tr")(M)$，相应的差值不等式及其变体也由变分刻画直接得到。

#definition[退化椭圆性与抛物粘性解][设 $Q subset bb(R) times bb(R)^N$，$F = F(t, x, r, p, M)$ 为二阶算子。若对对称矩阵 $M <= N$ 恒有 $F(t, x, r, p, M) <= F(t, x, r, p, N)$，则称 $F$ 在 $Q$ 上退化椭圆；若 $0 < lambda <= Lambda$ 且
$ cal(M)^-_(lambda, Lambda)(M - N) <= F(t, x, r, p, M) - F(t, x, r, p, N) <= cal(M)^+_(lambda, Lambda)(M - N) $，
则称 $F$ 在 $Q$ 上 $(lambda, Lambda)$-一致椭圆。设 $u$ 在 $I times Omega$ 上连续。若对每个在 $(t_0, x_0)$ 处从上方抛物地接触 $u$ 的测试函数 $phi$，都有
$ partial_t phi(t_0, x_0) - F(t_0, x_0, u, nabla_x phi, D^2_x phi) <= 0 $，
则称 $u$ 为粘性下解；从下方接触时的不等式反向，给出粘性上解；二者兼得者称为粘性解。
]

一致椭圆蕴含退化椭圆，而纯极大 Pucci 算子是一致椭圆的典型例子。在退化椭圆假设下，对时间可微、空间二阶连续可微的函数，经典下解与粘性下解等价，经典解与粘性解等价。

#theorem[全非线性抛物比较原理][设 $K subset bb(R)^N$ 紧，$F$ 在 $(0, T) times K$ 的内部上退化椭圆，并在零阶变量上满足单侧 Lipschitz 条件。设 $u, v$ 是相应初边值问题的粘性解，且在抛物边界
$ lr(\{0\} times K) union (lr([0, T]) times partial K) $
上 $u <= v$。则对一切 $t in lr([0, T])$ 与 $x in K$ 有 $u(t, x) <= v(t, x)$；特别地，初边值问题的解唯一。
]

#proof[令 $w = u - v$。由退化椭圆性得到 $w$ 所满足的定量抛物边界超量估计，对 $e^{-gamma t} w$ 的正部作截断并在抛物边界上取极大值，即推出 $w <= 0$。唯一性由对 $u - v$ 与 $v - u$ 分别应用上述结论得到。]

转向线性理论。设 $lambda > 0$，记 $G_lambda = (partial_t + lambda - Delta)^-1$ 为因果热预解式，并简记混合范数空间 $L^m_t L^r_x = L^m(bb(R); L^r(bb(R)^N))$。

#theorem[热预解式的混合范数极大正则性][设 $1 < r < infinity$，$1 < m < infinity$，$g$ 为时空上紧支的连续函数，$u = G_lambda star g$。则存在与 $lambda$ 无关的常数 $C$，使
$ norm(partial_t u)_(L^m_t L^r_x) + norm(D^2_x u)_(L^m_t L^r_x) + lambda norm(u)_(L^m_t L^r_x) <= C norm(g)_(L^m_t L^r_x) $。
]

#proof[预解式空间 Hessian 的核是取值于 $L^r$ 上卷积算子的时间核。由向量值 Calderón–Zygmund 定理与该核的 Hörmander 条件，先得 $1 < m <= r$ 时的估计；再用时间反转 $(x, t) mapsto (x, -t)$ 及对偶论证延拓到全部 $1 < r, m < infinity$。零阶项由切片 Young 卷积估计给出，而预解式的逐点左逆恒等式则由热核的经典性质得到。]

借助光滑时空截断，上述估计可局部化到内部柱体 $B_(2 R) times lr([s_0, s_0 + 1])$，且界对中心时刻 $s_0$ 一致；低阶项 $w$ 与 $nabla_y w$ 的控制不可省去，这由热多项式反例说明。

最后考虑内部正则性。设 $v$ 在柱体 $(0, infinity) times B_R$ 上经典地满足 $partial_t v - Delta v + chevron.l b, nabla v chevron.r = H$。

#theorem[内部抛物 De Giorgi 有界性][设 $v$ 为上述方程的经典解，漂移满足 $norm(b)_(L^infinity) <= mu_1$，源项 $H$ 满足线性增长条件，且 $v$ 在某个单位时间层上的 $L^2$ 范数不超过 $mu_3$。则对任意内部柱体 $K$ 存在仅依赖于 $N$、$R$ 及 $mu_1, mu_2, mu_3$ 的常数 $C$，使 $norm(v)_(L^infinity(K)) <= C$。时间平移后的方程具有与初始时刻无关的同一界。
]

#proof[对正部 $(v - k)_+$ 用光滑截断局部化，得到带漂移项的抛物 Caccioppoli 能量估计；再用抛物 Sobolev 嵌入与各向异性 Hölder–Sobolev 配对估计，把能量界转成截断测度的非线性递推，迭代后令层 $k$ 趋于无穷即得一致上界。负部由对 $-v$ 的同样论证得到。]

条件中的时间层 $L^2$ 界不可省去：常数解 $v equiv K$ 满足方程，却使任何与 $K$ 无关的内部界失效。
