== 序贯预测、保形推断与依赖性度量

设 $a, b >= 0$，结果序列取值于 $[-a, b]$，允许的赌注比例为扩充实数区间 $[-1/b, 1/a]$，其中约定 $1/0 = infinity$；单轮财富因子是 $1 + alpha c$，$c = 0$ 时取 $1$。对二项结果作代换 $p = sin^2 theta$，Krichevsky–Trofimov 的 $"Beta"(1/2, 1/2)$ 混合预测器可化为正弦形式。

#theorem[混合预测器的遗憾界][对任意长度为 $T$ 的结果序列，Krichevsky–Trofimov 混合预测器相对于最优固定预测的遗憾不超过 $2 sqrt(T)$，且常数不可改进。]
#proof[混合权重由 Beta 先验给出，其财富过程是非负上鞅；作正弦代换后每轮因子写成 $1 + alpha cos(2 theta)$ 的形式，再对 $theta$ 逐轮积分，所得乘积由 $T$ 阶的指数和估计。]

在对称区间 $[-1/2, 1/2]$ 上，在线牛顿步赌注者按 $lambda_(t+1) = "clip"(lambda_t + eta z_t / a_t)$ 更新，其中 $z_t = v_t / (1 + v_t lambda_t)$，$a_t$ 是梯度平方的累积和，$eta = 2 / (2 - log 3)$。当 $T >= 2$ 时其对数财富至少为 $T/8 overline(v)^2 - 12 log T$。与之配套，Orabona–Jun 对数财富势 $Psi(z, mu) = sup_alpha T^(-1) sum_t log(1 + alpha (z_t - mu))$ 在 $[0,1]^T$ 上拟凸，在样本均值处取零，并以二元相对熵为下界，对 ${0,1}$ 值样本取等。二元相对熵 $"KL"(p, q)$ 关于 $q$ 在 $[0, p]$ 上严格递减，其水平集是闭区间 $["KL"^-(p, C), "KL"^+(p, C)]$，端点连续依赖于 $(p, C)$，并满足 Pinsker 型界 Pinsker 型界 $"KL"^+(p, C) <= p + sqrt(C/2)$、$"KL"^-(p, C) >= p - sqrt(C/2)$。先验混合给出 e-过程，由 Ville 不等式得到随时有效的置信带。

保形推断以分位数弹球损失为基础：水平 $alpha$、观测 $beta$、阈值 $tau$ 处的损失为 $alpha (beta - tau) - min(0, beta - tau)$，它关于 $tau$ 凸且 Lipschitz，常数为 $max(alpha, 1 - alpha)$。若分布支撑在 $[0,1]$ 内且密度有正下界 $p_min$，则其超额有二次下界 $(p_min/2)(tau - alpha^*)^2$。

#definition[保形分位数][设 $s_0, ..., s_(n-1)$ 为校准分数，$alpha in bb(R)$，令 $r = (1 - alpha)(n + 1)$。当 $r <= 0$ 时保形分位数取 $-infinity$，当 $r > n$ 时取 $infinity$，其余情形取分数的第 $ceil(r)$ 小顺序统计量。]

#theorem[分裂保形预测的覆盖界][设 $Z_0, ..., Z_n$ 可交换，分数 $s$ 联合可测，$alpha >= 0$。则检验点落入预测集 $lr(\{ y | s(X, y) <= hat(q)_alpha \})$ 的概率至少为 $1 - alpha$；若各分数几乎必然两两不同，则该概率至多为 $1 - alpha + 1/(n+1)$。]
#proof[可交换性使检验分数在 $n+1$ 个分数中的秩均匀分布，再用秩的计数；上界需排除并列情形。]

预测集关于 $alpha$ 单调递减，分数关于 $y$ 拟凸时预测集为凸集。在线情形用自适应保形推断：$alpha_(t+1) = alpha_t + gamma (alpha - "err"_t)$，水平始终落在 $[-gamma, 1 + gamma]$ 内，经验覆盖率收敛到 $1 - alpha$。动态调参的版本以多个步长的专家为臂，用带固定份额的指数权重与弹球损失聚合，期望失效率与动态遗憾都有有限时域界。

依赖性度量方面，二元 copula 是单位正方形上接地、二增且边缘均匀的函数。

#definition[二元 copula][函数 $C : [0,1]^2 -> bb(R)$ 称为二元 copula，若 $C(u, 0) = C(0, v) = 0$，$C(u, 1) = u$，$C(1, v) = v$，且对 $u_1 <= u_2$、$v_1 <= v_2$ 有 $C(u_2, v_2) - C(u_2, v_1) - C(u_1, v_2) + C(u_1, v_1) >= 0$。]

独立 copula 为 $u v$，上、下 Fréchet–Hoeffding 界分别为 $min(u, v)$ 与 $max(u + v - 1, 0)$，Farlie–Gumbel–Morgenstern 族为 $u v + theta u v (1 - u)(1 - v)$，其中 $theta in [-1, 1]$。每个 copula 关于 $l^1$ 度量是 $1$-Lipschitz 的；在相合序下构成有界格，转置与生存对偶是序自同构，单坐标反射是反序同构。

#theorem[Sklar 表示定理][设 $pi$ 是 $bb(R)^2$ 上的概率测度，其边缘无原子。则存在唯一的二元 copula $C$ 使 $F_pi(x, y) = C(F_1(x), F_2(y))$；生存函数也由唯一的生存 copula 表示。copula 在严格单调的坐标变换下不变。]
#proof[用边缘分布函数把 $pi$ 推前到等级空间；边缘无原子保证分布函数的值域在 $[0,1]$ 中稠密，唯一性随即由连续性得到，生存情形对生存函数重复同一论证。]

二阶矩理论给出协方差 Cauchy–Schwarz 不等式与 Pearson 相关系数 $rho(X, Y) = "cov"(X, Y) / (sqrt("Var" X) sqrt("Var" Y))$：$abs(rho) <= 1$，取到 $1$ 当且仅当 $Y$ 几乎处处是 $X$ 的正仿射函数。Chebyshev 单调协方差不等式与正关联定理表明，线性序空间上的独立乘积测度是正关联的。秩相关方面，Kendall $tau$ 是相合概率与不相合概率之差，$abs(tau) <= 1$，在严格单调变换下不变，独立时为零，并由 Sklar copula 决定，其有限样本 U 统计量无偏；带结的 $tau_b$ 以非并列对数作归一化，Spearman 秩相关是中间秩向量的 Pearson 相关，无结时化为秩差公式。copula 层面还有 Spearman $rho_S(C) = 12 integral C - 3$、Schweizer–Wolff 的 $sigma$、脚规、Blest 测度以及 Dette–Siburg–Stoimenov 系数 $r(C) = 6 integral_([0,1]^2) (frac(partial C, partial u))^2 dif u dif v - 2$，后者取值于 $[0,1]$，为零当且仅当独立，并与 Chatterjee 系数一致。

#theorem[Hoeffding 协方差恒等式][对平方可积的实随机变量 $X, Y$，协方差等于二元分布函数超出量 $F(x, y) - F_X(x) F_Y(y)$ 关于平面 Lebesgue 测度的积分。若 $(X, Y)$ 正象限相关，则协方差非负，且协方差为零当且仅当 $X$ 与 $Y$ 独立；负象限相关时结论相同。]
#proof[将 $X - Y$ 写成指示函数差的积分并用 Fubini 定理交换积分次序；象限相关使被积函数处处同号，故零协方差迫使超出量几乎处处为零，再由分布函数唯一性得到独立性。]

象限依赖与全正性给出层级：$"TP"_2$ 分布函数蕴含左角集递减、左尾递减与正象限相关；严格正的逐对 $"TP"_2$ 函数必为 $"MTP"_2$。四函数不等式的连续形式还给出边缘化下 $"MTP"_2$ 的封闭性。独立同分布样本的全体 $d$ 个次序统计量的联合密度在递增区域上为 $d! product_k f(x_k)$。距离协方差由距离矩阵的双中心化给出，满足 Cauchy–Schwarz 不等式，在实直线上非负且能分离非线性依赖。预测误差度量方面，平均绝对误差、均方根误差与最大绝对误差依次递增并满足 Hölder 型插值界，对数误差在非负数据上不超过均方根误差。
