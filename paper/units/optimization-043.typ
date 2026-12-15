== 一阶优化算法与二元优化

设 $E$ 为实赋范空间，$Q subset.eq E$ 为凸集。若 $f:Q -> bb(R)$ 凸且其导数 $f'$ 在 $Q$ 上 $L$-Lipschitz，则对任意 $x,y in Q$，
$ f(y) <= f(x) + f'(x) * (y-x) + frac(L, 2) * norm(y-x)^2. $
若对任意 $y,z in Q$ 有 $abs((g - f'(x))(y-z)) <= δ$，称 $g$ 为 $x$ 处的 $δ$-近似梯度。又若连续强凸函数 $d:Q -> bb(R)$ 在 $x_0 in Q$ 取最小值 $0$，则称 $d$ 为参数 $σ>0$ 的近端函数，并有
$ d(x) >= frac(σ, 2) * norm(x - x_0)^2. $

#definition[基本条件][
上述凸性、$L$-Lipschitz 梯度、$δ$-近似梯度与 $σ$-强凸近端函数，是以下近端模型与下降估计的基本假设。
]

记 $psi_(L,x,g)(y) = g(y-x) + frac(L, 2) * norm(y-x)^2$。若 $y in Q$ 在 $Q$ 上最小化该模型，则称 $y$ 为一个近似近端步。

#theorem[近似近端下降界][
若 $Q$ 非空紧，则 $psi_(L,x,g)$ 在 $Q$ 上有最小点。若 $y$ 是最小点，$x in Q$，且 $g$ 为 $x$ 处的 $δ$-近似梯度，则对任意 $z in Q$，
$ f(y) <= f(x) + psi_(L,x,g)(z) + δ, quad f(y) <= f(z) + frac(L, 2) * norm(z-x)^2 + 2 * δ. $
]

#proof[
由光滑下降不等式，把 $f'(x) * (y-x)$ 换成 $g(y-x)$ 只产生 $δ$ 的误差，再利用 $y$ 对二次模型的最小性即得第一式；对 $z$ 的光滑下降不等式与近似条件合并得第二式。存在性由紧集上连续函数的最小值定理给出。
]

离散高阶调优通过 $w = theta - frac(γ * β, N) * g(theta)$、$theta^+ = w - β * (w - ν)$ 与 $ν^+ = ν - frac(γ, N) * g(theta^+)$ 更新状态，投影变体保持在凸约束集内，临界点处 $(theta, theta)$ 为不动点。各向同性自适应矩估计的标量二阶矩始终非负，偏差校正后的分母严格为正，首步位移不超过步长。三区间阻尼记忆核的正部积分给出连续因果矩表示。

设 $V$ 有限。对系数 $c_S in R$ 定义伪布尔多项式
$ p_c(x) = sum_(S subset.eq V) c_S * product_(v in S) x_v, quad x in lr(\{0,1\})^V. $
称其可由二次无约束二元优化表示，若存在矩阵 $A$、向量 $b$ 与常数 $c_0$，使 $p_c(x) = sum_(u,v) A_(u v) * x_u * x_v + sum_v b_v * x_v + c_0$ 在全部二元向量上成立。

#theorem[多线性表示与二次表达障碍][
任意 $f:R^V -> R$ 在二元超立方体上有唯一多线性表示，其系数由布尔格反演给出。系数族 $c$ 可无辅助变量地二次表示，当且仅当所有满足 $abs(S)>2$ 的 $c_S$ 均为零。交替三立方泛函在任一二次多项式上恒为零，故三次项构成表达障碍。对三次交互 $α * x_u * x_v * x_t$，引入二元辅助变量 $w$ 及罚项 $x_u * x_v - 2 * x_u * w - 2 * x_v * w + 3 * w$，当 $abs(α) < M$ 时，加入 $M$ 倍罚项后的全局二元极小点恰满足 $w = x_u * x_v$，且保持原问题的全局最小值。
]

#proof[
唯一性由布尔格反演与二元向量上的幂等性 $x_v^k=x_v$ 得到；三次项不可二次化由交替三立方泛函的消失性推出。罚项在二元点上的取值为 $0,1,3$，仅当 $w=x_u * x_v$ 时为零，故 $abs(α)<M$ 使罚项主导约束偏离。
]

在实内积空间 $H$ 上，对 $lr(chevron.l s, y chevron.r) != 0$ 定义
$ V_(s,y)(v) = v - frac(lr(chevron.l s, v chevron.r), lr(chevron.l s, y chevron.r)) * y, quad V_(s,y)^*(w) = w - frac(lr(chevron.l y, w chevron.r), lr(chevron.l s, y chevron.r)) * s, $
并令 $A^+(v) = V_(s,y)^*(A(V_(s,y)(v))) + frac(lr(chevron.l s, v chevron.r), lr(chevron.l s, y chevron.r)) * s$。按最新曲率对递推即得有限记忆拟牛顿算子。

#theorem[有限记忆拟牛顿算子][
若 $lr(chevron.l s, y chevron.r) != 0$，则 $A^+(y) = s$；若 $A$ 对称严格正定且 $lr(chevron.l s, y chevron.r) > 0$，则 $A^+$ 仍对称严格正定。该递推算子的作用可由双循环递推精确计算；正曲率历史保持对称正定性、逆割线方程与容量上界 $μ$。在 $bb(R)^n$ 上经单位曲率归一化后，双循环每次至多作 $4 * μ * n$ 次标量乘法。
]

#proof[
$V_(s,y)(y)=0$ 直接给出逆割线方程；平方型分解
$ lr(chevron.l A^+(v), v chevron.r) = lr(chevron.l A(V_(s,y)(v)), V_(s,y)(v) chevron.r) + frac(lr(chevron.l s, v chevron.r)^2, lr(chevron.l s, y chevron.r)) $
给出正定性遗传。双循环只是按历史逆序展开该递推并回代，逐对计数即得复杂度。
]

记 $W_k = op("max")_(0 <= j <= op("min")(k,M)) f(x_(k-j))$。非单调 Armijo 条件为
$ f(x_k + α * d_k) <= W_k + γ * α * lr(chevron.l g_k, d_k chevron.r) + η_k, quad α > 0. $
对闭凸集 $U$ 上的光滑函数 $ell$ 与梯度 $g$，令投影梯度步 $T_γ(u) = Pi_U(u - γ * g(u))$、残差 $R_γ(u) = γ^(-1) * (u - T_γ(u))$ 以及约束前向--后向包络
$ phi_γ(u) = op("inf")_(v in U) lr(( ell(u) + chevron.l g(u), v-u chevron.r + frac(1, 2 * γ) * norm(v-u)^2 )). $

#theorem[非单调下降与近端平均收敛][
在 $f$ 连续可微、初始下水平集有界且 $sum_k η_k < infinity$ 时，非单调回溯必终止，$W_k$ 单调收敛并存在子列使 $norm(g_k) -> 0$。若 $ell$ 的梯度 $L$-Lipschitz 且 $γ * L < 1$，则
$ phi_γ(u) = ell(u) - frac(γ, 2) * norm(g(u))^2 + frac(1, 2 * γ) * op("dist")(u - γ * g(u), U)^2, $
沿 $T_γ$ 一步下降至少 $frac(γ * (1 - γ * L), 2) * norm(R_γ(u))^2$。以 $T_γ(u)$ 与快速步 $u+d$ 的凸组合作二进回溯，所得近端平均牛顿型迭代使包络单调、残差平方可和且所有聚点为驻点；未知 Lipschitz 常数时的二进倍增估计最终稳定。
]

#proof[
非单调条件把相邻窗口最大值之差与步长下降量相减，求和即得 $W_k$ 收敛与残差平方可和；包络的配平方公式说明其极小点正是投影梯度步，故每次接受步贡献可求和下降。聚点处残差为零，由临界点与变分不等式的等价性即得驻定性；自适应倍增估计与真实 Lipschitz 常数的比较给出一致上界。
]

若以单侧 $(ν,M)$-Hölder 条件
$ (f'(x)-f'(y))(x-y) <= M * N(x-y)^(1+ν) $
代替双侧 Lipschitz 条件，离散梯度下降仍有单步下降恒等式、总变差估计与相应收敛判据。

最后，对实矩阵 $A:bb(R)^n -> bb(R)^m$ 及 $s in bb(N)$，定义精确受限等距常数
$ δ_s(A) = op("inf") lr(\{ δ >= 0 | (1-δ) * norm(v)_2^2 <= norm(A * v)_2^2 <= (1+δ) * norm(v)_2^2 and abs(op("supp")(v)) <= s \}). $

#theorem[受限等距与阈值误差][
$δ_s(A)$ 是非负可达的最小受限等距常数，随 $s$ 单调，且当 $s=0$ 或 $A$ 的列正交时为零。若 $abs(Ω union op("supp")(v)) <= t$，则
$ norm(((I - A^T * A) * v)_Ω)_2 <= δ_t(A) * norm(v)_2; $
若 $abs(Ω) <= t$，则 $norm((A^T * u)_Ω)_2 <= sqrt(1+δ_t(A)) * norm(u)_2$。若 $A$ 满足阶数 $k$ 与 $2 * k$、常数小于 $1$ 的受限等距条件，则硬阈值满足黄金比不等式，最优 $k$-阈值、超单纯形松弛及支撑受限最小二乘均给出常数误差界。对增广矩阵 $lr([I_m | m^(-1/2) * bold(1)_m])$，有 $δ_2(A) = m^(-1/2)$。
]

#proof[
对每个至多 $s$ 元支撑的 Gram 矩阵取最大特征偏差，有限支撑与球面紧性给出下确界可达及单调性；支撑并集估计来自 $(I-A^T * A) * v$ 的坐标限制，阈值误差由支撑内、支撑外两项分解并用受限等距控制。增广矩阵的匹配下界由向量 $e_0-e_m$ 给出。
]
