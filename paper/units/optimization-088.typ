== 变分分析：切锥、次微分与正则化

#definition[正切锥][
设 $S subset E$，$x in E$。正 Bouligand 切锥为
$ T_S^+(x) = \{ v in E | v_n -> v, t_n > 0, t_n -> 0, x + t_n v_n in S "最终" \} , $
其中下标 $n$ 遍历自然数。它是可行曲线在 $x$ 处右割线极限之集；当 $S$ 闭时，$T_S^+(x)$ 为闭锥。
]

正切锥对平移和正齐次伸缩不变，并对并、有限交、笛卡尔积、连续线性映射及闭子模给出相应演算；区间与有限盒的切锥可逐坐标显式刻画，凸集的切锥等于径向锥的闭包。闭凸集到切锥的投影满足 Moreau 正交性、非扩张性和变分不等式，投影为零当且仅当向量属于法锥；Zarantonello 右差商收敛到该投影。多面体的法锥可由临界锥与活动约束的极锥表达，成为法锥链式法则的几何基础。对集值映射，上半连续、calmness 与点态 Lipschitz 连续控制像集的外包与距离；有限闭域上的上半连续分解保持不动点集闭。弱星对偶中，有限支撑非负锥的 Carathéodory 表示、紧锥闭性及齐次与非齐次线性 Farkas 引理，将锥包含化为对偶半空间检验。凸集相对内点交与支撑函数的精确下卷积给出稳健线性不等式分解；相对内点条件失效时，二维相切圆盘与下半平面给出反例。

#theorem[变分原理与误差界][
设 $X$ 为完备度量空间，$f:X-> bb(R)$ 下半连续且有下界 $m$。若 $f(x_0) <= m + epsilon$ 且 $epsilon,r>0$，则存在 $y$ 使
$ f(y) <= f(x_0) - frac(epsilon, r) d(x_0,y), quad d(x_0,y) <= r, $
且 $f(z) > f(y) - frac(epsilon, r) d(y,z)$ 对一切 $z != y$ 成立；从而存在 $f(y_n)-> inf f$ 且度量下降斜率趋于 $0$ 的 Palais–Smale 极小化序列。对凸下半连续泛函，全局线性误差界 $mu d(x,\{f <= c\}) <= max(f(x)-c,0)$ 与度量下降斜率下界 $mu$ 等价；平方误差界对应 Łojasiewicz–Kurdyka 斜率不等式。
]

#definition[下导数与 Clarke 正则性][
对 $f:E-> overline(bb(R))$ 和有限点 $f(x_0)$，Rockafellar 下导数定义为
$ d f(x_0;h) = op("liminf")_(t -> 0^+, u -> h) frac(f(x_0 + t u) - f(x_0), t) . $
它关于方向下半连续且正齐次；若有限，则给出局部下 Lipschitz 控制。方向导数存在时不超过 Clarke 方向导数。称 $f$ 在 $x_0$ 为 Clarke 正则，若方向导数存在且等于 Clarke 方向导数对一切方向成立；凸且局部 Lipschitz 的函数正则，而 $-abs(t)$ 在 $0$ 处不正则。
]

次微分和定理给出 $partial(f+h)(x)subset partial f(x)+partial h(x)$，在 $F$-正则时取等号并可整体化。Clarke–Rockafellar 次微分弱星闭且达到最小对偶范数；在 $F$-正则点，局部度量斜率等于该最小范数。弱次微分以锥支撑函数替代线性支撑，$(0,0)$ 属于弱次微分刻画全局极小；对称次微分合并上下次微分，其有限维局部 Lipschitz 凸包为 Clarke 次微分，并出现严格包含链。一致凸与一致光滑由模和 Young–Fenchel 共轭对偶刻画，$partial f$ 的一致单调性等价于 $f$ 的一致凸性。

#theorem[双侧 Kurdyka–Łojasiewicz 性质][
设 $phi.alt:E-> overline(bb(R))$，$phi.alt(x_0)$ 有限。称 $phi.alt$ 在 $x_0$ 满足指数 $theta in lr([0,1))$ 的双侧 Łojasiewicz 性质，若某邻域 $U$、$eta,c>0$ 使
$ c abs(phi.alt(y)-phi.alt(x_0))^theta <= norm(xi), quad xi in partial phi.alt(y), y in U . $
指数单调：在 $theta_1$ 成立则在所有 $theta_2 in lr([theta_1,1))$ 成立；若 $0 in.not partial phi.alt(x_0)$，则对所有 $theta in lr([0,1))$ 自动成立。局部性质可在紧集上一致化；拟可加去奇异函数对有限和封闭，幂型轮廓属于此类。
]

#theorem[Tikhonov 正则化][
设 $H$ 为实 Hilbert 空间，$f:H-> overline(bb(R))$ 真、凸、下半连续且极小元集非空。泛函 $f_epsilon(x)=f(x)+frac(epsilon,2) norm(x)^2$ 有唯一极小元 $p_epsilon$，且 $p_epsilon-> x^*$ 强收敛，$x^*$ 是 $f$ 的最小范数极小元。若极小元集为空，则 $norm(p_epsilon)-> +infinity$。路径满足 $norm(p_(epsilon_2)) <= norm(p_(epsilon_1))$（$0<epsilon_2<=epsilon_1$）及 Attouch–Cominetti 内积估计；值函数在 $(0,infinity)$ 上可微，导数为 $frac(1,2) norm(p_epsilon)^2$。对 $f(x)=abs(x-1)$，$p_epsilon = min(1, epsilon^(-1))$，值函数在折点仍连续可微。
]

#theorem[倾斜稳定性][
设 $H$ 为有限维实内积空间，$phi.alt:H-> overline(bb(R))$ 真、下半连续且凸，$0 in partial phi(overline(x))$。则 $overline(x)$ 是倾斜稳定局部极小元，当且仅当二阶次微分 $partial^2 phi(overline(x),0)$ 为 $kappa$-下定（某 $kappa>0$）；等价地，存在 Lipschitz 的局部极小元选择 $m(v)$ 满足 $m(0)=overline(x)$。平滑二次函数与 $t^2/2+abs(t)$ 给出正例，零泛函在非平凡空间中不倾斜稳定。
]

对 $C^(1,1)$ 函数，二阶对称次微分非空、序列图像闭，$C^2$ 时退化为 Hessian 像，并给出非光滑二阶 Taylor 公式；SC 导数对平移、局部一致和图像反演保持对称，多面体法锥满足 Poliquin–Rockafellar 包含与 Gfrerer–Outrata 公式。无界 o-极小 KL 不等式由径向与球面梯度分解给出，近端次微分与二阶差商则用于二阶上图可微性。
