== 非光滑变分分析：次微分、切锥与收敛性

以下恒在实赋范空间或实内积空间上讨论取值于 $overline(bb(R))$ 的函数，并用 $B$ 记对偶对 $(E,F,B)$ 的配对。

#definition[凸分析工具][
对 $S subset E$ 定义特征指示
$ delta_S(x) = cases(0 & x in S, +infinity & x in.not S), $
支撑函数 $sigma_{B,S}(y)=sup_(x in S) B(x,y)$，以及 $f,g:E->overline(bb(R))$ 的下卷积
$ (f square g)(x)=inf_(z in E)(f(z)+g(x-z)). $
]

#theorem[共轭与下卷积][
在关于 $B$ 的 Legendre–Fenchel 共轭下，$delta_S^*=sigma_{B,S}$；当 $E$ 为局部凸空间且 $B$ 表示其对偶时，每个闭凸集 $S$ 都满足 $(sigma_{B,S})^*=delta_S$。若 $f,g$ 处处不为 $-infinity$，则
$ (f square g)^* = f^* + g^*. $
若下卷积在 $x$ 处经 $z$ 精确达到且两项有限，则对应次微分满足
$ partial_B(f square g)(x)=partial_B f(z) inter partial_B g(x-z). $
]

这些恒等式把闭凸集的几何、下卷积与凸共轭统一起来；特别地，Huber 损失 $h_gamma$ 是 $|t|$ 与 $t^2/(2 gamma)$ 的下卷积，因而为 $C^1$ 凸函数，且其 Bregman 散度有下界。类似地，最小时间函数满足规范表示 $cal{T}^F_Omega(x)=inf_{omega in Omega}rho_F(omega-x)$，其在投影点处可由法锥与规范次微分的交分解；有限点下确界的 Moreau 包络与邻近预解式也可分解到活跃分支上。由标量损失生成的半二次正则化满足弱 Moreau–Fenchel 不等式，且相应邻近目标全局凸。

#definition[内切锥与极限次微分][
对 $S subset E$，借距离函数定义内切锥与二阶内切集
$ T_i(S,x)=\{h | x in overline(S) and lim_(t -> 0^+) op("dist")(x+t h,S)/t=0\}, $
$ T_i^((2))(S,x;h)=\{w | x in overline(S) and lim_(t -> 0^+) op("dist")(x+t h+(t^2/2)w,S)/t^2=0\}. $
对 $phi:E->overline(bb(R))$，其在有限值点 $x$ 的极限次微分 $partial phi(x)$ 由 Fréchet 次梯度沿 $u_n->x$、$phi(u_n)->phi(x)$ 的范数极限组成；取 $phi=delta_Omega$ 便得到法锥 $N_Omega(x)$。
]

内切锥恒闭，对集合包含单调、平移不变、正齐次且取闭包不变；对凸集，它与 Bouligand 正切锥一致。二阶内切集非空蕴含一阶方向属于 $T_i(S,x)$，且对凸集为凸。内部位移锥恒开，并恰为补集的 Bouligand 正切锥的补集；相应图导数给出集值映射的内部图导数。欧氏 Lorentz 锥的投影在锥内、负锥内与外部光滑，在边界和原点处的 Bouligand 极限雅可比由相应的分块线性算子集合给出；Clarke 广义雅可比中的每个算子均自伴、半正定且谱位于 $[0,1]$。

#theorem[最优性条件][
若 $phi(x)$ 有限且 $x$ 为局部极小点，则 $0 in partial phi(x)$。对 Hilbert 空间上局部 Lipschitz 的实函数 $f$，Clarke 广义梯度 $partial_C f(x)$ 非空、范数闭且具闭图，并满足 Lebourg 中值定理；当 $f$ 凸时它与凸次微分一致。若 $S$ 凸且 $x in S$ 是 $f$ 在 $S$ 上的局部极小点，则
$ 0 in partial_C f(x)+N_S(x). $
]

这一乘子型条件在光滑扰动及有限和、逐点最大值规则下保持；在局部度量次正则条件下，超双曲光滑还给出约束乘子上界，而导数的度量次正则性推出局部二次增长，并把 KL 指数传给前后向包络。

#theorem[KL 性质与下降轨道][
在完备空间中定义局部斜率
$ |nabla f|(x)=limsup_(y -> x, y != x) frac([f(x)-f(y)]^+, d(x,y)), $
则 Ekeland 变分原理、Lipschitz 变分原理以及有效斜率定义域在图像中的稠密性成立。凹去奇函数在区间内部自动 $C^1$；非临界有限值点具有线性去奇函数，指数 $theta$ 的 Łojasiewicz 界对更大的 $theta$ 仍成立，并蕴含局部 KL 性质。统一化 KL 引理与沿收敛子列的局部 KL 估计推出下降序列的有限长度与全序列收敛。若集值算子并上半连续并具下半连续 Lyapunov 函数，则迭代轨道的有界聚点均为不动点，在适当分量分解下得到全局收敛与局部线性速率。
]

称 $v in N(infinity;Omega)$，若存在 $x_k in Omega$、$norm(x_k)->infinity$ 及 Fréchet 法向量 $w_k->v$；由上图极限法向量相应定义 $partial f(infinity)$ 与奇异次微分，并沿方向 $u$ 定义方向版本。

#theorem[无穷远变分与活动流形][
有限维中，满足无穷远奇异资格条件时，无穷远极限次微分服从有限和与逐点最大值规则；$f$ 在无穷远处 Lipschitz 当且仅当其无穷远奇异次微分退化为 $\{0\}$，且此时无穷远极限次微分有界；欧氏距离的方向无穷远次微分可由目标集显式表示。另若 $f$ 在嵌入子流形 $M$ 上于 $overline(x)$ 部分光滑、近端正则且次微分连续，并且 $v$ 属于 $partial f(overline(x))$ 的内蕴相对内部，则任何满足 $x_n->overline(x)$、$v_n in partial f(x_n)->v$ 的序列最终进入 $M$。
]
