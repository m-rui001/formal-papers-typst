== 非线性规划的最优性条件与罚函数方法

考虑实巴拿赫空间上的光滑约束极小化问题。

#definition[非线性规划与 KKT 条件][
设 $E$ 为实巴拿赫空间，$f:E->bb(R)$，等式约束 $h_i:E->bb(R)$（$i in I$）与不等式约束 $g_j:E->bb(R)$（$j in J$）。可行集与起作用集分别为
$ cal(F) = lr(\{ x in E | h_i(x) = 0, g_j(x) >= 0 \}), quad cal(A)(x) = lr(\{ j in J | g_j(x) = 0 \}). $
定义拉格朗日函数
$ L(x,mu,lambda) = f(x) - sum_(i in I) mu_i h_i(x) - sum_(j in J) lambda_j g_j(x). $
若 $x in cal(F)$、$lambda_j >= 0$、互补条件 $lambda_j g_j(x) = 0$ 成立，且 $D_x L(x,mu,lambda) = 0$，则称 $(x,mu,lambda)$ 为 KKT 三元组。
]

若等式约束及起作用不等式约束的 Fréchet 导数线性无关，称该点满足 LICQ；若等式导数线性无关，且存在方向 $d$ 使 $D h_i(x)d=0$、$D g_j(x)d>0$（$j in cal(A)(x)$），称满足 MFCQ；若可行集的 Bouligand 切锥等于线性化可行锥，称满足 ACQ。有限约束下 LICQ 蕴含 MFCQ，MFCQ 蕴含 ACQ；仿射约束恒满足 ACQ。

#theorem[一阶必要条件][
设 $x_0$ 是 $f$ 在 $cal(F)$ 上的局部极小点。若 $f$ 在 $x_0$ 可微、约束严格可微且 LICQ 成立，则存在唯一乘子 $(mu,lambda)$ 使 $(x_0,mu,lambda)$ 为 KKT 三元组。以 MFCQ 或 ACQ 替代 LICQ 时，仍存在 KKT 乘子，但未必唯一。无约束规范时，在适当可微性下存在不全为零且满足 $z_j>=0$、$y_0>=0$ 的 Fritz–John 乘子 $(y_0,y_i,z_j)$，其中 $y_0$ 可能为零。
]

对 KKT 三元组 $(x_0,mu,lambda)$，定义临界锥
$ cal(C)(x_0,lambda) = lr(\{ d in E | D h_i(x_0)d=0, D g_j(x_0)d>=0 (j in cal(A)(x_0)), D g_j(x_0)d=0 (lambda_j>0) \}). $

#theorem[二阶条件][
设目标与约束二阶可微。若 $D_x^2 L(x_0,mu,lambda)(d,d)>0$ 对所有非零 $d in cal(C)(x_0,lambda)$ 成立，则 $x_0$ 是严格局部极小点，并在邻域内具有二次增长。反之，若 $x_0$ 是局部极小点且 LICQ 成立，则 $D_x^2 L(x_0,mu,lambda)(d,d)>=0$；无约束规范时，可用 Fritz–John 拉格朗日函数的二阶导数得到相应非负性，但曲率可能仅由 $y_0=0$ 的部分控制。
]

外点罚以非负函数 $P$ 刻画约束违背，令 $Q_tau(x)=f(x)+tau P(x)$。精确罚则把等式与不等式违背同时并入一个 $1$-范数型罚项。

#theorem[外点罚与精确罚][
设 $P>=0$ 且 $P(x)=0 <=> x in cal(F)$。若 $x_k$ 全局极小化 $f+tau_k P$，其中 $0 <= tau_k -> infinity$，则 $P(x_k)$ 不增并趋于零，任何聚点都可行且为原问题的全局极小点；若仅有 $P(x_k)->0$ 而无 $tau_k -> infinity$，聚点仍具有同样的可行性与最优性。另一方面，在 LICQ 与一阶 KKT 条件下，当罚参数 $rho$ 超过相应乘子阈值时，原问题的局部极小点也是
$ f(x) + rho( sum_i |h_i(x)| + sum_j op("max")(-g_j(x),0)) $
的局部极小点。
]

分式规划可由辅助变量化为二次形式，也可用参数化方法求解。

#theorem[分式规划的等价形式][
设 $g>0$。对复值分子 $f$，$x_0$ 最大化 $norm(f(x))^2/g(x)$ 当且仅当 $(f(x_0)/g(x_0),x_0)$ 最小化
$ Phi(v,x) = norm(v)^2 g(x) - 2 op("Re")(overline(v) f(x)). $
对实值分子，$x_0$ 最小化 $f(x)/g(x)$ 当且仅当它以 $r=f(x_0)/g(x_0)$ 最小化 $f-r g$。函数 $F(r)=op("inf")_K (f-r g)$ 随 $r$ 单调不增；在可行集紧且 $g$ 连续正的条件下，$F(r)=0$ 当且仅当 $r$ 为最优比值，且 Dinkelbach 迭代
$ r_(k+1) = f(x_(k+1))/g(x_(k+1)) $
在初始上界假设下单调下降并收敛到该值。
]

作为非线性约束的重要松弛工具，双线性乘积的 McCormick 包络给出精确凸包；对两两交互图，当图为森林时逐边松弛仍然精确，而四环会产生严格间隙。
