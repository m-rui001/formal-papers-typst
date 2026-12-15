== 半拉格朗日离散：网格插值、特征脚与守恒重映射

#definition[均匀网格插值][
设空间、时间步长 $Delta x, Delta t > 0$，网格点为 $x_i = i Delta x$、$t_n = n Delta t$。定义尺度化离散范数
$ norm(W)_(2,Delta x)^2 = Delta x sum_(j in bb(Z)) W_j^2, $
周期情形取有限周期求和。令 $theta = x / Delta x - floor(x / Delta x)$ 为局部坐标，分别定义分片线性插值 $I_1$、中心四点三次插值 $I_3$，以及周期 $N$ 点三角基数插值 $I_N$。更一般地，对 $q$ 点模板 $S$ 定义
$ I_S[V](x) = sum_(i in S) Lambda_(S,i)(x) V_i, $
其中 $Lambda_(S,i)$ 是均匀网格上的 Lagrange 基数多项式。
]

#theorem[插值的结构性质][
上述插值均为线性、保常数并满足节点插值；$I_1$ 单调，而 $I_3$ 在任意非零步长下不单调。当相应导数有界时，二者分别满足
$ abs(w(x) - I_1 w(x)) <= 1/8 M_2 (Delta x)^2, quad abs(w(x) - I_3 w(x)) <= 3/128 M_4 (Delta x)^4, $
其中 $M_k$ 是 $w$ 的 $k$ 阶导数上界；它们也分别精确再现一次与三次多项式。一般 $q$ 点模板插值精确再现次数不超过 $q-1$ 的多项式。周期三角插值精确再现次 Nyquist 模态；其常位移算子在 $N$ 为奇数时于上述范数下为等距，对任意 $N$ 非扩张，偶数 $N$ 的半格平移湮灭 Nyquist 模态。保单调性与非扩张性对凸组合及迭代封闭，准非扩张迭代给出 $(1+C Delta t)^n$ 与 $exp(C T)$ 界。
]

#definition[半拉格朗日步][
对一维线性输运方程 $u_t + f(x,t) u_x = 0$，特征曲线满足
$ frac(partial, partial s) X(x,t,s) = f(X(x,t,s), s), quad X(x,t,t) = x. $
沿特征线有 $u(x,t) = u(X(x,t,t-Delta t), t-Delta t)$。若 $X_Delta$ 是计算出的回退特征脚，则一步半拉格朗日格式为
$ V_i^(n+1) = I V^n (X_Delta(x_i,t_(n+1),t_n)). $
对扩散部分，令位移 $delta$ 由
$ delta = sqrt(2 Delta t nu(x + s delta)) $
确定，其中 $s=1$ 或 $s=-1$；相应的两点加权值用于逼近向两侧位移后的函数值。
]

#theorem[特征脚与扩散位移的相容性][
在速度场空间 Lipschitz 及轨迹相应高阶导数有界的条件下，显式 Euler、二阶中点法与隐式中点法的特征脚误差分别为
$ O((Delta t)^2), quad O((Delta t)^3), quad O((Delta t)^4). $
隐式中点方程在 $(Delta t / 2) F_1 < 1$ 下为压缩映射，故解唯一。扩散位移若满足
$ frac(sqrt(Delta t / 2) M_nu, sqrt(nu_"min")) < 1, $
则位移算子为压缩映射，存在唯一不动点，且该不动点落在 $[sqrt(2 Delta t nu_"min"), sqrt(2 Delta t nu_"max")]$ 中；仅有 $0 <= nu <= nu_"max"$ 的连续性时，二分法仍保证区间套中存在不动点。在无 $nu_"min" > 0$ 假设时，一、二阶及非对称三阶矩估计成立，故两点平均给出一阶抛物相容近似；用 $O((Delta t)^2)$ 的位移近似替换不改变这一相容性。若特征脚误差为 $O((Delta t)^(r+1))$、空间插值误差为 $O((Delta x)^m)$，则局部截断误差为
$ O((Delta t)^r) + O((Delta x)^m / Delta t). $
若仅假设特征脚误差为 $O((Delta t)^r)$，则一致性阶数降为 $r-1$。
]

#proof[
沿特征线有恒等式 $u(x_i,t_(n+1)) = u(X(x_i,t_(n+1),t_n),t_n)$。于是截断误差由特征脚偏差按空间 Lipschitz 常数 $L_u$ 放大的部分与插值误差相加而成，分别为 $O((Delta t)^(r+1))$ 和 $O((Delta x)^m)$；同除以 $Delta t$ 即得所陈界。若只知脚误差 $O((Delta t)^r)$，同一估计只留下 $O((Delta t)^(r-1))$。
]

矩形胞上的 $Q^1$ 函数具有形状 $c_0+c_1x+c_2y+c_3x y$。四个角值确定的双线性插值在非退化矩形上存在且唯一，并精确再现 $Q^1$ 函数。给定位移场 $(alpha,beta)$，令
$ Phi_tau(x,y) = (x + tau alpha(x,y), y + tau beta(x,y)), $
其 Jacobi 行列式为
$ J_tau = (1 + tau partial_x alpha)(1 + tau partial_y beta) - tau^2 partial_y alpha partial_x beta. $
当 $alpha,beta$ 为双线性函数时，$J_tau$ 为仿射函数。

#theorem[变形胞上的通量与输运恒等式][
若 $alpha,beta$ 在胞上 $L$-Lipschitz 且 $abs(tau) L < 1$，则 $Phi_tau$ 单射。若在胞上 $J_tau >= 0$，则可测子集的面积由 Jacobi 行列式换元给出；当 $J_tau > 0$ 时其像具有正面积。双线性位移下四角有向三角面积的正性给出变形保持定向的边界判据。对 $C^1$ 的上述单射变形，二维 Piola 散度恒等式与 Gauss–Green 公式把胞内散度积分化为逆时针边界通量；相邻胞在变形公共边上的通量相消，故总通量可分片求和。进一步，对随 $Phi_tau$ 运动的双线性四边形，Reynolds 输运定理给出
$ frac(dif, dif t) integral_(Phi_tau(K)) u = integral_(Phi_tau(K)) (u_t + op("div")(u (alpha,beta))), $
该式适用于线性对流扩散及非线性守恒扩散方程；纯拉格朗日守恒时，移动胞质量的时间导数恒为零。
]

为在分片重构中保持胞平均，对正有限测度胞 $K$ 和候选重构 $p$ 定义均值移动
$ R_K p(x) = p(x) - frac(1,op("meas")(K)) integral_K p(y) dif y + frac(M,op("meas")(K)). $
它满足精确质量守恒 $integral_K R_K p(y) dif y = M$。若 $abs(p-u) <= epsilon.alt_1$ 且目标质量误差不超过 $epsilon.alt_0 op("meas")(K)$，则 $abs(R_K p(x)-u(x)) <= 2 epsilon.alt_1 + epsilon.alt_0$ 在 $K$ 上一致成立；在所有具有指定胞积分的可积函数中，$R_K p$ 是 $L^2(K)$ 中最小化 $integral_K (q-p)^2 dif y$ 的正交投影。
