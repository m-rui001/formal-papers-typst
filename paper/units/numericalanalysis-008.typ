== Bernstein–Bézier 表示、细分与样条逼近

#definition[Bézier 曲线与极形式][
设 $d in bb(N)$，$d$ 次 Bernstein 基多项式为
$ B_i^d(t) = binom(d, i) t^i (1 - t)^(d-i), quad i = 0, ..., d. $
对实向量空间 $E$ 中的控制点列 $c = (c_0, ..., c_d)$，其 Bézier 曲线为
$ cal(P)_c(t) = sum_(i=0)^d B_i^d(t) c_i. $
曲线 $cal(P)_c$ 的极形式是唯一对称、对每个变量仿射且满足 $cal(B)_c(t, ..., t) = cal(P)_c(t)$ 的映射 $cal(B)_c : bb(R)^d -> E$，其显式为
$ cal(B)_c(u) = sum_(S subset.eq lr(\{1, ..., d\})) lr((product_(k in S) u_k product_(k in.not S) (1 - u_k))) c_(abs(S)). $
]

#theorem[单变量细分与求导][
Bernstein 基在 $[0,1]$ 上非负且和为 $1$，并在 $(0,1)$ 上线性无关，因此 $cal(P)_c(0) = c_0$、$cal(P)_c(1) = c_d$。极形式在变量置换下不变，各坐标仿射；当 $u in [0,1]^d$ 时有凸包界
$ cal(B)_c(u) in "conv" lr(\{c_0, ..., c_d\}). $
de Casteljau 递归的结果与极形式一致。对区间 $[a,b]$，取细分控制点 $tilde c_p = cal(B)_c(a, ..., a, b, ..., b)$，其中前 $d-p$ 个变量为 $a$、后 $p$ 个为 $b$，则成立重参数化恒等式
$ cal(P)_(tilde c)(s) = cal(P)_c((1 - s) a + s b). $
导数由前向差分控制点给出：
$ frac(upright("d"), upright("d") t) cal(P)_c(t) = sum_(i=0)^(d-1) B_i^(d-1)(t) d (c_(i+1) - c_i). $
]

对控制网 $C = (C_(r s))$ 定义张量积曲面
$ cal(S)_C(xi, eta) = sum_(r, s) B_r^m(xi) B_s^n(eta) C_(r s), $
对控制网 $P = (P_(i j k))$ 定义张量积体
$ cal(V)_P(u, v, w) = sum_(i, j, k) B_i^(d_1)(u) B_j^(d_2)(v) B_k^(d_3)(w) P_(i j k). $
极形式沿各坐标嵌套，箱形细分控制网由极形式在端点处取值给出。

#theorem[张量积细分、唯一性与收敛][
嵌套极形式满足对角恒等式，且张量积曲面或体的系数在相应开区域 $(0,1)^2$ 或 $(0,1)^3$ 上唯一。仿射箱限制保持重参数化。它们连续，二变量情形实为解析；偏导数由差分控制网给出，乘积由二项卷积闭合。各层二进细分控制网一致收敛到原曲面。对标量二变量曲面，在 $[0,1]^2$ 上的严格正性等价于某一层的全部二进控制网系数严格正。三变量细分控制网具有 $O(h^2)$ 误差，并在原函数严格正时于足够细的均匀细分上给出正的子控制网。
]

给定四个控制点 $Q_0, ..., Q_3$ 与张力 $tau$，满足端点插值 $cal(R)(0) = Q_1$、$cal(R)(1) = Q_2$ 及端点切向
$ cal(R)'(0) = frac(tau, 2) (Q_2 - Q_0), quad cal(R)'(1) = frac(tau, 2) (Q_3 - Q_1) $
的唯一三次多项式段称为张力为 $tau$ 的 Catmull–Rom 段。

#theorem[Catmull–Rom 样条与 Bézier 转换][
当 $tau = 0$ 时，该段退化为光滑化弦段 $Q_1 + (3 t^2 - 2 t^3)(Q_2 - Q_1)$，且位于 $Q_1$ 与 $Q_2$ 之间。相邻段在五个连续控制点上位置与切向一致，故整条链为 $C^1$ 连续。当张力非零时，Catmull–Rom 控制点组与三次 Bézier 控制点组由可逆线性映射相互转换，故每段都是三次 Bézier 曲线；当 $Q_2 != Q_0$ 时，离去切向范数随 $tau >= 0$ 严格增大。
]

设 $p in bb(N)$，中心整节点为 $k - (p-1)/2$，以 Cox–de Boor 递推定义 $p$ 次中心基数 B 样条 $M_(p+1)$。其 Speleers 拟插值采用对称整数节点 $-floor(p/2), ..., floor(p/2)$ 与由中心 de Boor–Fix 泛函给出的对称权。

#theorem[基数 B 样条与 Speleers 拟插值][
$M_(p+1)$ 平移不变，满足单位分解、反射对称、支撑内严格正以及单位盒核卷积递推。当 $p >= 1$ 时，$M_(p+1)$ 连续，且 $M_(p+2)$ 可微。Speleers 拟插值精确再现次数不超过 $p$ 的多项式；胞平均与 Speleers 系数相容，并保持相应次数。
]

在连续 $L^2([0,1])$ 空间中，取 Bernstein 基的 Gram 矩阵 $G_M$ 与矩向量 $mu_M(f)$，并令最小二乘系数向量为 $c_M(f) = G_M^(-1) mu_M(f)$。将投影作用于基函数即得积分与微分运算矩阵。

#theorem[Bernstein 最小二乘投影与运算矩阵][
Gram 矩阵元素具有闭式
$ G_M(i, j) = frac(binom(M, i) binom(M, j), (2M + 1) binom(2M, i + j)), $
它对称正定；$c_M(f)$ 是 $L^2([0,1])$ 范数极小解，并精确恢复次数不超过 $M$ 的多项式。对左 Riemann–Liouville 积分与 Caputo 导数所得运算矩阵 $P_M^(alpha)$、$D_M^(beta)$，其转置乘以多项式系数向量，等于相应积分或导数在 Bernstein 基下的投影系数；整数阶时求导精确，正阶时消去常数。三维时空展开的系数唯一，两个方向的运算矩阵满足 Kronecker 乘积并彼此交换。
]
