== 稀疏多项式优化与最速下降的收敛理论

设 $iota$ 为有限非空指标集，$R >= 0$。缩放单纯形
$ Delta_iota(R) = lr(\{ x in bb(R)^iota | x_i >= 0, sum_i x_i = R \}) $
在 $R=1$ 时即概率分布集，且对任意 $R$ 为凸集。次数不超过 $d$（无常数项）的多项式可写为各次齐次张量形式之和。对称化张量不改变对角多项式值；将低次项乘以 $lr((sum_i x_i) / R)^(d-m)$ 可齐次化为 $d$ 次形式，在 $R != 0$ 时保持 $Delta_iota(R)$ 上的函数值。

#theorem[缩放单纯形上的多项式最小值][
设 $P(x)=sum_(m=1)^d T_m(x, dots, x)$ 为 $bb(R)^iota$ 上次数不超过 $d$ 的多项式。将它对称化并按 $R$ 齐次化，所得 $d$ 次对称张量形式在 $Delta_iota(R)$ 上与 $P$ 相同。特别地，当 $R >= 0$ 时，$P$ 在 $Delta_iota(R)$ 上取得全局最小值。
]
#proof[
对称化是对多指标作平均，故在对角代入 $x, dots, x$ 时值不变；齐次化利用 $sum_i x_i = R$ 把低次项补为 $d$ 次。缩放单纯形是紧集，连续函数由 Weierstrass 定理取得最小值。
]

令 $S_omega(r) = op("sgn")(r) op("max")(abs(r) - omega, 0)$ 为软阈值。对 $a in bb(R)^iota$，考虑 $L_a(x)=chevron.l a, x chevron.r - omega norm(x)_1$。

#theorem[球面软阈值最优性][
设 $omega >= 0$，$a in bb(R)^iota$。若 $S_omega(a) != 0$，则 $L_a$ 在欧氏单位球面上的最大点为 $S_omega(a) / norm(S_omega(a))_2$；若 $S_omega(a)=0$，则最大值在某个坐标方向取得。进一步，对任意满足 $norm(x)_2=1$ 的 $x$，有 $1 - omega sqrt(abs(iota)) <= norm(S_omega(x))_2$。
]
#proof[
关键是软阈值的逐坐标变分不等式：它给出一维近端问题的上界，等号由 Cauchy–Schwarz 刻画。若 $S_omega(a) != 0$，上界在 $x$ 平行于 $S_omega(a)$ 时取到；死区情形逐坐标均非正，取绝对值最大的坐标方向即可。
]

软阈值能量 $E_omega(x)=sum_i lr(op("max")(abs(x_i)-omega, 0))^2$ 在单位球面上的最小值，在 $0 <= omega <= 1 / sqrt(abs(iota))$ 时由均匀单位向量达到，在 $omega >= 1 / sqrt(abs(iota))$ 时为零。

#proposition[精确最速下降与循环最速下降][
设 $A$ 为实对称正定矩阵，$q(x)=frac(1,2) x^T A x - c^T x$。其唯一极小点为 $x_"min" = A^(-1) c$。对非零梯度 $g=A x-c$，精确步长
$ alpha(g)=frac(g^T g, g^T A g) $
使
$ q(x-alpha g)=q(x)-frac((g^T g)^2, 2 g^T A g), quad (g-alpha A g)^T g = 0. $
以周期 $m$ 运行时，在每个周期边界重算步长并在周期内复用，则梯度满足 $g_(k+1)=(I-alpha_k A)g_k$。
]
#proof[
沿射线把 $q(x-alpha g)$ 写成 $alpha$ 的二次函数，顶点给出精确步长，代入即得减少量；正交性来自二次函数在极小点导数为零。循环最速下降的递推由 $g(x-alpha g)=g(x)-alpha A g$ 逐步迭代得到。
]

对迭代序列 $\{x_k\}$，定义根收敛因子
$ R_1(\{x_k\}, x_"min") = op("limsup")_(k -> infinity) norm(x_k - x_"min")^(1/k) in [0, infinity]. $
$R_1=0$ 为 $R$-超线性，$0<R_1<1$ 为严格 $R$-线性。因子小于 $1$ 等价于存在几何包络 $norm(x_k-x_"min") <= C mu^k$（$0<mu<1$），而 $R_1=0$ 等价于对任意 $r>0$ 最终有 $norm(x_k-x_"min") <= r^k$。$Q$-线性收敛蕴含 $R_1<1$；$R$-超线性与严格 $R$-线性互斥。若误差满足 $m$ 步缩放 $e_(k+m)=q e_k$，则根因子为 $q^(1/m)$。

在 $A=op("diag")(2)$、$c=(6)$、$x_0=0$ 的一维基准中，一次迭代即到达 $x_"min"=(3)$，根收敛因子为 $0$；在 $A=op("diag")(1,3)$、$c=0$、$x_0=(1,1/3)$ 的二维基准中，对任意周期长度 $m >= 1$ 有 $norm(x_k-x_"min")_2=(sqrt(10)/3)2^(-k)$，根收敛因子恰为 $1/2$，呈严格 $R$-线性收敛但非超线性。一般若 $0<lambda_"min" <= lambda_"max"$ 给出 $A$ 的 Rayleigh 商界，令 $kappa=lambda_"max"/lambda_"min"$，则一步最速下降的目标误差收缩为 $(1-frac(2,kappa+1))^2$，$k$ 步后为该因子的 $k$ 次幂；该估计由 Kantorovich 不等式得到，且在二维对角基准上取等号。

对字典矩阵 $A$，定义 $mu(M)=op("max")_(i != j) abs(M_(i j))$ 及
$ tilde(mu)(A)=op("inf") lr(\{ mu(W A) | (W A)_(i i)=1 \}). $
当 $A$ 的列均为单位范数时，$A^T$ 是可行矩阵，故 $tilde(mu)(A) <= mu(A^T A)$，且该下确界由某个单位对角左拟逆 $W$ 达到。若 $(W A)_(i i)=1$ 且非对角元绝对值不超过 $mu$，则 $I-alpha W A$ 在任意有限支撑上给出显式的坐标和收缩界。

#theorem[Tikhonov 加权 Lasso 的 ISTA 收敛][
设
$ F(z)=frac(1,2) norm(y-A z)_2^2 + frac(kappa,2) norm(W z-d)_2^2 + sum_i w_i abs(z_i), $
其中 $kappa >= 0$，$w_i >= 0$。令 $nabla f(z)=A^T(A z-y)+kappa W^T(W z-d)$，并令 $T_t(z)=S_(t w)(z-t nabla f(z))$，其中软阈值逐坐标作用。若 $t>0$，则 $z$ 为全局极小点当且仅当 $T_t(z)=z$。若 $0<t<2/(norm(A)_F^2+kappa norm(W)_F^2)$ 且 $F$ 存在全局极小点，则从任意初值出发的 ISTA 迭代收敛到极小点。
]
#proof[
固定点方程正是 $F$ 的近端一阶最优性条件。Frobenius 范数估计给出平滑部分的二次上界；当 $t$ 小于阈值的倒数关系时，该上界保证每步目标值下降，结合极小点存在得到收敛。
]

#theorem[加权 Lasso 的 KKT 筛选与对角恢复][
对 $F_0(z)=frac(1,2) norm(y-A z)_2^2 + sum_j w_j abs(z_j)$（$w_j >= 0$），设 $hat z$ 为全局极小点，令 $r=A^T(y-A hat z)$。若 $hat z_j=0$，则 $abs(r_j) <= w_j$；若 $hat z_j != 0$，则 $r_j=w_j op("sgn")(hat z_j)$。因此 $abs(r_j)<w_j$ 必推出 $hat z_j=0$。若 $A^T A=op("diag")(d)$ 且 $d_j>0$，则唯一极小点由 $hat z_j=S_(w_j)((A^T y)_j)/d_j$ 给出。又若真实信号 $z$ 在 $S$ 外为零，对 $j in.not S$ 有 $abs((A^T eta)_j) <= w_j$，对 $j in S$ 有 $w_j+abs((A^T eta)_j)<d_j abs(z_j)$，则极小点恰在 $S$ 上非零并保持符号。
]
#proof[
KKT 条件来自 $ell_1$ 项的次微分 $w_j partial abs(z_j)$，严格不等式排除活跃坐标。对角 Gram 情形逐坐标解一维软阈值问题，唯一性由 $d_j>0$ 得到。恢复条件比较信号项与噪声项，严格不等式保证支撑与符号不变。
]

最后，令 $s_p(x)=abs(x)^p op("sgn")(x)$ 为符号幂。

#theorem[有限时间 Lyapunov 比较][
设 $V$ 在 $[t_0, infinity)$ 上非负且局部绝对连续，$alpha,beta>0$，$0<q<1$。若几乎处处有
$ V'(t) <= -alpha V(t)-beta V(t)^q, $
则 $V$ 在有限时间灭绝，灭绝时间由
$ frac(1,alpha(1-q)) op("log") lr(1+frac(alpha,beta) V(t_0)^(1-q)) $
控制。在非奇异终端滑模流形上，关系 $z_1+frac(1,beta) s_gamma(dot(z_1))=0$ 几乎处处给出 $dot(z_1)=-beta^(1/gamma) s_(1/gamma)(z_1)$，从而同样有限时间到达。
]
#proof[
令 $W=V^(1-q)$，链式法则把微分不等式化为 Bernoulli 比较方程，积分即得有限时间灭绝。终端滑模情形代入符号幂的逆关系，得到相同结构的一维比较方程。
]
