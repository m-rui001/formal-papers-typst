== 数值求积的误差核与结构化节点

#definition[复合中点与梯形求积][
设 $f:[a,b] -> bb(R)$，$N >= 1$，置 $h=(b-a)/N$。$N$ 段复合中点与复合梯形公式分别为
$ M_N(f) = h sum_(j=0)^(N-1) f(a+(j+1/2)h), quad T_N(f) = h lr(1/2 f(a) + sum_(j=1)^(N-1) f(a+j h) + 1/2 f(b)) . $
对 $f in C^2[a,b]$，单区间校正梯形公式
$ Q_("CT")(f) = (b-a)/2 (f(a)+f(b)) - (b-a)^2/12 (f'(b)-f'(a)) $
对三次多项式精确；其误差可写为皮亚诺核 $K_("CT")(x)=((x-a)(x-b)+(b-a)^2/6)/2$ 与 $f''$ 的积分。更一般地，$[0,1]$ 上的插值型求积由节点 $xi_j$ 和权 $w_j = integral_0^1 L_j(t) dif t$ 给出，其中 $L_j$ 为 Lagrange 基；若它对所有次数不超过 $d$ 的多项式精确，则称其具有 $d$ 阶精确度。
]

#theorem[中点与梯形误差][
设 $M_2 = op("sup")_(x in [a,b]) abs(f''(x))$。则
$ abs(integral_a^b f(x) dif x - M_N(f)) <= M_2 (b-a)^3/(24 N^2), $
常数在 $f(x)=x^2$ 上取到。若 $gamma>0$ 且 $f'$ 在 $[a,b]$ 上满足 $gamma$-Hölder 条件 $abs(f'(t)-f'(s)) <= C abs(t-s)^gamma$，则单区间梯形误差不超过 $C(b-a)^(gamma+2)/(4(gamma+2))$；$N$ 段复合梯形的振荡型估计为
$ abs(integral_a^b f(x) dif x - T_N(f)) <= (b-a)^2/(8N) (M_1-m_1), $
其中 $m_1 <= f'(x) <= M_1$。在 $m_2 <= f''(x) <= M_2$ 而无需 $f''$ 连续时，
$ abs(integral_a^b f(x) dif x - Q_("CT")(f)) <= (b-a)^3/(36 sqrt(3)) (M_2-m_2), $
严格优于相应的 $1/48$ 系数。偶阶闭 Newton--Cotes 公式则有 Steffensen 型中值余项。
]

#proof[
中点估计把每个小区间上的积分与中点值之差用二阶 Taylor 余项控制并求和，$x^2$ 的情形说明常数不可改进。梯形估计来自一阶皮亚诺核；校正梯形只需考察核的变号区间并积分 $abs(K_("CT"))$，$sqrt(3)$ 正来自核的两个零点。复合 Newton--Cotes 的中值余项则由标准化区间上的核积分得到。
]

#definition[高斯型求积][
设 $mu$ 为区间 $I$ 上的有限正 Borel 测度，$pi_n$ 为关于 $mu$ 的 $n$ 次正交多项式。以 $pi_n$ 的零点 $x_i$ 为节点、以
$ w_i = integral_I L_i(x) dif mu(x), quad L_i(x)= product_(j != i) (x-x_j)/(x_i-x_j) $
为权的公式称为 $n$ 点高斯求积。Legendre 测度给出 Gauss--Legendre 公式；加入端点得到 Gauss--Lobatto 公式，固定一个端点得到 Gauss--Radau 公式；标准高斯测度与 Gamma 测度 $x^alpha e^(-x) dif x$（$alpha > -1$）分别给出 Gauss--Hermite 与广义 Gauss--Laguerre 公式。
]

#theorem[高斯求积的精确度与稳定性][
标准 $n$ 点高斯公式对次数不超过 $2n-1$ 的多项式精确，且所有 $w_i>0$；多项式 $pi_n^2$ 说明次数 $2n$ 的精确性一般不成立。对 $p+1$ 个节点，Gauss--Legendre 的精确度为 $2p+1$，Gauss--Lobatto 为 $2p-1$，Gauss--Radau 为 $2p$。Gauss--Lobatto--Legendre 节点是 $[-1,1]$ 上的全局 Fekete 点，且其 Lagrange 基满足 Fejér 界
$ sum_j L_j(t)^2 <= 1 quad (t in [-1,1]), $
等号仅在节点处成立；其 Lebesgue 常数由 $C(1+log p)$ 控制。若 $f$ 连续且 $e^(r x) f(x)$ 在 $[0,infinity)$ 上有界，$r>0$，则尺度化 Gauss--Laguerre 求积当 $n -> infinity$ 时收敛到 $integral_0^infinity f(x) dif x$。
]

#proof[
精确性由带余除法 $q=a pi_n+b$（$deg b<n$）及正交性得到，正权由 $L_i^2$ 的非负性得到。Fekete 性由 Fejér 和平方恒等式与 Vandermonde 行列式比较推出；Gauss--Laguerre 的收敛则先用多项式矩估计控制指数权，再作多项式逼近。
]

#definition[周期、圆盘与有理轮廓求积][
设 $p_0 in bb(R)^2$、$r>0$，记连续圆周平均与离散周期梯形平均为
$ A(f,p_0,r)=1/(2pi) integral_0^(2pi) f(p_0+r(cos theta, sin theta)) dif theta, quad A_n(f,p_0,r)=1/n sum_(k=0)^(n-1) f(p_0+r(cos theta_k, sin theta_k)), $
其中 $theta_k=2pi k/n$。两点圆外推为 $1/3 lr(4 A(f,p_0,R/2)-A(f,p_0,R))$，其离散版本以 $A_n$ 替代 $A$。端点奇异积分采用 Takahasi--Mori 双指数变换
$ psi(t)=tanh(pi/2 sinh t), quad x_(a,b)(t)=(a+b)/2+(b-a)/2 psi(t), quad w_(a,b)(t)=(b-a)/2 psi'(t). $
对于复平面加权弧或 Banach 代数中的元素 $a$，以单极点有理函数 $r(s)=C_0+sum_k w_k/(s-z_k)$ 逼近轮廓跳量，便得到 $sum_k w_k f(z_k)$ 及算子逼近 $sum_k w_k f(z_k)(z_k-a)^(-1)$。
]

#theorem[周期、圆盘与端点奇异求积][
周期梯形平均对所有次数小于 $n$ 的三角多项式精确；由 $2m$ 个等距节点构成的 Kress 对数权对所有次数不超过 $m$ 的三角多项式精确。设 $f in C^3$ 且 $n>=3$，则圆周平均的离散误差不超过 $M_3 abs(r)^3/3$，两点外推与完全离散外推分别不超过 $M_3 abs(R)^3/12$ 和 $M_3 abs(R)^3/4$；带次数 $d_w$ 的三角权时需 $n>d_w+2$，误差仍为 $O(abs(r)^3)$。双指数变换给出无需端点有界性的换元公式
$ integral_(bb(R)) f(x_(a,b)(t)) w_(a,b)(t) dif t = integral_a^b f(x) dif x, $
并对代数端点奇性给出双指数尾部与收敛性。
]

#proof[
圆周误差由三次 Taylor 余项沿圆积分并利用离散三角正交性得到；两圆外推消去二阶径向项，故常数由 $1/3$ 改善为 $1/12$。Kress 精确性只需核的对数 Fourier 矩；双指数误差则分为无限格点的混叠项与由 $delta(t) <= 2 exp(-pi abs(sinh t))$ 控制的截断尾部。
]

高频振荡积分可将两点 Hermite 插值乘以 $e^(i omega t)$ 后精确积分，所得 Hermite--Filon 公式对次数不超过 $2s+1$ 的多项式精确，误差受 $M(b-a)^(s+1) min((b-a)^(s+2), abs(omega)^(-s-2))$ 控制。Dunford 有理逼近的误差由内外轮廓上的一致逼近误差与轮廓长度控制；二维 Duffy 变换把角点奇性化为权因子 $sigma$，并与张量积求积的迭代精确性相容。交错点 Birkhoff--Rott 算子经离散 Fourier 对角化，其奇半角余切和在 $1<=k<M$ 时等于 $-i M$，在 $0$ 与 $M$ 处为零。
