== 伪黎曼几何：测地线、光类结构与曲率

设 $(M,g)$ 为光滑伪黎曼流形，$nabla$ 为其 Levi-Civita 联络。按 $g(v,v)$ 的正、负、零将切向量分为类空、类时与类光。曲线 $gamma$ 的张力场与双张力场为

$ tau(gamma) = nabla_(dot(gamma)) dot(gamma), quad tau_2(gamma) = nabla_(dot(gamma))^2 tau(gamma) - R(dot(gamma), tau(gamma)) dot(gamma). $

张力为零的曲线是测地线，双张力为零的曲线是双调和曲线；调和必双调和。测地线在坐标中满足

$ dot.double(u)^alpha + Gamma^alpha_(mu nu) dot(u)^mu dot(u)^nu = 0. $

其测地喷雾是切丛上的光滑向量场，积分曲线的投影给出测地线。初始条件具有局部存在唯一性；在无边 Hausdorff 流形上，度量完备当且仅当每个初始条件的极大测地线定义在整个实数轴上。沿测地线，$g(dot(gamma),dot(gamma))$ 恒定，故零初速度的测地线处处类光。

#definition[参数曲面的基本形式][
设 $x : bb(R) times bb(R) -> V$ 为光滑参数曲面，$B$ 为连续对称双线性型。记 $x_i = partial_i x$，并令

$ g_(i j) = B(x_i,x_j), quad h_(i j) = B(x_(i j),N), quad i,j=1,2, $

其中 $N$ 是满足 $B(N,N)=1$、$B(x_i,N)=0$ 的法向量。矩阵 $(g_(i j))$ 与 $(h_(i j))$ 分别称为第一、第二基本形式；在 $op("det")(g_(i j)) != 0$ 的正则点，它们给出形状算子的数据。
]

#theorem[Weingarten 方程与 Gauss 曲率][
设 $x$ 在一点为 $C^2$，$N$ 为可微的 $B$-单位法向量场且 $B(N,x_i)=0$。则

$ B(partial_i N,x_j) = -h_(i j), quad W g = -h. $

因此 $W = -h g^(-1)$。在正则点，Gauss 曲率与平均曲率由 $W$ 的行列式与迹给出；当 $B(N,N)=1$ 时，$K = op("det") W = op("det")(g^(-1)h)$，平均曲率满足相应的符号关系。
]

#proof[
由 $B(N,x_j)=0$ 对第 $i$ 个变量求导并利用 Schwarz 对称性，得 $B(partial_i N,x_j)+B(N,x_(i j))=0$，即得 Weingarten 方程。其余结论由矩阵求逆及二维行列式关系得到。
]

#definition[光类超平面与屏幕][
设 $(V,g)$ 为有限维非退化对称空间。余维一子空间 $H$ 若满足 $H^perp <= H$，称为光类超平面；此时 $H^perp$ 是一维全零子空间，$g|_H$ 退化。若子空间 $S$ 与 $H^perp$ 的交为零、二者张成 $H$，且 $S$ 非退化，则称 $S$ 为屏幕。对任意非零 $xi in H^perp$，存在唯一 $N$ 满足

$ g(xi,N)=1, quad g(N,N)=0, quad g(N,z)=0 quad (z in S). $

此 $N$ 张成一维横截零方向。
]

#theorem[横截分解与正惯性指数][
上述 $V$ 有分解为 $H$ 与横截方向的直和，且 $S$ 的正交补等于 $H^perp$ 与横截方向的直和。正惯性指数满足

$ op("sig")_+(g) = op("sig")_+(g|_S) + 1. $

因此任何非空光类超曲面所在的环境度量必为严格不定。
]

曲率张量 $R$ 缩并得到 Ricci 张量 $op("Ric")$、标量曲率 $S$ 及 Einstein 张量 $G$。对无挠且与 $g$ 相容的联络，有

#theorem[二次缩并 Bianchi 恒等式][
若 $nabla$ 无挠且与 $g$ 相容，则

$ 2 op("div")_g op("Ric") = d S, quad op("div")_g lr( op("Ric") - frac(1,2) S g ) = 0. $

若 $op("dim") M >= 3$ 且 $op("Ric") = f g$，则 $d f=0$；故连通流形上的 Ricci 比例系数为常数，并且 $nabla op("Ric")=0$。此结论对任意符号成立。
]

#proof[
将 Riemann 曲率的第二 Bianchi 恒等式缩并一次，利用无挠与度量相容性，左端化为二倍度量散度，右端为标量曲率的微分；再与 $g$ 缩并即得 Einstein 张量的无散性。
]

共形重标度 $tilde(g) = f g$ 在 $f$ 处处非零时保持非退化，其 Levi-Civita 联络与 $g$ 的联络相差一个由 $d op("log") f$ 决定的对称张量。若向量场 $X$ 满足

$ cal(L)_X g = 2 psi g, $

则称 $X$ 为共形 Killing 场，$psi$ 为共形因子；$psi$ 为常数时称为位似场。正维数时 $psi = frac(op("div") X, op("dim") M)$，故因子唯一；$X$ 为真共形 Killing 当且仅当 $psi$ 非常数。对 Levi-Civita 联络，Yano 公式为

$ (cal(L)_X nabla)(u,w) = d psi(u) w + d psi(w) u - g(u,w) op("grad") psi. $

它说明共形 Killing 场的连接变分由因子的微分完全决定。二阶共形 Killing 张量及其无迹、梯度型变体由对称化协变导数刻画。

曲率张量于开集消失时，由平行标架的积分可构造局部平坦坐标；Lorentz 情形得到局部 Minkowski 坐标。存在平行非零零一次形式时，度量局部呈 Brinkmann 形式；局部共形平坦性在共形重标度下不变。

#example[典型模型][
平直伪欧空间 $bb(R)^(s,r)$ 中每条直线都是全时测地线，度量完备且局部平坦；由 $chevron.l p,p chevron.r=c$ 定义的伪双曲二次曲面在等距变换下不变。Lorentz 空间 $E_1^(n+2)$ 中，与一个非零零向量 $x$ 正交的向量 $w$ 满足 $0 <= chevron.l w,w chevron.r$，且等号成立仅当 $w$ 与 $x$ 共线。Eddington–Finkelstein 度量为

$ dif s^2 = -f(t,r) (dif t)^2 + 2 kappa dif t dif r + r^2 lr( (dif theta)^2 + sin^2 theta (dif phi)^2 ), $

在 $r != 0$、$sin theta != 0$ 的正则区域具有号差 $(-,+,+,+)$；当 $a=0$ 且 $f=1-2m/r$ 时，Kerr 度量的入射坐标形式与它一致。
]
