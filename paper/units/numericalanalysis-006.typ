== 数值逼近中的插值、求积与样条

本节围绕区间上的函数逼近、求积与样条展开。先考察取值于实希尔伯特空间 $E$ 的函数。

#definition[区间二阶 Sobolev 空间与平滑样条][
设 $a<b$，$E$ 为实希尔伯特空间。二阶区间 Sobolev 空间 $H^2(a,b;E)$ 由初值 $u(a)$、$u'(a)$ 和弱二阶导数 $u'' in L^2((a,b);E)$ 描述，其范数为
$ norm(u)_(H^2)^2 = integral_a^b norm(u(t))^2 dif t + integral_a^b norm(u'(t))^2 dif t + norm(u'')_(L^2)^2. $
给定节点 $mu_i in [a,b]$、权重 $omega_i>0$、数据 $y_i in E$ 及 $alpha>0$，加权三次平滑样条的目标泛函为
$ J_alpha(s) = frac(sum_i omega_i norm(y_i - s(mu_i))^2, sum_i omega_i) + alpha norm(s'')_(L^2)^2. $
]

#theorem[平滑样条的极小元][
若节点中至少有两个不同点，则 $J_alpha$ 在 $H^2(a,b;E)$ 上有唯一极小元，并随 $E$ 的线性等距等变。若数据为仿射型 $y_i=c_0+mu_i c_1$，则 $s(t)=c_0+t c_1$ 是唯一极小元且 $J_alpha(s)=0$。
]
#proof[
将 $J_alpha$ 写成二次泛函，其一阶条件对应双线性型
$ B(s,v)= frac(sum_i omega_i s(mu_i) dot v(mu_i), sum_i omega_i) + alpha s'' dot v''. $
至少两个不同节点使点值控制与二阶导数项共同保证 $B$ 强制，故由 Lax–Milgram 定理得到唯一解，该解即极小元。仿射数据时取 $s(t)=c_0+t c_1$ 使两项均为零，由唯一性得最后断言。
]

一维求积的基本误差由 Peano 核给出。复合梯形规则以步长 $h$ 分割区间，其误差为二阶；二次函数说明该阶数不能改进。

#theorem[复合梯形求积误差][
设 $f in C^2([a,b])$，$M=op("max")_(x in [a,b]) abs(f''(x))$，$h=(b-a)/n$，并令
$ T_n(f)=h ( (f(a)+f(b))/2 + sum_(k=1)^(n-1) f(a+k h) ). $
则
$ abs(integral_a^b f(x) dif x - T_n(f)) <= frac((b-a)h^2,12) M. $
常数 $1/12$ 最优；$f(x)=x^2$ 在 $[0,1]$ 上取等号。
]
#proof[
在每个小区间上对 $f$ 作带积分余项的 Taylor 展开，得该区间误差为 $integral (x-u)(x-v) f''(x)/2 dif x$ 的绝对值不超过 $M(v-u)^3/12$；对 $n$ 个区间求和即可。二次函数的二阶导数恒定，余项同号，故等号成立。
]

圆周梯形规则
$ Q_N(f;c,R)=frac(R,N) sum_(j=0)^(N-1) e^(2 pi i j/N) f(c+R e^(2 pi i j/N)) $
对 Laurent 单项式 $(z-c)^k$ 精确当 $N divides k+1$，否则为零；这一别名行为在环域全纯函数上转化为几何收敛。反平方根则由 Laplace–Gaussian 表示
$ t^(-1/2) = 1/sqrt(pi) integral_(bb(R)) e^(x/2) e^(-e^x t) dif x $
与 sinc 离散化处理：
$ S_h(t)=frac(h,sqrt(pi)) sum_(m in bb(Z)) e^(m h/2) e^(-e^(m h) t). $
在 $[1,T]$ 上选取步长与截断指标可使相对误差不超过给定 $c_0$；矩阵版本 $S_h(W)$ 正定，并在谱落于 $[1,T]$ 时给出 $W^{-1/2}$ 的谱夹逼，从而预处理条件数不超过 $(1+c_0)^2/(1-c_0)^2$。条带全纯函数的无限梯形规则和无限 Sinc 离散误差由水平边界上的 $L^1$ 量控制并指数衰减；Stenger 有理逼近对 $x^beta$ 在 $[0,1]$ 上达到一致指数精度。

Chebyshev 插值与 Fourier 插值的收敛性取决于解析性。多元三角插值在 $N^d$ 网格上精确通过节点，并由 Poisson 别名公式把离散 Fourier 系数表为连续系数的平移和。

#theorem[解析插值的指数收敛][
设 $B=product_(r=1)^n [a_r,b_r]$。若 $f$ 在 $B$ 上连续且各坐标切片在包含相应区间的 Bernstein 椭圆内全纯，则张量 Chebyshev 插值在 $B$ 上一致指数收敛。若 $u$ 是 $2 pi$ 周期实解析函数，则 $N^d$ 网格上的三角插值一致指数收敛，误差由 $N$ 频率盒外 Fourier 系数的绝对和尾控制。
]
#proof[
围道积分对 Fourier 或 Chebyshev 系数给出 $rho^{-k}$ 估计，再对截断尾求和即可。
]

在一般节点插值中，两点 Hermite 插值在 $[0,h]$ 上以不超过 $2n-1$ 次的多项式匹配两端直到 $n-1$ 阶的导数，$n=2$ 时分片三次 Hermite 插值在均匀网格上全局 $C^1$。Thiele 连分式由逆差商递推生成，其 Wallis 分子分母满足
$ A_j(X)B_(j+1)(X)-A_(j+1)(X)B_j(X)=(-1)^(j+1) product_(k=0)^j (X-x_k). $
张量多线性插值在 $C^2$ 函数上具有 $O(N^{-2})$ 误差，并在所有张量网格节点上精确。$A_2$ Chebyshev 多项式由 Newton–Waring 恒等式与半群律刻画，其共轭切片的充满集是 Steiner 三尖瓣域。

Chebyshev–Lobatto 谱微分矩阵由 Lagrange 节点微分矩阵经区间伸缩得到，对次数不超过 $N$ 的多项式精确；边界修正三次 B 样条微分求积的配置矩阵严格对角占优，其逆的无穷范数不超过 $1/2$，一阶权重矩阵的无穷范数不超过 $5322/259$，且对三次多项式精确而四次不精确。平滑样条影响矩阵 $A(lambda)$ 满足
$ y^T A(lambda) y = norm(A(lambda)y)_2^2 + n lambda norm(S_lambda y)_(m,2)^2, $
由此得到特征值衰减、自由度迹界及 Utreras 方差界。

层级差分与组合技术把高维全网格和压缩为下闭指标集上的少量张量网格。

#theorem[稀疏网格组合恒等式][
对有限下闭指标集 $I subset.eq bb(N)^d$，定义
$ Delta_l P = sum_(z in \{0,1\}^d) (-1)^(sum_i z_i) P(l-z), $
越界项取 $0$。则稀疏网格和 $sum_(l in I) Delta_l P$ 等于组合技术加权和 $sum_(l in I) c_I(l) P(l)$，其中 $c_I(l)$ 为容斥组合系数。该恒等式对有限支撑的无限维多指标同样成立。
]

子周期三角多项式的 Videnskii 加权 Bernstein 不等式给出开区间上的尖锐导数界；向量值 Chebyshev 级数在 Bernstein 椭圆内绝对收敛，快照矩阵的奇异值按 $rho^{-k}$ 指数衰减，Chebyshev–Lobatto 插值误差为 $O(rho^{-r})$。Wilhelmsen 定理保证稠密序列中存在有限 Tchakaloff 集，Carathéodory–Tchakaloff 压缩给出不超过空间维数的正求积表示。

#theorem[Wendland 核的严格正定性][
对任意 $m in bb(N)$，核
$ K(x,y)=(1-norm(x-y))_+^(m+3)((m+3)norm(x-y)+1) $
在 $bb(R)^(2 m+1)$ 上严格正定。
]
#proof[
其径向 Fourier 变换非负、可积且不恒为零，故由 Bochner 定理的严格形式得证。
]
