#import "/paper/lib/preamble.typ": *
#let unit-label = "分析学"
#set document(title: "分析学（6/10）——Analysis", author: "Formal Papers")
#counter(page).update(1)
#block(height: 62%)[#align(center + horizon)[
  #text(size: 11pt, fill: luma(90))[#series]
  #v(1.2em)
  #text(size: 26pt, weight: "bold")[分析学（6/10）]
  #v(0.5em)
  #text(size: 13pt, fill: luma(80))[Analysis]
  #v(1.5em)
  #text(size: 9pt, fill: luma(110))[60 节]
]]
#pagebreak()
#outline(title: [目录], depth: 2, indent: 0em)
#pagebreak()
== 半经典正交多项式、Wilson 多项式与圆盘多项式

设 $s subset bb(R)$，$w : bb(R) -> bb(R)$ 为权函数，记 $h_n = integral_s P_n(x)^2 w(x) dif x$，并以 $p_1(n)$ 表示 $P_n$ 中 $X^(n-1)$ 的系数。权函数的外势为 $v(x) = -log w(x)$。若各单项式与权的乘积在 $s$ 上可积，且非零多项式的平方积分严格为正，则对单项式基施行 Gram-Schmidt 正交化即得到首一正交多项式组；同一 $s$ 与 $w$ 的首一正交多项式组唯一。

#definition[首一正交多项式组与 Pearson 方程][
若 $P_n$ 是首一 $n$ 次多项式，且对一切 $m, n$ 有
$ integral_s P_m(x) P_n(x) w(x) dif x = h_n delta_(m n), $
则称序列 $P_n$ 为 $s$ 上关于 $w$ 的首一正交多项式组。若 $sigma w$ 在每点 $x in s$ 可微且
$ (sigma w)'(x) = tau(x) w(x), $
则称 $w$ 在 $s$ 上满足系数为 $sigma, tau$ 的 Pearson 方程。
]

#theorem[三项递推与 Christoffel-Darboux 恒等式][
令 $alpha_n = h_n^(-1) integral_s x P_n(x)^2 w(x) dif x$，$beta_n = h_n / h_(n-1)$（$n >= 1$），并令 $beta_0 = 0$。则
$ x P_n(x) = P_(n+1)(x) + alpha_n P_n(x) + beta_n P_(n-1)(x), quad sum_(j=0)^(n-1) alpha_j = -p_1(n). $
再生核 $K_n(z, y) = sum_(j=0)^(n-1) P_j(z) P_j(y) / h_j$ 满足
$ (z - y) K_(n+1)(z, y) = frac(P_(n+1)(z) P_n(y) - P_n(z) P_(n+1)(y), h_n). $
]

#proof[将 $x P_n$ 按正交基展开，由它与次数低于 $n-1$ 的多项式正交得到三项递推，系数由内积算出；比较首一多项式的次首项系数即得望远镜式。把递推式乘以 $P_j(y)/h_j$ 后求和并裂项相消，即得核恒等式。]

半经典权函数的微分结构由阶梯算子刻画。设 $v'$ 为势的导数，$K(z, y)$ 为差商核，并设加权分部积分的边界项在区域 $D$ 上消失。令
$ A_n(z) = frac(integral_s K(z, y) P_n(y)^2 w(y) dif y, h_n), quad B_n(z) = frac(integral_s K(z, y) P_n(y) P_(n-1)(y) w(y) dif y, h_(n-1)). $

#theorem[阶梯算子方程与相容条件][
在上述假设下，对一切 $n$ 与 $z in D$ 有
$ P_n'(z) + B_n(z) P_n(z) = beta_n A_n(z) P_(n-1)(z), $
$ P_(n-1)'(z) - (B_n(z) + v'(z)) P_(n-1)(z) = -A_(n-1)(z) P_n(z), $
并且
$ B_(n+1)(z) + B_n(z) = (z - alpha_n) A_n(z) - v'(z), $
$ 1 + (z - alpha_n)(B_(n+1)(z) - B_n(z)) = beta_(n+1) A_(n+1)(z) - beta_n A_(n-1)(z). $
]

#proof[对 $P_n'(z)$ 与权函数的乘积作加权分部积分，把导数移到权上，再用差商核的定义与三项递推，即得升降两个阶梯算子方程；将递推代入后相加、相减，得到两条相容条件及其对 $n$ 求和的形式。]

#proposition[参数微分公式][
设权函数族 $w(t, x)$ 在 $t_0$ 处有关于参数的导数 $w'(x)$，并设矩的可积性与正定性在 $t_0$ 附近成立。则 $P_n$ 的各系数在 $t_0$ 可微，其导数多项式的次数小于 $n$，且
$ h_n'(t_0) = integral_s P_n(x; t_0)^2 w'(x) dif x, $
$ p_1(n)'(t_0) = -frac(integral_s P_n(x; t_0) P_(n-1)(x; t_0) w'(x) dif x, h_(n-1)(t_0)), $
$ alpha_n'(t_0) = p_1(n)'(t_0) - p_1(n+1)'(t_0). $
]

由平方范数的导数还可得 $beta_n$ 的对数导数等于 $h_n'/h_n$ 与 $h_(n-1)'/h_(n-1)$ 之差。将首一多项式除以 $sqrt(h_n)$ 即得首项系数为正的标准正交组；乘法算子在其下的矩阵 $X_P$ 对称三对角，次对角元严格为正，多项式的函数演算 $q(X_P)$ 与有限截断一致。若把测度改为 $w dif mu$，则由旧正交组到新正交组的连接矩阵 $R$ 上三角且对角元严格为正，逐元满足 Cholesky 恒等式；特别当 $w = s$ 为多项式时 $R^T R = s(X_P)$，且 $R$ 的带宽由 $s$ 的次数控制。当 $w = s^2$ 时相应的正交因子 $Q$ 满足 $Q R = s(X_P)$ 与 $Q^T Q = I$，在无原子情形下还有 $Q Q^T = I$。两种分解分别给出 Jacobi 矩阵的相似变换 $X_Q = R X_P R^(-1)$ 与 $X_Q = Q^T X_P Q$。

#theorem[Wilson 权与 Wilson 积分][
设 $a, b, c, d > 0$，权函数为
$ w(x; a, b, c, d) = frac(1, 2 pi) abs(frac(Gamma(a + i x) Gamma(b + i x) Gamma(c + i x) Gamma(d + i x), Gamma(2 i x)))^2. $
则 $w$ 在 $bb(R)$ 上非负、连续且为偶函数，在 $x != 0$ 处严格为正，相应的偶测度具有正的指数矩，并且
$ integral_0^infinity w(x; a, b, c, d) dif x = frac(Gamma(a + b) Gamma(a + c) Gamma(a + d) Gamma(b + c) Gamma(b + d) Gamma(c + d), Gamma(a + b + c + d)). $
]

#proof[利用 $1/Gamma(2 i x) = 2 i x / Gamma(1 + 2 i x)$ 消去原点处的表观奇性，再对 Gamma 函数的倒数沿竖直线应用 Stirling 型估计得到可积性与指数矩；积分值由竖直线积分与解析延拓算出。]

在变量 $Y = x^2$ 中，归一化 Wilson 多项式由终止的 $4 F_3(1)$ 级数给出，它们在 $(0, infinity)$ 上关于该权正交，平方范数有 Gamma 函数表示，并满足系数为参数有理函数的三项递推；参数平移 $a -> a + k$ 使权函数乘以 $product_(m < k) (x^2 + (a + m)^2)$。

圆盘多项式是这一框架在二维的情形。设 $-1 < gamma$，$dif mu_gamma(z) = (1 - norm(z)^2)^gamma dif x dif y$ 为开单位圆盘 $bb(D)$ 上的加权面积测度。

#theorem[圆盘多项式的正交性与完备性][
对一切双次数 $m, n, m', n'$ 有
$ integral_bb(D) cal(Z)_(m,n)^gamma(z) overline(cal(Z)_(m',n')^gamma(z)) dif mu_gamma(z) = delta_(m m') delta_(n n') frac(pi, gamma + m + n + 1) m! n! frac(((gamma + 1)_(m+n))^2, (gamma + 1)_m (gamma + 1)_n). $
进一步，正交化后的全体圆盘多项式构成 $L^2(bb(D), mu_gamma)$ 的完备标准正交基，而 $m + n <= d$ 的部分与混合单项式 $overline(z)^a z^b$（$a + b <= d$）张成同一空间。
]

#proof[在极坐标下，角向部分由 $e^(i (n - m) theta)$ 的正交性给出，径向部分化为 Jacobi 多项式的正交性；完备性则由混合单项式的稠密性与次数滤过的恒等推出。]

当 $m <= n$ 时，圆盘多项式有处处无奇点的 Jacobi 多项式表示，Wünsche 的归一化使其在单位圆周上取值为 $1$，并有终止的 $2 F_1$ 表示；$gamma = 0$ 时它退化为经典光学径向 Zernike 多项式。它还满足 Wirtinger 型的 Rodrigues 公式
$ cal(Z)_(m,n)^gamma(z) = (-1)^(m+n) (1 - norm(z)^2)^(-gamma) partial_z^m partial_(overline(z))^n (1 - norm(z)^2)^(gamma + m + n), $
以及抛物型缩放极限 $rho^(-(m+n)) cal(Z)_(m,n)^(rho^2)(z/rho) -> H_(m,n)(z)$，$rho -> infinity$，收敛在紧集上一致。径向多项式本身满足分解 $R_n^(abs(m))(X) = X^(abs(m)) P_n^(abs(m))(X^2)$、边界归一化 $R_n^(abs(m))(1) = 1$、Kintner 三项递推与 Chebyshev 第二类多项式的积分公式。

作为半经典情形的具体例子，区间 $(0,1)$ 上的权 $x^a (1-x)^b (t-x)^c$（$1 < t$，$a, b > -1$）给出标准正交多项式组及其 Jacobi 矩阵；由三个因子各自取舍得到的八个微分算子矩阵都只有两条非零对角线，并满足斜自伴的对偶关系，$c = 0$ 时它们退化为经典 Jacobi 多项式及其导数公式。在 $d$ 维单位球上，径向 Jacobi 型权 $(1 - norm(x)^2)^(mu - 1/2)$ 乘以归一化常数后成为概率测度（$mu > -1/2$）；恰为 $n$ 次的正交多项式空间的维数是 $binom(n + d - 1, n)$，次数不超过 $n$ 的多项式空间分解为各次正交空间的直和，其中每个多项式满足中心奇偶性 $p(-x) = (-1)^n p(x)$。

== 偏微分方程的先验估计与结构定理

设 $q$ 为复平面上有界可测的紧支集函数，记
$ T q (w) = integral_(bb(C)) q(z) / (w - z) dif z $
为平面 Cauchy 变换。若 $abs(q) <= M$ 且支集含于半径 $R$ 的闭圆盘，则 $norm(T q (w)) <= 3 R M$；$T q$ 在全平面上连续，在距离不超过 $R$ 的点对上是 $1/2$-Hölder 的，并且与复共轭相容。在一致的支集半径与 $L^infinity$ 界下，$L^1$ 收敛蕴含 $T q$ 的一致收敛。

#definition[弱 Vekua 方程][设 $Omega subset.eq bb(C)$ 为开集，$q$ 为有界可测函数。称连续函数 $H$ 在 $Omega$ 上满足弱 Vekua 方程，若 $overline(partial) H = q H$ 在分布意义下成立，其中 $overline(partial) = (partial_x + i partial_y) / 2$ 是对 $overline(z)$ 的导数。]

#theorem[Bers–Vekua 相似原理][设 $H$ 在 $Omega$ 上连续并满足弱 Vekua 方程，$q$ 有界可测且紧支集。则存在 $Omega$ 上的全纯函数 $Phi$，使得 $H = Phi exp(T q)$；特别地，$H$ 的零点恰为全纯函数 $Phi$ 的零点。若 $Omega$ 关于实轴对称，$H$ 与 $q$ 满足相应的共轭对称性，且 $H$ 在闭上半平面上属于 $C^1$，则 $H$ 可沿实轴作 Schwarz 反射。]

#proof[用 $exp(- T q)$ 乘 $H$ 即可消去非齐次项，所得函数在分布意义下满足 Cauchy–Riemann 方程，因而全纯；反射情形由 Cauchy 变换的共轭等变性与边界上的 $C^1$ 条件逐点验证得到。]

设 $V$ 为非平凡有限维实内积空间，记 $Delta^2 u = Delta(Delta u)$。四阶方向导数的 Fourier 符号是零次齐次函数 $xi mapsto product_(j=1)^4 chevron.l xi, v_j chevron.r / norm(xi)^4$，于是 Mihlin–Hörmander 乘子定理给出如下估计。

#theorem[双调和算子的四阶估计与预解式界][设 $1 < p < infinity$。存在常数 $C > 0$，使得每个 $u in W^{4,p}(V)$ 满足
$ norm(D^4 u)_(L^p(V)) <= C norm(Delta^2 u)_(L^p(V)), quad norm(u)_(W^{4,p}(V)) <= C (norm(u)_(L^p(V)) + norm(Delta^2 u)_(L^p(V))) $。
又存在与 $lambda$ 无关的常数 $C$，使当 $0 <= op("Re") lambda$、$lambda != 0$ 时，对 Schwartz 函数 $u$、$1 <= p <= infinity$ 与 $k <= 3$ 有
$ norm(lambda)^(1 - k/4) norm(D^k (Delta^2 + lambda)^(-1) u)_(L^p(V)) <= C norm(u)_(L^p(V)) $；
预解式延拓为 $L^p(V)$（$1 <= p < infinity$）与 $C_0(V)$ 上的有界算子，其算子范数不超过 $C norm(lambda)^(-1)$。]

#proof[在 Fourier 侧，$Delta^2 u$ 的变换乘以四阶导数符号即为 $D^4 u$ 的变换，而该符号满足 Mihlin–Hörmander 条件。预解式符号 $((2 pi norm(xi))^4 + lambda)^(-1)$ 在扇形条件下有缓增界，且由 $norm(a + lambda) >= (a + norm(lambda)) / sqrt(2)$ 得到关于 $lambda$ 的一致性。]

若再以满足 $norm(V)_infinity <= M$ 的有界可测势扰动，则在 $op("Re") lambda > 2 C M$ 的半平面内，$Delta^2 + V + lambda$ 在 $L^p$ 与 $W^{4,p}$ 上可逆，其逆由 Neumann 级数给出。在有界 Lipschitz 区域上，$W^{1,p}$ 存在有界延拓算子，迹算子与截断可交换，且 $W^{1,2}$ 中的弱收敛可提升为 $L^2$ 中的强收敛。

#proposition[坐标盒上的 Steklov 不等式][设 $Omega subset.eq Q = product_i (l_(0,i), l_(1,i))$，并记 $Lambda = sum_i (pi / (l_(1,i) - l_(0,i)))^2$。则对每个 $u in H^1_0(Omega)$ 有 $Lambda norm(u)^2_(L^2(Omega)) <= norm(nabla u)^2_(L^2(Omega))$；对 $f in W^{2,2}(Omega) inter H^1_0(Omega)$ 有 $Lambda norm(f)_(L^2(Omega)) <= norm(Delta_w f)_(L^2(Omega))$；在 Navier 边界条件下还有 $Lambda^2 norm(f)_(L^2(Omega)) <= norm(Delta_w^2 f)_(L^2(Omega))$。]

#proof[第一个不等式是盒上 Dirichlet Laplace 算子的主特征值下界，后两个由弱 Laplace 算子的对称分部积分公式逐阶迭代得到。]

光滑有界区域上的 Dirichlet Laplace 算子具有由 $H^1_0$ 中特征函数组成的完备正交基，其特征值非减、严格为正并趋于无穷；相应的 Parseval 恒等式给出 $norm(nabla u)^2_(L^2) = sum_k lambda_k chevron.l u, e_k chevron.r^2$，模态热半群满足 $norm(P_t f) <= exp(- t lambda_0) norm(f)$。球上的特征模由齐次调和多项式与 Bessel 函数给出。双调和型由弱二阶偏导数给出，其变分特征值由 Courant–Fischer 极小极大公式定义。De Giorgi 类在球上具有密度衰减与局部下界，并由此得到正性扩张；差商方法则给出内部的 $C^{k,alpha}$ 椭圆自举。非齐次 Dirichlet 热方程的弱解由谱 Galerkin 方法构造，唯一性由能量恒等式得到，且解在正时间上取值于 $W^{1,2}_0$ 并在该空间中连续；光滑截断把弱方程局部化到与球的交上。

#theorem[特征流与连续性方程的解][设 $I$ 为含 $0$ 的时间区间，$U$ 为开集，$xi$ 为速度场 $v$ 在 $I times U$ 上的特征流，并满足局部上闭链性质。则拉格朗日密度
$ q(t, x) = q_0 (xi t x 0) op("det") D_y (xi t y 0) $
是连续性方程 $partial_t q + op("div")(q v) = 0$ 的经典解，并且对可测集 $cal(X) subset.eq U$ 与可积权 $V$ 有
$ integral_(cal(X)) V(x) q(t, x) dif x = integral_(cal(X)) V(xi 0 y t) q_0 (y) dif y $。]

#proof[沿轨道对 Jacobi 行列式求导得到 Liouville 恒等式，它说明拉格朗日密度沿特征轨道守恒；再作特征变量替换即得积分恒等式。]

一维标量守恒律 $partial_t u + partial_x (f(u)) = 0$ 的经典解等价于拟线性输运方程的解，并沿特征线保持常值。间断的传播速度由 Rankine–Hugoniot 条件给出；当 $f$ 严格凸时，严格 Lax 激波恰好对应 $u_+ < u_-$。凸熵对沿光滑解守恒，Kružkov 族 $eta_k (v) = abs(v - k)$ 给出弱解的熵不等式，而对局部 Lipschitz 且真正非线性的通量，强初始迹定理给出弱解的几乎处处唯一性。Hopf–Lax 值函数在其可微点满足由 Legendre–Fenchel 变换给出的 Hamilton–Jacobi 次解不等式。线性对流的特征解给出精确的 $L^p$ 稳定性。

三维可压缩 Euler 方程的法向通量 Jacobi 矩阵具有显式表达式，其特征速度为 $u_n - c$、三重 $u_n$ 与 $u_n + c$，并在每个物理容许状态与单位法向下具有线性无关的特征向量基；空间时间 ALE Rusanov 数值通量相容且守恒。轴对称无散场可写成流函数与环向流的形式，其定常方程化为关于流函数的 Grad–Shafranov 型椭圆算子。守恒型对流项在无散时化为方向对流，它与粘性项一起给出线性化 Navier–Stokes 算子；该算子的谱关于复共轭对称，正规模的增长由 $op("Re") lambda$ 的符号决定。弹性碰撞不变量在速度维数 $d >= 2$ 时恰为质量、动量与能量二次型张成的 $d + 2$ 维空间。

#example[Akhmediev 呼吸子][取 $0 < phi < pi/2$，令 $k = 2 cos phi$、$sigma = 2 sin(2 phi)$，并设
$ u(t, x) = exp(2 i t) (cos(2 phi) cosh(sigma t) + i sin(2 phi) sinh(sigma t) + sin phi cos(k x)) / (cosh(sigma t) - sin phi cos(k x)) $。
则 $u$ 是聚焦三次非线性 Schrödinger 方程 $i partial_t u + partial_x^2 u + 2 abs(u)^2 u = 0$ 的整体经典解，关于 $x$ 以 $pi / cos phi$ 为周期，并在 $t -> infinity$ 时指数收敛到相移后的 Stokes 波 $exp(2 i t + 2 i phi)$。]

该呼吸子由单位背景上的一次 Zakharov–Shabat Darboux 变换生成，其空间 Fourier 级数在全直线上一致收敛。

== 抛物型、椭圆型与双曲型方程的若干分析工具

设 $E$ 为 $n$ 维实内积空间，赋以典范的 Lebesgue 测度。本节汇集热流、半空间椭圆问题、色散方程与若干非线性方程的分析工具。

#definition[高斯转移期望与球平均][
对 $T>0$ 与可积函数 $g: bb(R) -> bb(R)$，当 $t<T$ 时令
$ u(t,x) = integral_(bb(R)) g(z) p_(T-t)(x,z) dif z, quad p_v(x,z) = (2 pi v)^(-1/2) exp(-(z-x)^2/(2v)). $
对 $tau>0$ 与 $phi: E -> bb(R)$，球平均定义为 $A_tau phi(x) = (tau^n omega_n)^(-1) integral_(B(x,tau)) phi(y) dif y$，其中 $omega_n$ 为单位球体积。
]

#theorem[后向热方程][
设 $0<T$ 且 $g in L^1(cal(N)(0,T))$。则 $u$ 在 $(0,T) times bb(R)$ 上联合连续，关于 $t$ 一阶、关于 $x$ 二阶连续可微，并满足
$ partial_t u + frac(1,2) partial_(x x) u = 0. $
若 $g>0$，则 $u>0$；常值初值给出常值解，指数初值 $g(z)=exp(c z)$ 给出 $exp(c x + c^2 (T-t)/2)$。
]
#proof[
在任意紧盒上用带权核 $(1+abs(z-x)^4) p_(T-t)(x,z)$ 的一致控制，使被积函数及其导数可积，逐次在积分号下求导；再由控制收敛得到联合连续性。
]

#theorem[热流的稳定化][
设 $phi$ 可测且 $abs(phi)<=M$，记柯西热势为 $H_t phi(x) = integral_E phi(y) p_t(x-y) dif y$。则存在只依赖于 $E$ 的常数 $c$ 使 $abs(H_t phi(x)-H_t phi(0)) <= c M norm(x)/sqrt(t)$。若 $H_t phi(0) -> c_0$，则对每个 $x$ 有 $H_t phi(x) -> c_0$；零极限情形下相应的一致稳定化也成立。
]
#proof[
热势可经 Fubini 定理写成球平均关于半径的加权积分，差值估计由核的尺度不变性给出；逐点稳定化随即由原点处的极限推出，一致情形再用径向振荡不等式。
]

球平均对平移、取负与加常数具有协变性，并且是逐点 $L^infinity$ 压缩；连续函数的球平均在半径趋于零时收敛到函数值。对径向数据 $phi(y)=phi_0(norm(y))$，$H(tau)=A_tau phi(0)$ 满足 $H'(tau)=-(n/tau)H(tau)+(n/tau)phi_0(tau)$，反之可由 $H$ 重构 $phi_0$。

#lemma[半球上的 Green 恒等式与内部梯度估计][
设 $n>=2$，$nu$ 为单位向量，$B_R^+ = lr(\{ x in E | norm(x)<R and chevron.l x, nu chevron.r > 0 \})$。若 $u$ 在闭半空间上属于 $C^2$、$v$ 属于 $C^1$，则
$ integral_(B_R^+) lr((v Delta u + chevron.l nabla v, nabla u chevron.r)) dif x = integral_(partial B_R^+) v partial_nu u dif sigma, $
其中边界积分分为半球面与平盘两部分。又若 $u$ 在闭球上调和且 $abs(u)<=M$，则 $norm(D u(z_0)) <= C_n M/r$；对非负调和函数有相应改进。
]
#proof[
先由 $C^1$ 半空间延拓与径向截断得到半球上的散度定理，再取向量场 $v nabla u$；梯度估计由同心球上的平均值表示得到。
]

#theorem[半空间上的整体 Schauder 估计][
对 $0<alpha<1$，存在只依赖于 $m$ 与 $alpha$ 的常数 $C$，使上半空间上满足 $Delta u = f$ 且在边界超平面上为零的函数满足 $norm(u)_(C^(2,alpha)) <= C norm(f)_(C^(0,alpha))$；把 $Delta$ 换成常系数椭圆算子时结论相同。
]
#proof[
先由奇延拓与 $W^(2,2)$ 估计得到二阶导数的平均振荡衰减，再作 Campanato 迭代并用其 Hölder 刻画；常系数情形先作保持半空间的线性变换化为 Laplace 算子。边界数据则由连续迹、法向剖面与边界磨光提升到 $C^(2,alpha)$。
]

椭圆一侧的其余工具如下。弱调和的 $L^p$ 函数在 $1<p<infinity$ 时必为零；Helmholtz 方程 $(Delta+lambda)u=0$ 的 $C^2$ 解实解析，因而在预连通区域上唯一延拓，经维数提升与 Weyl 引理，结论对弱解及 Robin 边界 Cauchy 问题同样成立。球壳是光滑域并给出分离的 $C^(k,gamma)$ 边界分解。对跨分片 $C^(1,gamma)$ 界面的强 Legendre 椭圆散度型方程组，弱解具有分片 $C^(1,gamma')$ 正则性；换成秩一 Legendre–Hadamard 条件时结论在 $n=N=2$ 时失效。

#proposition[分数阶热主算子][
设 $0<s<1$。对缓慢增长的时空函数 $u$，
$ (partial_t - Delta)^s u(x,t) = c_(n,s) integral_(tau<t) integral_E lr((u(x,t)-u(y,tau))) K_s(t-tau,x-y) dif y dif tau, $
其中 $K_s(delta,z) = exp(-norm(z)^2/(4 delta)) delta^(-n/2-1-s)$，$c_(n,s) = ((4 pi)^(n/2) abs(Gamma(-s)))^(-1)$。该算子对平移、线性等距与抛物伸缩按 $2s$ 阶协变；若 $u$ 在过去达到整体最大值，则算子值非负，算子值为零时 $u$ 在过去为常数。若 $u$ 与其算子值均整体有界，则 $u$ 关于空间变量整体 $C^s$。
]
#proof[
核是热核与幂权的时间从属；主值收敛由局部抛物 Hölder 条件保证，最大值原理由被积函数的符号得到，Hölder 估计则由核的尺度结构给出。
]

流体部分给出无坐标的散度与对流算子。弱无散向量场与紧支光滑标量函数的梯度在 $L^2$ 中正交，对流三线性型关于后两个变量反对称，故自平流项消失；Serrin–Leray 相对能量的 Grönwall 估计给出弱解对强解的稳定性。线性化对流的散度在两者均无散时化为交叉梯度收缩的二倍，从而得到压力–Poisson 恒等式；三维齐次 Sobolev 空间 $dot(H)^1$ 嵌入 $L^6$ 并满足 Gagliardo–Nirenberg–Sobolev 不等式。

色散部分中，自由 Klein–Gordon 方程在频率空间分解为相位传播子 $exp(i t sqrt(m^2-Delta))$，构成 $L^2$ 上的强连续酉群；当 $omega_m^2 cal(F)u in L^2$ 时，其二阶时间导数在缓增分布意义下满足 $partial_t^2 u - Delta u + m^2 u = 0$。对对称双曲组 $A_0 partial_t U + A_1 partial_(x_1) U + B U = 0$，色散多项式是半空间常微分方程组矩阵的特征多项式，Hersh 根计数引理刻画有界模的指数衰减，Lopatinski 矩阵由替换第零行得到。

Hirota 双线性算子 $D_s^m D_t^n \{f dot g\}$ 由交错求和给出，满足分次交换对称性，奇数阶自双线性项消失，并可表示为 $f(s+y,t+z)g(s-y,t-z)$ 在原点的导数。取 $kappa = -2 partial_s^2 log F$，双线性方程 $(D_s^4 - D_s D_t)\{F dot F\}=0$ 推出 KdV 方程 $kappa_t - kappa_(s s s) + 6 kappa kappa_s = 0$，而 $tau = 1 + exp(k s + k^3 t + delta)$ 给出单孤子解。

约束非局部动力学 Hamilton–Jacobi 方程的粘性解由速度跳跃轨线上的作用量极小值给出，并在连续且二次有界的初值下唯一；零函数只满足次解条件，说明驻点极小约束不可去除。一维标量守恒律 $partial_t u + partial_x f(u)=0$ 在局部 Lipschitz 通量与有界初值下存在整体边界 Kružkov 熵解，并经变量加倍技巧得到几乎处处唯一性。混合型 Gellerstedt 算子 $-y^(m_1)u_(x x) - x^(m_2)u_(y y)$ 在非齐次伸缩下协变，并在 Jordan 域上满足 Pohožaev 恒等式。

== 非局部算子、抛物正则性与周期分析

设 $(X, mu)$ 为测度空间。对称非负的跳跃核给出逐点非局部算子与相应的 Dirichlet 型；分数阶 Laplace 算子的 Fourier 符号 $sigma_s(xi) = (2 pi norm(xi))^(2 s)$ 与正则化核 $(norm(x - y)^2 + epsilon^2)^(-s)$ 是其典型例子。

#definition[非局部算子与能量][
设 $K : X times X -> bb(R)$ 满足 $K(x, y) = K(y, x)$ 且 $K(x, y) >= 0$。置
$ (L_(mu, K) u)(x) = integral_X (u(x) - u(y)) K(x, y) dif mu(y) $，
$ cal(E)(u, v) = 1/2 integral_(X times X) (u(x) - u(y))(v(x) - v(y)) K(x, y) dif (mu times mu)(x, y) $。
]

#theorem[非局部 Green 公式与极大值原理][
设 $mu$ 为 sigma-有限测度，且有关被积函数可积。则
$ integral_X (L_(mu, K) u)(x) v(x) dif mu(x) = cal(E)(u, v) $，
且 $cal(E)(u, v)^2 <= cal(E)(u, u) cal(E)(v, v)$。若 $T : bb(R) -> bb(R)$ 为 $1$-Lipschitz 映射，则 $cal(E)(T compose u, T compose u) <= cal(E)(u, u)$。若 $u(y) <= u(x_0)$ 几乎处处成立，则 $(L_(mu, K) u)(x_0) >= 0$；若此外 $(L_(mu, K) u)(x_0) <= 0$ 且 $K(x_0, y) > 0$ 几乎处处成立，则 $u = u(x_0)$ 几乎处处。
]

#proof[交换积分变量并利用 $K$ 的对称性即得 Green 公式；Cauchy–Schwarz 不等式与压缩性分别来自平方可积性与逐对比较；极大值处的符号条件与强极大值原理只需在 $x_0$ 处考察差值 $u(x_0) - u(y)$ 的符号。]

在取值为实内积空间的反对称两点核 $alpha(x, y) = -alpha(y, x)$ 的框架下，非局部散度 $cal(D)_mu f$ 与非局部梯度 $cal(D)^*_alpha u$ 互为伴随，并成立全局与限制在子区域上的散度定理、Green 恒等式以及与 Dirichlet 型的桥接恒等式；可积的两点密度满足平衡律，当且仅当它同时具有反对称性、无自相互作用与作用—反作用性质。

一维 Maxwell–Boltzmann 势密度为 $U(r) = (r - 1) e^r + 1$，它任意阶光滑且在 $(-infinity, 0]$ 上严格递减。令 $V_+(z) = integral_0^z sqrt(2 U(r)) dif r$，$V_-$ 为负半轴上相应的分支，$V$ 为二者拼接的整体势。

#theorem[Bogomol'nyi 不等式与指数密度界][
设 $phi : bb(R) -> bb(R)$ 为 $C^1$ 势，在 $plus.minus infinity$ 处趋于零，且 $(phi')^2$ 与 $U(phi)$ 可积。则对每个 $x in bb(R)$ 有 $V(phi(x)) <= cal(E)(phi)$，其中
$ cal(E)(phi) = 1/2 integral_bb(R) (phi'(x))^2 dif x + integral_bb(R) U(phi(x)) dif x $，
其加强形式把右端的系数改进为 $2$。若 $cal(E)(phi) <= H_0$，则 $exp(V_-^(-1)(H_0)) <= e^(phi(x)) <= exp(V_+^(-1)(H_0))$；并且当 $h -> 0^+$ 时 $exp(V_+^(-1)(h)) / exp(V_-^(-1)(h)) = 1 + 2 sqrt(2 h) + O(h)$。
]

Krylov 抛物 Hölder 空间按抛物伸缩 $(x, t) -> (r x, r^2 t)$ 标度，实数阶 $alpha > 0$ 对应空间 Hölder 指数 $2 alpha$，局部版本要求每点附近存在向后的抛物柱。

#theorem[抛物 Hölder 空间的基本性质][
抛物 Hölder 正则性蕴含函数在相应柱体上关于 $(x, t)$ 联合连续；开集上的 $C^infinity$ 函数局部地属于任意正阶的抛物 Hölder 空间，在有限维空间的有界柱体上，各阶导数有界的整体光滑函数亦然。该性质在空间—时间平移、空间线性等距与抛物伸缩下不变，并在空间开集上对加法封闭。阶的尖锐性由 $(x, t) |-> abs(t)^(1/2)$ 说明：它在单位抛物柱上属于 $1/2$ 阶而不属于 $1$ 阶。
]

在周期环面 $bb(T)^d = (bb(R) / 2 pi bb(Z))^d$ 上，光滑函数提升为 $bb(R)^d$ 上的周期函数，$C^m$ 与 $C^(m, alpha)$ 范数由各阶导数的上确界范数与 Hölder 半范数给出，并配有双线性 Leibniz 估计与稳定相积分估计。

#theorem[周期反散度算子的 Schauder 估计与稳定相估计][
设 $cal(G) b = nabla Delta^(-1) b$ 为标量反散度算子，$cal(R)$ 为三维环面上的对称无迹矩阵反散度算子。则 $op("div") cal(G) b = b - overline(b)$，$cal(R) v$ 的逐行散度恢复 $v - overline(v)$，且二者满足 $C^(0, alpha)$ 型的全局周期 Schauder 估计，周期 Poisson 逆算子满足 $C^(m + 2, alpha)$ 型估计。对振幅 $c$ 与非零频率 $k$ 的振荡项 $c(x) e^(i lambda chevron.l k, x chevron.r)$，反散度算子作用后的 $C^(0, alpha)$ 范数满足关于 $lambda$ 与 $norm(k)$ 尖锐的稳定相估计，其常数与 $k$ 和 $lambda$ 无关。
]

其余几类方程各有相应的工具。Monge–Ampère 方程 $det D^2 u = f$ 的粘性次解对逐点取上确界封闭、上解对逐点取下确界封闭，解集在仿射扰动、平移、线性等距、正伸缩与空间膨胀下不变，二次抛物面与径向碗给出显式模型与球上 Dirichlet 问题的唯一性。一维等温移位 Maxwell 分布的各阶矩有显式表达，其在质量与动量碰撞不变量子空间上的正交投影保持质量与动量且幂等；对满足 Carathéodory 条件与次临界增长的非线性，Nemytskii 势在由紧嵌入诱导时是 $C^1$ 的，并在 Ambrosetti–Rabinowitz 条件下满足山路定理；Nehari 流形上的极小化子给出半线性椭圆方程的非负非零弱解。散度型椭圆方程在可测对称一致椭圆系数下具有 Meyers 型 $L^p$ 梯度正则性；零迹 Sobolev 函数在任意有界开集上满足分部积分与 Poincaré 不等式，由此得到扩散、对流与反应项的强制性估计及严格耗散情形下稳态问题的唯一性。对带常系数正扩散与有界时变漂移的线性抛物不等式，开且预连通的区域上非负上解满足强正性原理，扩散消失时结论失效；平面常漂移椭圆方程的解在内部圆盘与半圆盘上有一致梯度界，在斜导数条件间断的角点处有 $O(r^(-3))$ 界与由斜率决定的角点展开。Newton 核 $norm(x)^(2-d)$ 的全纯延拓给出 Cauchy 导数估计与多变量 Taylor 展开的绝对收敛；分数阶热算子可表示为向后热半群的 Marchaud 尾算子并与之精确交换，其有界解具有一致的时间 Hölder 模与联合一致连续性。周期 $k$-广义 Korteweg–de Vries 方程在 $s >= 1/2 - 1/k$ 时有无条件局部适定性；无粘 Burgers 方程的预破裂经典解由特征线给出，梯度在破裂时刻发散，盒型初值的稀疏波—激波解满足精确的 Rankine–Hugoniot 关系、Lax 熵条件与质量守恒；周期盒上的散度定理、Green 恒等式与涡量—拟涡能恒等式则给出相应的能量恒等式与对流项的斜对称性。

== 椭圆与抛物方程的若干专题

设 $E$ 为 $n$ 维实内积空间，$omega_n$ 为单位球面的面积。对可积函数 $u$、球心 $x_0$ 与半径 $r$，令
$ cal(A)_u (x_0, r) = frac(1, omega_n) integral_(norm(theta) = 1) u(x_0 + r theta) dif sigma(theta) $
并称之为归一化球面平均。球坐标公式把开球与半开环域上的积分化为关于 $r$ 的区间积分，并允许在球面积分号下求导；特别地，调和函数在正半径处的球面平均等于它在球心处的值，而 $n = 0$ 时球面为空，一切球面平均恒为零。

#theorem[径向 Laplace 恒等式][设 $n > 0$，$u$ 在去心球 $lr(\{ x | 0 < norm(x - x_0) < R_0 \})$ 上为 $C^2$ 函数。则对 $0 < r < R_0$，
$ frac(dif, dif r) lr(( r^(n-1) frac(dif, dif r) cal(A)_u (x_0, r) )) = r^(n-1) cal(A)_(Delta u) (x_0, r) $，
在 $[r_0, r] subset (0, R_0)$ 上积分即得环域上的 Green 通量恒等式。]

#proof[把 Laplace 算子写成极坐标形式并对 $r$ 求导，再对去心环域使用散度定理；两个球面上的法向通量之差给出积分形式。]

平面情形另有 Pohozaev 型恒等式。以 $z_0$ 为心、$0 <= a <= b$ 的闭环域记为 $A$，$lr(chevron.l z - z_0, nabla u chevron.r)$ 为中心径向导数，$I(u, v, r, theta)$ 为半径 $r$ 的圆周上的双线性 Pohozaev 边界被积函数，它关于 $u, v$ 对称。

#theorem[环域上的 Pohozaev 恒等式][设 $u, v$ 在 $A$ 的邻域上为 $C^2$ 函数。则
$ integral_A lr(( Delta u dot lr(chevron.l z - z_0, nabla v chevron.r) + Delta v dot lr(chevron.l z - z_0, nabla u chevron.r) )) dif z = integral_(-pi)^pi I(u, v, b, theta) dif theta - integral_(-pi)^pi I(u, v, a, theta) dif theta $。]

#proof[对向量场 $lr(chevron.l z - z_0, nabla v chevron.r) nabla u + lr(chevron.l z - z_0, nabla u chevron.r) nabla v$ 在环域上用散度定理，并把边界积分按极角参数化。]

取 $u = v$ 得对角形式；把 $v$ 取为指数函数并分部积分，可得 $integral_A e^u lr(chevron.l z - z_0, nabla u chevron.r) dif z = -2 integral_A e^u dif z$ 加上内外圆周上的边界项。同一批平面恒等式还给出单位圆盘上 Green 势的一致振荡估计，以及调和函数内部振幅不超过边界振幅的结论。

高阶椭圆算子的基本解可由递推构造。

#theorem[多调和基本解][对任意 $d >= 1$ 与 $k >= 1$，存在归一化的基本解 $cal(G)_k^d (x, x')$，它在 $x != x'$ 处实解析、局部可积，满足递推 $-Delta_x cal(G)_(k+1)^d = cal(G)_k^d$ 以及去心空间上的 $k$ 重调和性；并且对任意紧支 $C^(2k)$ 函数 $phi$，
$ integral (-1)^k (Delta^k phi)(x) cal(G)_k^d (x, x') dif x = phi(x') $，
即分布意义下 $(-Delta)^k cal(G)_k^d (dot, x') = delta_(x')$。当 $d$ 为偶数且 $2 k >= d$ 时核函数为对数型，并带有由调和数给出的常数偏移，其余情形为幂型。]

#proof[对 $k$ 归纳：每一步用截断球上的 Green 公式与局部可积性消去奇点附近的边界项，递推关系把 $k$ 阶核化归为 $k - 1$ 阶核，分布恒等式则由反复分部积分得到。]

在单位球上，高阶多调和 Green 恒等式、Dirichlet 正交性与勾股型恒等式给出变分极小性：与 Dirichlet 边值相同的函数中，多调和延拓使高阶能量最小，且等号成立当且仅当两者在闭单位球上处处相同。配套的射线型 Euler 齐次函数定理与径向函数乘积的 Laplace 公式，使这类计算化为常微分运算。

下面转向抛物方程。设 $Omega subset E$ 为有界开集，$P : W_0^(1,2)(Omega) -> L^2(Omega)$ 为对称连续线性算子，并满足相对型界
$ abs(lr(chevron.l P w, w chevron.r)) <= theta norm(nabla w)^2 + C_0 norm(w)^2 ，quad theta < 1 $。
变分弱解是指 $u$ 在 $L^2(Omega)$ 中连续、$u(0) = u_0$，且对几乎处处的 $t$ 与任意 $w in W_0^(1,2)(Omega)$ 有
$ lr(chevron.l u'(t), w chevron.r) + lr(chevron.l nabla u(t), nabla w chevron.r) = lr(chevron.l P u(t), w chevron.r) $。

#theorem[扰动 Dirichlet 热方程的适定性][在上述假设下，初值问题 $partial_t u - Delta u = P u$、$u(0) = u_0 in L^2(Omega)$ 存在唯一的全局变分弱解。它在 $t > 0$ 时瞬时光滑化为 $C^1((0, infinity); W_0^(1,2)(Omega))$ 中的轨道，满足逐点弱方程以及能量与梯度衰减界；同初值的两个解在 $[0, T]$ 上处处相同，而若 $u(T) = 0$，则 $u$ 在整个 $[0, T]$ 上恒为零。]

#proof[相对型界使双线性形式强制且有界，故 $-Delta - P$ 具有离散谱分解；解由特征展开给出，指数因子 $e^(-2 lambda t)$ 的多项式加权估计保证对 $t > 0$ 的各阶收敛，后向唯一性则直接从谱展开读出。]

最直接的例子是开盒 $product_i (a_i, b_i)$，其上 $-Delta$ 的 Dirichlet 谱恰为 $sum_i (k_i pi / (b_i - a_i))^2$（$k_i >= 1$），归一化的正弦乘积给出 $L^2$ 标准正交特征函数系。在全空间上，对有界连续势 $V >= 0$，方程 $partial_t u - Delta_w u + V u = 0$ 有唯一的古典 $L^2$ 解，满足能量耗散
$ frac(dif, dif t) norm(u(t))^2 = -2 lr(( norm(nabla u(t))^2 + lr(chevron.l V u(t), u(t) chevron.r) )) $
以及加权衰减 $(1 + t) norm(u(t))^2 <= norm(u_0)^2 + integral_0^t norm(u(s))^2 dif s$。

最后考虑周期区域上的不可压流。设 $L > 0$，$d >= 2$，$Omega_L = [0, L]^d$。记 $H$ 为零均值且无散的周期向量场构成的 $L^2$ 空间，$V$ 为其中属于 $H^1_"per"$ 的场并赋齐次梯度范数，Poincaré 不等式给出 $(2 pi / L)^2 norm(u)_H^2 <= norm(u)_V^2$。

#theorem[周期 Stokes 特征基][对每个 $d >= 2$ 与 $L > 0$，$H$ 存在按频率排序的标准正交基 $(w_n)$，其特征值为 $lambda_n = abs(2 pi k_n / L)^2$，随 $n$ 单调不减并趋于无穷；$lambda_n^(-1/2) w_n$ 构成 $V$ 的标准正交基，因而 $H$ 与 $V$ 均可分。有限维 Galerkin 投影 $P_m$ 在 $V$ 中强收敛于恒等算子。]

#proof[在 Fourier 坐标中逐频率选取无散方向，并按首个非零分量为正的波矢排序；标准正交性来自 Parseval 恒等式，Poincaré 不等式把梯度范数与频率联系起来。]

#lemma[对流三线性型][设 $d <= 3$，$b(u, v, w) = sum_(i, j) integral_(Omega_L) u_i (partial_i v_j) w_j dif x$。则 $b(u, v, w) + b(u, w, v) = 0$，特别地 $b(u, v, v) = 0$；并且
$ abs(b(u, v, w))^4 <= C norm(u)_H norm(u)_V^3 norm(v)_V^4 norm(w)_H norm(w)_V^3 $。
二维时有更精细的界 $abs(b(u, v, w)) <= C_2 norm(u)_H^(1/2) norm(u)_V^(1/2) norm(v)_V norm(w)_H^(1/2) norm(w)_V^(1/2)$，而对每个特征模 $w_n$ 有 $b(w_n, w_n, w) = 0$。]

#proof[反对称性由无散条件与分部积分给出；Ladyzhenskaya 型估计把低维 Sobolev 嵌入与 Hölder 不等式结合。]

其余专题沿同一思路展开：浅水方程的守恒通量 Jacobi 矩阵与原始拟线性 Jacobi 矩阵相似，特征速度为 $u plus.minus sqrt(g h)$；标量守恒律中严格凹或严格凸的通量是真正非线性的，边界 Kružkov 熵解蕴含分布弱解；动理学部分给出四声子共振流形的能量守恒与一维声子自由输运的色散衰减。此外还有秩一速度转向算子的零空间与加权伪逆，薄壳线性应变算子的强制性，三维 Piola 恒等式，以及概率单纯形上的粘性解。

== 环面热核、格林函数与若干偏微分方程模型

设 $bb(T)^n = bb(R)^n / bb(Z)^n$ 为单位平坦环面。欧氏热核 $H_t$ 关于格点 $bb(Z)^n$ 周期化，得到环面热核
$ p_t(z) = sum_(m in bb(Z)^n) H_t(tilde(z) + m) , $
其中 $tilde(z) in [0,1)^n$ 是 $z$ 的代表元；其空间梯度 $nabla p_t$ 由逐项求导得到。

#definition[均值零格林核][
$ G_n(z) = integral_0^infinity (p_t(z) - 1) dif t , quad nabla G_n(z) = integral_0^infinity nabla p_t(z) dif t . $
]

被积函数在 $(0, infinity) times bb(T)^n$ 上联合可积，故 $G_n$ 与 $nabla G_n$ 均属于 $L^1(bb(T)^n)$，分别满足 $G_n(-z) = G_n(z)$ 与 $nabla G_n(-z) = - nabla G_n(z)$，并在远离原点的集合上一致有界。

#theorem[环面上的表示公式][
设 $u in C^infinity(bb(T)^n)$，$F = - Delta u$。则对每个 $z in bb(T)^n$，
$ u(z) - integral_(bb(T)^n) u = integral_(bb(T)^n) G_n(z - y) F(y) dif y , quad nabla u(z) = integral_(bb(T)^n) F(y) nabla G_n(z - y) dif y . $
]

#proof[
热半群作用于 $u$ 时满足 $frac(d, dif t) integral p_t(z - y) u(y) dif y = - integral p_t(z - y) F(y) dif y$。对 $t in (0, infinity)$ 积分，左端给出 $u(z) - integral u$，右端给出与 $G_n$ 的卷积；梯度公式同理由 $nabla p_t$ 的相应恒等式得到。
]

Poisson 求和给出 $p_t$ 的 Fourier 展开
$ p_t(z) = sum_(k in bb(Z)^n) e^(-4 pi^2 t norm(k)^2) e^(2 pi i lr(chevron.l k, z chevron.r)) , $
该级数在 $C(bb(T)^n)$ 中一致收敛。当 $t -> infinity$ 时 $p_t$ 一致指数趋于 $1$，且始终有 $integral abs(p_t - 1) <= 2$。一维情形下，$p_t$ 具有实余弦展开与 Jacobi 三重乘积分解，并在 $[0, 1/2]$ 上严格递减；经 $2 pi$ 周期重标度后，相应的 Gauss 格点和在 $[0, pi]$ 上严格递减，而在整个周期 $(0, 2 pi)$ 上不再单调。

一维粘性 Burgers 方程 $partial_t u - nu partial_(x x) u + u partial_x u = 0$（$nu > 0$）经 Cole–Hopf 变换 $u = - 2 nu partial_x phi / phi$ 化为热方程 $partial_t phi = nu partial_(x x) phi$：其残差可逐点分解为 $phi$ 的热方程残差及其空间导数。Dirichlet 正弦基 $phi_k(x) = sqrt(2) sin((k + 1) pi x)$ 在 $L^2([0,1])$ 与 $H^1([0,1])$ 中正交，对流三元组积分的非零值由指标的选择定则给出。

#theorem[Wood 的精确解][
对任意 $alpha > 1$、$nu > 0$ 及时间区间 $I subset [0, infinity)$，
$ u_(alpha, nu)(x, t) = frac(2 nu pi e^(-nu pi^2 t) sin(pi x), alpha + e^(-nu pi^2 t) cos(pi x)) $
是 $[0,1] times I$ 上带齐次 Dirichlet 边界条件的经典解。
]

#proof[
势函数 $phi_(alpha, nu)(x, t) = alpha + e^(-nu pi^2 t) cos(pi x)$ 处处严格为正且满足热方程，代入 Cole–Hopf 定理即得；边界条件由 $sin(pi x)$ 在两端为零得到。
]

正则性在边界条件混合处会发生失效。

#theorem[平面 Zaremba 奇性][
在开上半单位圆盘 $Omega_+ = lr(\{ x in bb(R)^2 | norm(x) < 1 and x_2 > 0 \})$ 上，$u_(1/2)(x) = sqrt((norm(x) + x_1)/2)$ 光滑且调和，在平边界的左半段为零、在右半段法向导数为零；它给出非零的弱调和元 $u in W^(1,2)(Omega_+)$，而该元不存在 $W^(2,2)(Omega_+)$ 提升。
]

#proof[
由 $norm(nabla u_(1/2))^2 = frac(1, 4) norm(x)^(-1)$ 与 $norm(D^2 u_(1/2))^2 = frac(1, 16) norm(x)^(-3)$，结合径向可积性判据 $norm(x)^s in L^1(Omega_+)$ 当且仅当 $s > -2$，可知二阶导数的平方不可积。
]

变分一侧的结果与此互补。星形区域上的径向压缩把 $u in W^(1,2)_0(Omega)$ 映为 $x |-> tilde(u)(x_0 + s^(-1)(x - x_0))$，据此得到带 Gauss 权的 Rellich 不等式，无需 $H^2$ 正则性；对任意有界开集 $Omega subset bb(R)^2$ 与其闭包邻域上的 $C^3$ 浸入，存在常数 $C_S > 0$，使 $(W^(1,2)_0(Omega))^2$ 中向量场的协变导数的 $L^2$ 范数被其普通导数控制。光滑二进单位分解 $psi_(j, a)$ 从属于扩张网格立方体，相应的局部化算子 $V_psi f = - (G_d star (psi dot Delta f))$ 在 $psi$ 的支集之外调和并在无穷远衰减，有限分解 $sum_a V_(psi_(j,a)) f = f$ 成立；其多极系数在 $2 d R < norm(t - c)$ 时给出无条件收敛的远场 Taylor 展开，并按阶数的阶乘衰减。

可积系统由矩阵零曲率方程 $M_t + [M, N] = N_x$ 刻画。若可逆基本矩阵满足 $Phi_x = M Phi$ 与 $Phi_t = N Phi$，则混合偏导的 Schwarz 兼容性给出零曲率；将 $N$ 平移 $c(t) dot 1$ 不改变这一条件。取 $M = mat(delim: "(", 0, 1; q, r)$ 与迹为零的 $N$，零曲率等价于演化方程
$ q_t = - frac(1, 2) B_(x x x) + frac(r^2, 2) B_x + 2 q B_x + q_x B . $

#theorem[Zakharov–Shabat 零曲率表示][
设 $u$ 对空间变量二阶连续可微。聚焦三次非线性 Schrödinger 方程 $i partial_t u + partial_(x x) u + 2 abs(u)^2 u = 0$ 成立，当且仅当 Lax 对
$ cal(L) = mat(delim: "(", - i lambda, i u; i overline(u), i lambda) , quad cal(V) = mat(delim: "(", - 2 i lambda^2 + i abs(u)^2, 2 i lambda u - u_x; 2 i lambda overline(u) + overline(u)_x, 2 i lambda^2 - i abs(u)^2) $
满足 $cal(L)_t - cal(V)_x + [cal(L), cal(V)] = 0$。
]

#proof[
曲率矩阵的对角元恒为零，非对角元与 $lambda$ 无关，其 $(1,2)$ 元恰为 $i partial_t u + partial_(x x) u + 2 abs(u)^2 u$。
]

同一谱参数下的两个 Lax 特征函数经配对 $lr(chevron.l a, b chevron.r)_+ = a_0 b_0 + overline(a_1 b_1)$ 给出平方特征函数的对称性；周期问题的单值矩阵之迹沿时间守恒。背景平移后的方程与线性化方程通过相位规范 $u |-> e^(i omega t) u$ 互相转化。

流体方程方面，三维稳态不可压 Euler 流的 Bernoulli 函数 $B = p + frac(1, 2) norm(u)^2$ 满足 $nabla B = u times op("curl") u$；若 $B(x) = Phi(p(x))$ 且 $Phi'(p(x)) != 0$，则流线与涡线均与等压面相切。紧支光滑解满足维里恒等式
$ integral_(bb(R)^3) (norm(u)^2 + 3 p) dif x = 0 . $
对无外力的定常 Navier–Stokes 方程，零场与线性 Couette 剪切流 $(x_2, 0, 0)$ 都是弱解；Couette 流不属于 $dot(H)^1(bb(R)^3)$，说明 Liouville 猜想中有限齐次能量的假设不可省略。对 $C^2$ 向量场有 $op("curl") op("curl") u = nabla op("div") u - Delta u$。

#theorem[Turing 失稳的判别][
设 $M$ 为反应项的 Jacobi 矩阵，$d > 0$ 为两个物种扩散系数之比。线性化反应扩散系统存在指数增长的余弦模解，当且仅当 $op("tr") M < 0$、$op("det") M > 0$、$d M_(11) + M_(22) > 0$ 且 $4 d op("det") M < (d M_(11) + M_(22))^2$。
]

#proof[
代入 $e^(mu t) cos lr(chevron.l xi, x chevron.r) w$ 得色散方程 $mu^2 - alpha(kappa) mu + beta(kappa) = 0$，其中 $alpha(kappa) = op("tr") M - kappa (1 + d)$，$beta(kappa) = d kappa^2 - (d M_(11) + M_(22)) kappa + op("det") M$。在 Hurwitz 稳定的假设下，$mu$ 有正实部当且仅当某个 $kappa >= 0$ 使 $beta(kappa) < 0$，这等价于所述的二次式条件。
]

失稳带由临界波数 $k_1 < k_2$ 界定，$d = 1$ 时永不出现 Turing 失稳；平面反应的平衡点在 $op("tr") M > 0$ 且 $op("det") M > 0$ 时不稳定。

== 亚历山德罗夫 Monge–Ampère 狄利克雷问题、轴对称调和函数与后推法

设 $E$ 为有限维实内积空间，$Omega subset E$ 为有界开凸集。若对每个 $x in partial Omega$ 都存在 $q in E$，使 $lr(chevron.l q, y - x chevron.r) < 0$ 对一切 $y in overline(Omega) without \{x\}$ 成立，则称 $Omega$ 具有严格支撑超平面；严格凸的光滑区域满足这一条件，而多面体区域不满足。

#definition[狄利克雷凸包络][
对 $partial Omega$ 上连续的 $phi$，定义
$ u_phi (x) = sup lr(\{ lr(chevron.l p, x chevron.r) + c | p in E, c in bb(R), forall z in partial Omega, lr(chevron.l p, z chevron.r) + c <= phi(z) \}). $
]

包络 $u_phi$ 在 $overline(Omega)$ 上是凸的，并且是所有在边界上不超过 $phi$ 的连续凸函数的上界；在严格支撑超平面假设下，它在边界上取到 $phi$ 并在闭包上连续。它的 Monge–Ampère 测度为零，因而给出齐次边值问题的解。另一个基本障碍函数是以 $x_0 in Omega$ 为顶点的零边值锥函数 $c_(x_0)(x) = gamma(x - x_0) - 1$，其中 $gamma$ 是 $Omega - x_0$ 的 Minkowski 泛函；它在 $E$ 上凸，在 $partial Omega$ 上为零，在 $overline(Omega)$ 上非正，并且当 $Omega subset overline(B)(x_0, R)$ 时其顶点次微分含有半径 $R^(-1)$ 的闭球，故顶点处的 Monge–Ampère 测度为正。

给定斜率权 $theta : E -> bb(R)$，加权 Monge–Ampère 测度由 $mu_u^theta (s) = integral_(partial u(s inter Omega)) theta(p) dif p$ 定义。它在 $Omega$ 外为零，$theta = 1$ 时退化为通常的 Monge–Ampère 测度；若几乎处处 $theta >= c >= 0$，则 $c mu_u <= mu_u^theta$。局部一致收敛的凸函数列的（加权）Monge–Ampère 测度按局部有限测度的弱收敛意义连续；又由正算子行列式的超可加性得到 $mu_u + mu_v <= mu_(u+v)$。凸函数沿 $Omega$ 的边界下极限延拓为全空间上的下半连续凸函数，其边界次微分在法向与切向分解下呈射线状，极值边界斜率即落入该射线的最小法向系数，它永不为负无穷。

#theorem[狄利克雷问题的适定性][
设 $Omega$ 非空、有界、开、凸并具有严格支撑超平面，$phi$ 在 $partial Omega$ 上连续，$nu$ 是 $Omega$ 上的有限 Borel 测度。若 $theta$ 局部可积且几乎处处不小于某个正常数，则存在 $overline(Omega)$ 上连续的凸函数 $u$，在 $partial Omega$ 上等于 $phi$，其加权 Monge–Ampère 测度在 $Omega$ 上等于 $nu$。在不加权的情形，这样的 $u$ 存在且唯一。
]
#proof[对有限原子源用 Perron 方法构造解，并以凸包络与仿射障碍函数作上下障碍；一般有限测度由有限原子测度按弱收敛逼近，再由凸函数列的局部一致紧性与 Monge–Ampère 测度的弱连续性取极限，边界处的控制来自极大值原理与凸包络。唯一性由比较原理给出。]

若 $nu_k$ 弱收敛到 $nu$ 且 $phi_k$ 在边界上一致收敛到 $phi$，则相应解在 $overline(Omega)$ 上一致收敛。严格支撑超平面可以去掉，只要 $phi$ 在边界上与某个 $overline(Omega)$ 上的连续凸函数一致，此时凸包络仍在边界上取到 $phi$ 且连续，存在性与稳定性照旧成立。单位正方形上的零边值问题有解，但边值 $phi(x) = -(x_1 - 1/2)^2$ 对零源无可解。

#definition[轴对称调和函数][
在子午半平面 $H = lr(\{ (rho, z) in bb(R)^2 | rho > 0 \})$ 上，轴对称拉普拉斯算子为 $Delta_(op("ax")) U = U_(rho rho) + rho^(-1) U_rho + U_(z z)$。满足 $Delta_(op("ax")) U = 0$ 的函数称为轴对称调和函数；它在柱坐标下与三维欧氏调和性精确对应。
]

其共轭（Stokes 流函数）由 $H_rho = -rho U_z$、$H_z = rho U_rho$ 确定，在连通区域上只相差常数。基本势 $log(rho^2)$ 的共轭为 $2z$；势 $U_0 = 2R - 2z log((R + z) / rho)$ 的共轭为 $H_0 = z R + rho^2 log((R + z) / rho)$，其中 $R = sqrt(rho^2 + z^2)$。极大值原理对轴对称调和函数以及 $U_rho$（它满足带 $rho^(-2)$ 势的同类方程）成立。

#theorem[可去奇点与刚性][
若 $U$ 在 $H$ 上二阶连续可微且轴对称调和，并且当 $rho -> 0^+$ 时 $U(rho, z) = o(abs(log rho))$ 关于 $z$ 局部一致，则 $x arrow.r.bar U(rho(x), z(x))$ 可延拓为整个 $bb(R)^3$ 上的调和函数。又若 $bb(R)^3$ 上的轴对称调和函数 $u$ 满足 $abs(u(x)) = o(norm(x)^2)$，则 $u$ 是 $z$ 坐标的仿射函数。
]
#proof[用柱坐标积分公式与支集远离对称轴的光滑对数截断函数作分部积分，轴附近的边界项由小 $o$ 增长条件消去，从而得到弱调和性，再由弱解的正则性得到经典延拓。]

增长条件是尖锐的：$log(rho^2)$ 是 $O(abs(log rho))$ 增长的轴对称调和函数，却没有连续延拓。

最后考虑一维双曲后推法。记 $cal(T) = lr(\{ (sigma, y) | 0 <= y <= sigma <= 1 \})$，$Delta = lr(\{ (alpha, beta) | alpha >= 0, beta >= 0, alpha + beta <= 1 \})$。

#theorem[后推核的存在唯一性][
设 $G$ 在 $[0, 1]$ 上连续，$F$ 在 $cal(T)$ 上连续。则特征坐标下的核积分方程在 $Delta$ 上有唯一连续解 $tilde(k)$，相应的三角核 $k(sigma, y) = tilde(k)(sigma - y, y)$ 是 $cal(T)$ 上唯一的连续解。若 $G$、$F$ 一阶连续可微，则 $k in C^1(cal(T))$，并在三角形内部满足 Goursat 方程 $partial_sigma k + partial_y k = integral_y^sigma k(sigma, xi) F(xi, y) dif xi - F(sigma, y)$。
]
#proof[以 Bielecki 权把核方程化为特征单纯形上的压缩映射，Picard 迭代给出存在性与唯一性；导数方程由对积分上限求导得到。]

核 $k$ 的 Volterra 预解核 $r$ 满足 $r(sigma, y) - k(sigma, y) = integral_y^sigma k(sigma, tau) r(tau, y) dif tau$ 与 $r(sigma, 0) = -G(sigma)$，并满足对偶的 Goursat 方程；变换 $w = bar(w) + integral_0^sigma r(sigma, y) bar(w)(y, t) dif y$ 精确逆转正向 Volterra 变换，并在 $C^1$ 核下保持时空 $C^1$ 正则性。显式例子有 $F = 0$、$G(y) = gamma e^(b y)$ 时的 $k(sigma, y) = -gamma e^((b + gamma)(sigma - y))$。所需的一维工具包括区间上的 Cauchy–Schwarz、Agmon 与 Poincaré 不等式、动边界积分的 Leibniz 法则以及带移动边界的 Lyapunov 比较引理。

#theorem[闭环有限时间稳定化][
对 $partial_t w = partial_sigma w + G(sigma) w(0, t) + integral_0^sigma F(sigma, y) w(y, t) dif y$ 配以边界反馈 $w(1, t) = integral_0^1 k(1, y) w(y, t) dif y$。在仅连续的系数下，变换后的状态 $bar(w)(sigma, t) = w(sigma, t) - integral_0^sigma k(sigma, y) w(y, t) dif y$ 沿特征线纯输运：当 $sigma + t <= 1$ 时 $bar(w)(sigma, t) = bar(w)(sigma + t, 0)$，当 $sigma + t >= 1$ 时 $bar(w) = 0$。因此闭环解在 $t >= 1$ 时恒为零，且由初值唯一确定；若 $G$、$F$ 一阶连续可微且初值满足相容条件，则存在唯一的 $C^1$ 经典解。
]
#proof[核方程与 Goursat 方程把变换后的状态化为沿特征线的常微分方程，故由 $y = 0$ 处的边界条件与预解核的逆转公式得到结论。]

== 整空间双调和板方程、通道 Stokes 空间与若干分析工具

设 $E$ 为有限维实内积空间，赋予 Lebesgue 测度。称 $u : E -> bb(R)$ 具有至多 $m$ 阶多项式增长，若存在 $C > 0$ 使 $abs(u(x)) <= C (1 + norm(x)^m)$ 对一切 $x in E$ 成立；二次增长是 $m = 2$ 的情形。

#theorem[多项式的渐近唯一性与增长阶][设 $d != 0$。若 $d$ 元实多项式 $p, q$ 满足 $abs(p(x) - q(x)) -> 0$（$norm(x) -> infinity$），则 $p = q$。又 $p$ 的求值具有多项式增长，其最小增长阶恰为 $p$ 的总次数：若求值具有 $m$ 阶增长，则 $p$ 的总次数不超过 $m$。]

#proof[沿任意非零方向限制到射线，射线上范数趋于无穷，而趋于零的一元多项式必恒为零，故 $p - q$ 在每条直线上消失。增长阶的下界由最高次齐次部分在射线上的 $t^k$ 行为给出。]

设 $Psi(phi) = frac(1, 4)(phi^2 - 1)^2$。对 $epsilon != 0$，剖面 $phi^epsilon(x) = "tanh"(x / (sqrt(2) epsilon))$ 满足一维稳态 Cahn–Hilliard 方程 $sigma epsilon phi'' - (sigma / epsilon) Psi'(phi) = 0$，并逐点满足梯度能与势能的均分。记 $delta_epsilon(s) = frac(3, 4 sqrt(2) epsilon) ("cosh"(s / (sqrt(2) epsilon)))^(-4)$，则 $epsilon > 0$ 时 $delta_epsilon$ 在 $bb(R)$ 上可积且积分为 $1$。

#theorem[能量的尖界面集中][剖面 $phi^epsilon$ 的一维 Ginzburg–Landau 能量密度等于 $frac(2 sqrt(2) sigma, 3) delta_epsilon$。于是对在 $0$ 处连续的一致有界可测函数 $psi$ 及满足 $epsilon / a(epsilon) -> 0$ 的对称窗口，成立 $integral_(-a(epsilon))^(a(epsilon)) delta_epsilon(s) psi(s) dif s -> psi(0)$；更一般地，管道型 Ginzburg–Landau 能量在有限测度空间上沿法向集中为界面测度。]

#proof[能量密度的表达式由剖面的显式形式直接计算得到。核的总质量为 $1$ 且在 $epsilon -> 0$ 时集中于原点，窗口外的质量趋于零，故与有界检验函数的配对趋于该函数在原点的值；管道型结论由法向变量与切向测度的分解得到。]

设 $v : bb(R) -> E -> E$ 在 $[a, b]$ 上为 $L^1$-Carathéodory–Lipschitz 向量场，其空间 Lipschitz 常数由可积函数 $L$ 控制，并且对几乎处处的 $t$ 向量场 $v(t)$ 的弱散度为零；称这样的 $v$ 在 $[a, b]$ 上不可压缩。

#theorem[Liouville 保测定理][对不可压缩的 $v$ 与每个 $t in [a, b]$，从时刻 $a$ 出发的特征流 $Phi_t : E -> E$ 是保持 Lebesgue 测度的双射，其逆映射同样保测。流关于 $(t, x)$ 联合连续，并满足半群合成律：从 $a$ 流到 $s$ 再从 $s$ 流到 $t$ 等于直接从 $a$ 流到 $t$。正、反向流的导数满足 $norm(D Phi_t(x)) + norm(D Phi_t^(-1)(x)) <= 2 exp(integral_a^t L(s) dif s)$。]

#proof[沿特征线求导并利用弱散度为零与 $L^1$-Grönwall 估计，可得体积形式沿流守恒；导数界由线性化方程的 Grönwall 不等式给出。]



板方程 $u_(t t) + Delta^2 u = 0$ 的能量解是指连续曲线 $u : bb(R) -> W^(2, 2)(E)$，其 $L^2$ 值曲线可微，满足 $u(0) = u_0$、$u_t(0) = u_1$（其中 $u_0 in W^(2, 2)(E)$，$u_1 in L^2(E)$），并对一切 $psi in W^(2, 2)(E)$ 成立 $L^2$ 配对下的弱恒等式 $chevron.l u_t(t), psi chevron.r + chevron.l Delta_w u(t), Delta_w psi chevron.r = 0$。能量解对线性组合封闭。实偶 $L^infinity$ Fourier 乘子给出传播子 $cos(t Delta)$ 与 $t "sinc"(t Delta)$，其符号分别为 $cos(4 pi^2 t norm(xi)^2)$ 与 $t "sinc"(4 pi^2 t norm(xi)^2)$。

#theorem[整体适定性与能量守恒][对任意初值 $(u_0, u_1)$，板方程存在唯一整体能量解，其 $L^2$ 值为 $cos(t Delta) u_0 + t "sinc"(t Delta) u_1$。能量 $cal(E)(u, t) = frac(1, 2)(norm(u_t(t))^2 + norm(Delta_w u(t))^2)$ 与 $t$ 无关，其中两个范数均取 $L^2$ 范数。]

#proof[乘子构造给出满足弱恒等式的解。唯一性化为零初值情形：对时间原函数 $U(t) = integral_0^t u(s) dif s$ 建立积分弱形式与能量恒等式，即得解恒为零。能量守恒由同一恒等式对光滑逼近取极限得到。]



#theorem[热方程的 Weyl 引理与内部估计][开柱体 $Omega times I$ 上的连续热粘性解是联合光滑函数，逐点满足 $partial_t u = Delta u$；反之经典光滑热函数是粘性解。给定 $0 < r < R$，存在只依赖维数与 $r, R$ 的常数及中间尺度，使这类解直到顶时刻 $t = 0$ 都满足定量的内部 $C^(2, 1)$ 估计与热 Taylor 展开。]

#proof[用截断的 Duhamel 表示把解写成热核卷积与位势之和；热核的光滑性给出各阶导数的一致控制，Taylor 余项由二阶导数的界估计。]

通道 $S = bb(R) times (-1, 1) subset bb(R)^2$ 上的 $H^m$ 空间在水平平移下等距同构。局部 $H^m$ 是指在每个有限切片 $S_(a, b) = (a, b) times (-1, 1)$ 上属于 $H^m(S_(a, b))$；若整数切片上的范数一致有界，则得到一致局部空间 $cal(X)^m(S)$，它带有到各切片的连续限制、压缩的降阶映射以及压缩嵌入 $H^m(S) arrow.r.hook cal(X)^m(S)$。单位切片上的嵌入 $H^1 arrow.r.hook L^4$ 与 $H^2 arrow.r.hook L^infinity$ 的常数与切片位置无关。函数 $(x, y) mapsto (1 - y^2)^2$ 属于 $cal(X)^2(S)$ 但不属于 $L^2(S)$，故 $H^2(S) arrow.r.hook cal(X)^2(S)$ 不是满射。

一维复值情形中，$H^2(-1, 1; bb(C))$、$H_0^2(-1, 1; bb(C))$、$H^3(-1, 1; bb(C))$ 与对偶空间 $H^(-1)(-1, 1; bb(C))$ 由弱导数逐阶定义；$H_0^1$ 上有尖锐的上确界界 $norm(u(y))^2 <= frac(1, 2) integral_(-1)^1 norm(u')^2 dif y$ 及相应的 Poincaré 不等式。

#theorem[一维 Helmholtz 与固支双调和问题][对任意实数 $xi$ 与 $f in L^2(-1, 1; bb(C))$，边值问题 $-u'' + xi^2 u = f$、$u(-1) = u(1) = 0$ 在 $H^2 inter H_0^1$ 中有唯一解，并满足 $integral_(-1)^1 (norm(u'')^2 + 2 xi^2 norm(u')^2 + xi^4 norm(u)^2) dif y = integral_(-1)^1 norm(f)^2 dif y$。对任意 $h in H^(-1)(-1, 1; bb(C))$，固支双调和问题 $phi'''' - 2 xi^2 phi'' + xi^4 phi = h$、$phi(plus.minus 1) = phi'(plus.minus 1) = 0$ 有唯一弱解，且该解属于 $H^3 inter H_0^2$。]

#proof[将方程与解自身作内积并分部积分，得到所列能量恒等式，它同时给出先验估计与唯一性；存在性由同一估计与弱解的逼近构造得到，$H^3$ 正则性来自一维情形弱导数的逐阶提升。]

沿水平方向的部分 Fourier 变换给出线性等距同构 $L^2(S; bb(C)) tilde.eq L^2(bb(R); L^2((-1, 1); bb(C)))$，满足 Plancherel 与 Parseval 恒等式；实值函数的变换满足共轭对称性，满足该对称条件的截面族由取实部的逆变换还原。对 $v in H^1(S_(c, d); bb(R)^2)$，若 $v_1$ 在两条壁上有零迹，则截面通量的增量等于散度在切片上的积分。因此 $H_0^1(S; bb(R)^2)$ 中散度为零的场具有常数截面通量，而平方可积性迫使该常数为零；一致局部空间中无散、零壁迹的速度场的零通量性质在水平平移下保持。

== 完全电极模型、多中心库仑本征函数与一维对角双曲系统

设 $Omega subset bb(R) times E$ 为有界连通的 Lipschitz 区域，其中 $E$ 为有限维欧氏空间。边界上给定有限族电极 $cal(E)_i subset partial Omega$，其表面测度均为正，接触阻抗 $z_i > 0$，电导率 $sigma$ 在 $Omega$ 上可测、有界且有正下界。记接地电势空间 $V_0 = lr(\{ U in bb(R)^iota | sum_i U_i = 0 \})$，并在 $H^1(Omega) times V_0$ 上赋乘积 Hilbert 结构。

#definition[完全电极模型的弱形式][
定义对称双线性型
$ B((u,U),(v,W)) = integral_Omega sigma lr(chevron.l nabla u, nabla v chevron.r) dif x + sum_i frac(1, z_i) integral_(cal(E)_i) (u - U_i)(v - W_i) dif S , $
其中边界积分取迹。给定注入电流模式 $I in V_0$，称 $(u,U)$ 为该模型的弱解，若对一切 $(v,W) in H^1(Omega) times V_0$ 有 $B((u,U),(v,W)) = lr(chevron.l I, W chevron.r)$。
]

#theorem[适定性与阻抗性质][
在上述条件下，$B$ 强制且连续，因而对每个 $I$ 存在唯一弱解，并满足先验估计 $norm((u,U)) <= C norm(I)$。定义阻抗配对 $Lambda_sigma(I_1, I_2) = lr(chevron.l I_1, U_sigma(I_2) chevron.r)$，则它关于两个变元对称，$Lambda_sigma(I,I) >= 0$，且当 $I != 0$ 时严格为正。
]

#proof[
强制性由迹不等式、区域的连通性与电极的正测度得到，再由 Lax–Milgram 定理给出存在唯一性；双线性型的对称性即为互易性。功率分解把 $Lambda_sigma(I,I)$ 写成内部 Dirichlet 积分与边界接触阻抗之和，两项均非负，严格正性则由电极迹可分离的检验函数保证。若电极全为空集，则强制性失效；球冠电极则给出假设非空的实例。
]

设 $sigma$ 与 $sigma_0$ 为两组容许电导率，$u_1, u_2$ 为相应于 $sigma_0$ 的两个弱解的电势分量。Calderón–Geselowitz 恒等式断言，阻抗配对之差等于 $integral_Omega (sigma - sigma_0) lr(chevron.l nabla u_1, nabla u_2 chevron.r) dif x$ 的相反数。由此得到沿有界可测扰动 $eta$ 的方向导数公式 $t |-> Lambda_(sigma_0 + t eta)(I_1, I_2)$ 在 $t = 0$ 处可微，其导数为 $- integral_Omega eta lr(chevron.l nabla u_1, nabla u_2 chevron.r) dif x$，以及解关于 $L^infinity$ 扰动的一致 Lipschitz 稳定性。记 $u$ 为相应于 $sigma_0$、电流模式 $I$ 的电势分量。对功率配对，Harrach–Seo 型上下界给出 $integral_Omega (sigma_0 - sigma) norm(nabla u)^2 <= Lambda_sigma(I,I) - Lambda_(sigma_0)(I,I) <= - integral_Omega frac(sigma_0, sigma)(sigma - sigma_0) norm(nabla u)^2$；特别地，$sigma_0 <= sigma$ 几乎处处成立时边界耗散功率不增。

再看多中心库仑薛定谔算子。设构型空间 $cal(C)_N = (bb(R)^3)^N$，$x = (x_1, dots, x_N)$，势
$ V(x) = - sum_l sum_j frac(Z_l, norm(x_j - R_l)) + sum_(j < k) frac(1, norm(x_j - x_k)) . $
称平方可积函数 $psi$ 为能量 $E$ 的弱本征函数，若对一切紧支光滑检验函数 $phi$ 有 $integral psi (-Delta phi) + integral V psi phi = E integral psi phi$。这一性质在粒子置换与复共轭下不变。

#theorem[库仑–Hardy 不等式][
对任意 $u in W^(1,2)(bb(R)^3)$ 与任意极点 $a in bb(R)^3$，有
$ integral_(bb(R)^3) frac(abs(u(x))^2, norm(x - a)^2) dif x <= 4 integral_(bb(R)^3) norm(nabla u(x))^2 dif x . $
经逐粒子分裂，此不等式提升到 $cal(C)_N$：存在只依赖 $N$ 与核电荷的常数 $C_H$，使 $V u$ 平方可积且 $integral V^2 u^2 <= C_H integral norm(nabla u)^2$。特别地，对任意 $epsilon > 0$ 有 $integral abs(V) u^2 <= epsilon integral norm(nabla u)^2 + frac(C_H, 4 epsilon) integral u^2$。
]

#proof[
三维情形先在紧支光滑函数上由球坐标与分部积分证明，再由稠密性延拓；多体情形对每个粒子坐标应用平移后的三维不等式，并以柯西不等式控制交叉项。由此可得实部与虚部的分解、$W^(1,2)$ 与 $W^(2,2)$ 两种变分刻画，以及穿越全部库仑奇点的 Caccioppoli 梯度估计。
]

研究奇异性的解析工具是 Yukawa 预解核 $G_lambda = (-Delta + lambda^2)^(-1)$，其定义为 $G_lambda(z) = integral_0^infinity e^(-lambda^2 t) K_t(z) dif t$，$K_t$ 为热核。

#lemma[三维 Yukawa 核][
对 $lambda > 0$ 与 $u != 0$，有 $G_lambda(u) = frac(e^(-lambda norm(u)), 4 pi norm(u))$，且 $nabla G_lambda(u) = - frac((1 + lambda norm(u)) e^(-lambda norm(u)), 4 pi norm(u)^3) u$。它在原点处不可微。
]

在角频率约定下，其 Fourier 变换为 $hat(G)_lambda(omega) = frac(1, norm(omega)^2 + lambda^2)$，故卷积对应乘子；与库仑核的卷积有精确公式 $integral_(bb(R)^3) G_lambda(u - v) frac(1, norm(v)) dif v = frac(1, lambda) h(lambda norm(u))$，其中 $h(s) = integral_0^1 e^(-theta s) dif theta$。

在单位立方体上，余弦模 $e_k(x) = product_(i=1)^d cos(pi k_i x_i)$ 给出 Neumann 边值问题的弱演算：对 $u in H^1((0,1)^d)$ 成立逐坐标的弱分部积分与 Green 恒等式，以及余弦系数的 Bessel 梯度不等式。由此可知，在每个维数 $d$ 下嵌入 $H^1((0,1)^d) arrow.r.hook L^2((0,1)^d)$ 是紧算子，且值域稠密。

最后考虑一维对角拟线性双曲系统 $partial_t u_i + lambda_i(t,x,u) partial_x u_i = g_i(t,x,u)$，$i = 1, dots, n$，状态取值于开集 $U subset.eq bb(R)^n$。

#definition[紧致包围的经典解][
称 $u$ 为板 $[t_0,t_1] times bb(R)$ 上的经典解，若 $u$ 在其上连续可微、满足方程与初值 $u(t_0,x) = u_0(x)$，且函数及其导数一致有界；若存在紧集 $K subset.eq U$ 使 $u(t,x) in K$ 恒成立，则称解被 $K$ 紧致包围。
]

#theorem[局部存在性、唯一性与爆破择一][
设系数 $lambda, g$ 在 $[t_0, infinity) times bb(R) times U$ 上局部一致连续可微并满足定量界，初值 $u_0$ 连续可微、值域含于某紧集 $K_0 subset.eq U$ 且空间导数有界。则存在显式的 Courant–Lax 正时间步长 $delta$，使系统在 $[t_0, t_0 + delta]$ 上有紧致包围的经典解；这样的解可沿时间延拓，并在公共时间区间上唯一。若最大寿命有限，则解不能同时停留在某紧集 $K subset.eq U$ 内并保持空间导数一致有界。
]

#proof[
在 $K_0$ 的闭 $ell^infinity$ 增厚上取系数的局部一致界，沿特征线写出 Duhamel 表示，并对空间导数作积分因子估计，用压缩映射原理在 Courant–Lax 步长内得到解。唯一性来自特征线上的 Volterra 估计：若特征速度被 $M$ 控制，则向后特征线留在梯形依赖域 $lr(\{ (t,x) | abs(x) <= R + M (t_1 - t) \})$ 内，在其上迭代可得阶乘型界。延拓只需把已得解作为新初值重新应用存在性。
]

阻尼输运方程 $partial_t u + c_0 partial_x u = - mu u$ 取初值 $sin x$ 时最大寿命为无穷；而 $partial_t u = u^2$ 取初值 $1$ 时最大寿命恰为 $1$，说明爆破择一不可改进，梯形依赖域的底半径同样是尖锐的。

== 方向 Caccioppoli 估计、Dirichlet 容量与一维 Dirichlet 热方程

设 $f$ 为 $bb(R)^n$ 上的 $C^2$ 函数。若对一切 $p$ 与一切非零 $q$ 都有 $D^2 f(p)(q,q)>0$，则 $f$ 严格凸，并满足严格支撑超平面不等式
$ f(p)+D f(p)(q-p)<f(q) quad (p != q) $
以及梯度的严格单调性 $lr(chevron.l nabla f(q)-nabla f(p), q-p chevron.r)>0$。若其 Hessian 具有多项式衰减
$ 0<=D^2 f(p)(xi,xi)<=Lambda_0 (1+norm(p)^2)^(-gamma) norm(xi)^2 quad (gamma>1/2) $，
则梯度与函数值均被 $norm(p)$ 的幂控制；反向的强制下界、线性增长与对数线性增长估计同样成立，其中后两者在维数 $m=1$ 时已是尖锐的。

#definition[变分散度算子与弱解][
对 $f,u:bb(R)^n->bb(R)$，定义
$ div[D f(nabla u)](x)=sum_i partial_i ((nabla f(nabla u))_i)(x). $
当 $f,u$ 均为 $C^2$ 时，它等于
$ sum_(i,j) D^2 f(nabla u(x))(e_i,e_j) D^2 u(x)(e_i,e_j). $
称 $u$ 是方程 $div[D f(nabla u)]=0$ 的弱解，若对每个紧支撑的 $C^1$ 检验函数 $phi$ 都有
$ integral_(bb(R)^n) lr(chevron.l nabla f(nabla u(x)), nabla phi(x) chevron.r) dif x=0. $
]

$u$ 是弱解，当且仅当对每个有界开集 $Omega$ 与每个 $phi in C_c^1(Omega)$，梯度泛函 $t |-> integral_Omega f(nabla u+t nabla phi) dif x$ 在 $t=0$ 处的一阶变分为零；对 $C^2$ 的 $f,u$，分部积分说明这又等价于逐点方程处处成立。取线性同构 $T$ 并令 $A=(T^(-1))^dagger$，令 $tilde(f)(q)=f(A q)$、$tilde(u)(x)=u(T x)$，则
$ div[D tilde(f)(nabla tilde(u))](x)=div[D f(nabla u)](T x) $，
弱解概念也在这一坐标变换下保持不变。将弱方程沿坐标方向或任意方向求导，即得相应的微分弱形式。

#theorem[加权方向 Caccioppoli 估计][
设 $f$ 严格凸，$u$ 是 $div[D f(nabla u)]=0$ 的 $C^2$ 解，$eta in C_c^2(Omega)$，$a$ 为给定方向。取满足 $Phi''>=0$ 的函数 $Phi$，并令
$ omega=Phi(lr(chevron.l nabla u,a chevron.r))+2 lr(chevron.l nabla u,a chevron.r) Phi'(lr(chevron.l nabla u,a chevron.r)). $
若 $omega$ 严格为正，则存在只依赖于 $Phi$ 的常数 $C$，使得
$ integral_Omega omega^2 D^2 f(nabla u)(a,a) dif x<=C integral_Omega D^2 f(nabla u)(nabla eta, nabla eta) dif x. $
取幂权 $Phi(s)=s^a$（$a>=-1/2$）时，常数可以显式写出。
]
#proof[
将 $eta^2 Phi(lr(chevron.l nabla u,a chevron.r)) omega$ 作为检验函数代入弱方程，利用 Hessian 的半正定性与 Cauchy–Schwarz 不等式吸收含 $nabla eta$ 的项。
]

作为典型选取，径向截断函数在半径 $R$ 的闭球上等于 $1$、支撑于半径 $2R$ 的闭球，其梯度有 $O(R^(-1))$ 的界，积分在二进环上衰减。平面情形中，若解在某方向上的方向导数为常数，则上述估计结合严格凸性推出 $u$ 是仿射函数。

#definition[Dirichlet Green 核][
设 $Omega subset bb(R)^m$（$m>=3$）为开集，$a$ 为可测矩阵值系数场。称可测核 $G(x,y)$ 是算子 $-div(a nabla)$ 的 Dirichlet Green 核，若它非负、点态被牛顿核控制，并且对每个 $x in Omega$，函数 $y |-> G(x,y)$ 具有可积的弱梯度，使 Green 再生恒等式
$ integral_Omega lr(chevron.l a(y) nabla_y G(x,y), nabla phi(y) chevron.r) dif y=phi(x) $
对一切 $phi in C_c^infinity(Omega)$ 成立。若 $G$ 在非对角线上关于两个变量均具有 $C^1$ 正则性并满足相应的 Dini 型估计，则称它为 Dini Green 核。
]

#theorem[散度型 Green 位势][
设算子 $-div(a nabla)$ 在有界开集 $Omega subset bb(R)^m$（$m>=3$）上对称且一致椭圆，$G$ 为其 Dini Green 核。对任意有界可测向量场 $F in L^infinity(Omega;bb(R)^m)$，位势
$ v(x)=integral_Omega lr(chevron.l F(y), nabla_y G(x,y) chevron.r) dif y $
几乎处处等于方程 $-Delta u=-div F$ 在 $H_0^1(Omega)$ 中的唯一弱解。单位球上的 Green 核由牛顿核的显式修正给出，并满足 Dini 条件。
]
#proof[
在 Dini 核上，古典梯度就是弱梯度，故可对再生恒等式作分部积分而得到位势的弱方程；解的唯一性由一致椭圆性给出。
]

退化的系数场 $a=0$ 不允许任何 Dirichlet Green 核；维数 $2$ 时牛顿核恒为零，故平面单位圆盘上的 $-Delta$ 也不具有这种 Green 核。

全空间 Dirichlet $2$-容量在仿射等距变换下不变，在正相似变换下按容积幂齐次；轴对齐椭球的容量由其半轴的一个显式一维积分给出，该积分有限且严格为正，单位球的情形可精确求值。

#theorem[容量的等周不等式与渐近可加性][
设 $d>=3$，$"cap"_2$ 为 $bb(R)^d$ 上的全空间 Dirichlet $2$-容量。对任意紧集 $K$，与它等体积的球具有不超过 $"cap"_2(K)$ 的容量，并由此得到尖锐的体积幂下界
$ "cap"_2(K)>=c_d abs(K)^((d-2)/d). $
对有限多个半径给定的闭球，若其中心两两距离与半径之比趋于无穷，则这些球之并的容量趋于各自容量之和。
]

区间 $(0,1)$ 上的 Dirichlet Laplace 算子以 $op("sin")((k+1)pi x)$ 为特征函数，特征值为 $-mu_k=-((k+1)pi)^2$；正弦基在 $L^2(0,1)$ 中完备，这可由阶梯函数与差分格式的逼近得到。$H^2(0,1)$ 中满足零边值条件的函数由其正弦系数刻画，并满足 Parseval 恒等式
$ norm(u'')_(L^2)^2=sum_k mu_k^2 abs(hat(u)_k)^2 $
以及 Poincaré 型耗散不等式。系数平方可和的任意序列给出唯一的 $H^2$ 函数，其正弦部分和依 $H^2$ 范数收敛并在 $[0,1]$ 上逐点收敛；若 $u'(1)=0$，则部分和在端点 $x=1$ 处不收敛。

#theorem[一维非齐次热方程的全局适定性][
设 $lambda in C([0,1])$，$F in C([t_0,infinity);L^2(0,1))$，$u_0 in H^2(0,1)$ 且 $u_0(0)=0$。则问题
$ partial_t u=partial_x^2 u+lambda(x)u+F(x,t), quad u(0,t)=0, quad u(1,t)=U(t), quad u(x,t_0)=u_0(x) $
存在唯一强解 $u in C([t_0,infinity);H^2(0,1)) inter C^1([t_0,infinity);L^2(0,1))$。其第 $k$ 个正弦系数由 Duhamel 公式显式给出，相应级数在 $H^2$ 中收敛；若 $u_0(1) != U(t_0)$，则该级数在 $t=t_0$ 处的逐点极限与边界值不相容。齐次情形下解由压缩半群给出，满足
$ norm(e^(t Delta_D) f)_(L^2)<=e^(-pi^2 t) norm(f)_(L^2), $
且对任意 $f in L^2(0,1)$，$e^(t Delta_D) f$ 提升为 $H^2$ 函数并满足热方程。
]
#proof[
在正弦基下对角化后，问题化为逐模态的常微分方程，用 Duhamel 公式求解；Parseval 恒等式与 $H^2$ 估计给出级数收敛及对时间的连续性，Duhamel 卷积对时间的可微性给出强解。
]

== 抛物与色散方程的分析基础及其李点对称

设 $E$ 为有限维实内积空间，$Omega subset E$ 为开集。在 Sobolev 空间 $W_0^(1,2)(Omega)$ 上取移位型
$ a_lambda (u, v) = integral_Omega lr(chevron.l nabla u, nabla v chevron.r) dif x + lambda integral_Omega u v dif x $，
由 Lax–Milgram 定理得到预解式 $R_2 (lambda)$，它把 $L^2(Omega)$ 映入 $W_0^(1,2)(Omega)$；取 $lambda = 1$ 的逆移位即定义 $L^2(Omega)$ 上的 Dirichlet Laplace 算子。

#theorem[Dirichlet 热半群][
设 $lambda > 0$。由 $R_2 (lambda)$ 生成的算子 $-Delta_D$ 在 $L^2(Omega)$ 上自伴且 $m$-耗散，因而生成压缩半群 $T_2 (t)$；该半群对称、保正、单调，并且是次马尔可夫的：若 $f <= c$ 几乎处处，则 $T_2 (t) f <= c$ 几乎处处。预解式与半群均被欧氏热半群控制：若 $0 <= f$，则 $R_2 (lambda) f$ 不超过零延拓后再作用欧氏预解式所得函数的限制，且
$ abs((T_2 (t) f)(x)) <= integral_Omega K_t (x - y) abs(f(y)) dif y $
几乎处处成立。在有界开集上，半群延拓为 $L^1(Omega)$ 上的正压缩半群，并满足超压缩估计
$ norm(T_1 (t) f)_infinity <= (4 pi t)^(-n/2) norm(f)_1 $。
若 $Omega$ 为有界 $C^(2,alpha)$ 域，则半群还作用于 $C_0 (overline(Omega))$，并给出 $L^1(Omega) arrow.r C_0 (overline(Omega))$ 的瞬时光滑化，其算子范数同样不超过 $(4 pi t)^(-n/2)$；相应的 Duhamel 积分在 $(0, T]$ 上取值于 $C_0 (overline(Omega))$ 且连续。当 $Omega = E$ 时，该半群与欧氏热半群一致。
]

回到全空间热方程 $partial_t u - Delta u = f$。以热核作用于初值并加上 Duhamel 积分所给出的表达式称为温和解；在有界反应项下它与古典解一致。

#proposition[抛物正则性与实解析判据][
有界温和解 $u$ 在任意正时间子片 $[t_1, T] times E$ 上的空间梯度一致有界，且关于抛物距离等度连续；若反应项在有界区间上 Lipschitz，则 $u$ 是 $C^(1,2)$ 古典解，反之有界古典解可表示为温和解。椭圆一侧，若 $f$ 为平面上的紧支 $C^2$ 向量场，则其向量牛顿势 $u$ 光滑且满足 $Delta u = -f$，并在远场按 $norm(x)^(-1)$ 衰减，梯度有近场与环域的 $L^2$ 估计。若光滑映射 $g$ 在球上满足一致界 $norm(D^k g) <= M A^k k!$，则 $g$ 在球心实解析，反之实解析映射局部满足此类界。又对光滑紧支函数 $w$ 有 Calderón–Zygmund 恒等式
$ integral_(bb(R)^n) sum_(i,j) (partial_i partial_j w)^2 dif x = integral_(bb(R)^n) (Delta w)^2 dif x $，
以及仅依赖于维数的同心球 $H^2$ 估计。对一致抛物方程 $partial_t u = F(x, t, u, nabla u, D^2 u)$，抛物权不超过 $k$ 的各阶导数的 $C^(0,beta)$ 界给出一步内部 Schauder 提升。
]

转向一维非线性 Schrödinger 方程 $i partial_t u + partial_x^2 u + mu g(abs(u)^2) u = 0$，其中 $G' = g$。

#definition[局部化 virial 量][
对 $f : bb(R) -> bb(C)$ 与权函数 $phi, psi$ 置
$ cal(M)_phi (f) = integral_(bb(R)) phi abs(f)^2 dif x, quad cal(I)_psi (f) = 2 integral_(bb(R)) psi op("Im")(overline(f) partial_x f) dif x $，
能量为
$ cal(E)_(mu, G) (f) = frac(1, 2) integral_(bb(R)) abs(partial_x f)^2 dif x - frac(mu, 2) integral_(bb(R)) G(abs(f)^2) dif x $，
并记应力缺陷 $P_G (s) = s g(s) - G(s)$。逐点质量密度为 $abs(f)^2$，逐点动量密度为 $op("Im")(overline(f) partial_x f)$。
]

#theorem[virial–Morawetz 恒等式与 Glassey 障碍][
沿任意古典解，逐点成立局部质量守恒
$ partial_t abs(u)^2 + 2 partial_x op("Im")(overline(u) partial_x u) = 0 $
与动量–应力平衡；对紧支 $C^1$ 权 $phi$ 有
$ frac(dif, dif t) cal(M)_phi (u(t)) = cal(I)_(partial_x phi) (u(t)) $，
而紧支 $C^4$ 权给出局部化 virial–Morawetz 恒等式，其在 $[t_1, t_2]$ 上的积分即为时空色散不等式；此外
$ abs(cal(I)_psi (f)) <= 2 norm(psi)_1 norm(f)_2 norm(partial_x f)_2 $。
取纯幂 $g(s) = s^p$（$p > 0$）时，$P_(G_p) (s) = frac(p, p + 1) s^(p + 1)$，二阶矩的二次加速度
$ cal(K)_(mu, p) (f) = 8 integral abs(partial_x f)^2 - frac(4 mu p, p + 1) integral abs(f)^(2 p + 2) $
满足 Pohozaev 关系
$ cal(K)_(mu, p) (f) = 8 p cal(E)_(mu, G_p) (f) - 4 (p - 2) integral abs(partial_x f)^2 $
及其等价形式；若 $p >= 2$ 且 $cal(E)_(mu, G_p) (f) < 0$，则该二次量严格凹，Glassey 凹性障碍表明解必在有限时间内破裂，不能保持整体非负。
]

作为非空性见证，$u(t, x) = op("exp")(i (k x + (mu c - k^2) t))$ 对任意 $g$ 与 $k != 0$ 给出非平凡的整体古典解；自由高斯二阶矩曲线 $1 + 4 t^2$ 严格凸，而凹二次曲线 $1 - t^2$ 的二阶导数为 $-2$，且在 $t = 0$ 与 $t = 2$ 之间变号。

#theorem[立方 NLS 孤立波与稳定性斜率][
对 $omega > 0$，$Q_omega (x) = frac(sqrt(omega), op("cosh")(sqrt(omega) x))$ 光滑并满足 $-Q_omega'' + omega Q_omega - 2 Q_omega^3 = 0$，从而
$ Psi_(omega, v, x_0, gamma_0) (t, x) = Q_omega (x - x_0 - 2 v t) op("exp")(i (v x + (omega - v^2) t + gamma_0)) $
是聚焦立方方程的精确解，伽利略–规范变换亦把解映为解。其荷与能量为 $integral_(bb(R)) Q_omega^2 = 2 sqrt(omega)$ 与 $cal(E)(Q_omega) = -frac(1, 3) omega^(3/2) < 0$，且荷对频率的导数为 $omega^(-1/2) > 0$。偶扇区线性化算子 $L_(+, omega) = -partial_x^2 + omega - 6 Q_omega^2$ 以 $Q_omega'$ 为零模，以 $eta_omega = partial_omega Q_omega$ 为长期 Jordan 模，即 $L_(+, omega) eta_omega = -Q_omega$，且 Weinstein 斜率
$ -integral_(bb(R)) (L_(+, omega) eta_omega) eta_omega = frac(1, 2 sqrt(omega)) > 0 $。
又有 $integral_(bb(R)) (L_(+, omega) Q_omega) Q_omega = -frac(16, 3) omega^(3/2) < 0$，而 $chi_omega = op("cosh")(sqrt(omega) x)^(-2)$ 满足 $L_(+, omega) chi_omega = -3 omega chi_omega$。
]

最后考虑 $(1+1)$ 维发展方程的李点对称。基空间坐标为 $(x, t, u)$，点向量场 $X = xi partial_x + eta partial_t + phi partial_u$ 的各分量以及坐标偏导数、全导数与射流延拓均按递推方式定义。

#theorem[李点对称与决定方程组][
点向量场对可微函数的作用为 $X(F) = xi partial_x F + eta partial_t F + phi partial_u F$，李括号满足 $[X, Y](F) = X(Y(F)) - Y(X(F))$；其演化特征为 $Q = phi - xi u_x - eta u_t$，一阶与二阶延拓系数由全导数递推给出，图 $u = u(x, t)$ 为不变曲面当且仅当 $Q = 0$。对非退化方程
$ u_t = (f(x, u) u_x)_x + h(x, u) u_x + k(x, u) $，
在 $f != 0$ 的开集上，$X$ 为无穷小对称当且仅当二阶延拓 $X^((2))$ 作用于 $Delta = u_t - (f_x u_x + f_u u_x^2 + f u_(x x) + h u_x + k)$ 在解流形上为零，这等价于一个逐点决定方程组，其中 $eta_x = eta_u = xi_u = phi_(u u) = 0$；代入方程消去 $u_t$ 后，$u_(x x)^2$ 项全部抵消，附加 $phi_u = eta_t$ 所得的限制系统仍充分。四阶、五阶射流空间与李代数伴随作用把这一演算推广到高阶方程。
]

== 一阶椭圆估计、Fisher–KPP 行波、跟驰模型与分数阶热方程

设 $A_1(D)$ 与 $A_2(D)$ 是 $bb(R)^n$ 上有限维实赋范空间之间的 $k$ 次齐次线性微分算子，系数局部可积。核心问题是：一个 $L^1$ 估计在多大程度上迫使 $A_2(D)$ 经由 $A_1(D)$ 分解。证明用到一类可分离凸的齐次函数。

#lemma[可分离凸的齐次函数][设 $g : bb(R)^n -> bb(R)$ 全局 Lipschitz、正齐次 1 次，并且对每个变量分别是凸函数。则存在 $xi in bb(R)^n$，使 $g(x) >= chevron.l x, xi chevron.r$ 对一切 $x in bb(R)^n$ 成立；若 $g$ 为偶函数，则 $g >= 0$。]

#proof[对 $n$ 作归纳，并利用沿各坐标方向的凸性把 $g$ 与其逐坐标差商比较；齐次性与全局 Lipschitz 性保证所构造的线性下界在全空间有效。]

与之配套的是周期平均：若 $F$ 为连续 1-周期函数、$alpha != 0$，则
$ lim_(N -> infinity) integral_a^b F(N alpha t + c) dif t = (b - a) integral_0^1 F(u) dif u $。
其证明依赖光滑反周期逼近及其各阶反周期原函数。

#theorem[Kirchheim–Kristensen 因式分解定理][设 $A_1(D), A_2(D)$ 如上。若存在常数 $C$，使对一切紧支光滑函数 $phi$ 有
$ norm(A_2(D) phi)_(L^1(bb(R)^n)) <= C norm(A_1(D) phi)_(L^1(bb(R)^n)) $，
则存在局部可积的线性算子场 $G(x)$，使 $A_2(D) = G(x) A_1(D)$ 几乎处处成立。常系数情形有相应的结论。]

#proof[先处理常系数情形：高阶微分演算把估计化归到纯幂方向，因为 $k$ 次对称张量由秩一张量张成；对高频振荡波用周期平均去掉快速变量，得到可分离凸齐次函数的线性下界。变系数情形在立方体网格上局部化，再用可测选择把逐点的线性下界拼成算子场。]

反应扩散部分考虑 Fisher–KPP 反应项。

#definition[Fisher–KPP 反应项][函数 $f : bb(R) -> bb(R)$ 在 $[0, 1]$ 上属于 $C^1$，满足 $f(0) = f(1) = 0$，在 $(0, 1)$ 上严格为正，且 $s mapsto f(s) / s$ 在 $(0, 1]$ 上单调不增。]

记 $tilde(f)$ 为 $f$ 在 $[0, 1]$ 外的零延拓，$f'(0)$ 为右导数，并令 $c^* = 2 sqrt(f'(0))$。此时 $f'(0) > 0$，$tilde(f)(s) <= f'(0) s$（$s >= 0$），$tilde(f)$ 在 $bb(R)$ 上全局 Lipschitz 且在非负半轴上次可加。经典 logistic 项 $s(1 - s)$ 是 Fisher–KPP 反应项，而 $s^2(1 - s)$ 与双稳态项 $s(1 - s)(s - 1/2)$ 都不是。速 $c$ 的行波是指 $C^2$ 严格递减函数 $phi : bb(R) -> (0, 1)$，满足 $phi(-infinity) = 1$、$phi(infinity) = 0$ 及 $phi'' + c phi' + tilde(f)(phi) = 0$。

#theorem[行波速度阈值][对每个 Fisher–KPP 反应项 $f$ 与每个 $c in bb(R)$，存在速 $c$ 的行波当且仅当 $c >= c^*$；其中 $c^*$ 是极小传播速度，且速为 $c^*$ 的行波在平移意义下唯一。]

#proof[把行波方程写成相平面系统。当 $c < c^*$ 时，由 $tilde(f)(s) <= f'(0) s$ 与 $0$ 处的线性化可得矛盾；当 $c >= c^*$ 时用上下解方法构造严格递减的剖面。极小速的唯一性由两个解的比较得到。]

取 $c > c^*$ 与阈值 $lambda > 0$，并取有限个方向 $e'$，则
$ v(t, x) = 2 sum_(e' in S) phi(chevron.l x, e' chevron.r - c^* (t - T) + R / 2) $
在 $R, T$ 充分大时给出收缩的抛物上解。

交通流部分研究加权跟驰模型。设速度剖面 $v$ 在 $[0, infinity)$ 上属于 $C^1$ 且单调不增，$v(0) = v_max$；$n + 1$ 个粒子的位置满足 $dot(x)_n = v_max$ 与
$ dot(x)_i = v(w_i / (x_(i+1) - x_i)) $，
其中权重 $w_i > 0$，初始间距为正。该系统有全局唯一解，且间距满足离散极值原理：若 $M$ 为初始最大离散密度，则
$ w_i / M <= x_(i+1)(t) - x_i(t) <= (x_n(0) - x_0(0)) + (v_max - v(M)) t $。
离散密度 $rho_i = w_i / (x_(i+1) - x_i)$ 满足
$ dot(rho)_i = - (rho_i^2 / w_i) (v(rho_(i+1)) - v(rho_i)) $，
其总变差不增。相应的分片常数欧拉密度在 $L^1(bb(R))$ 中关于时间 Lipschitz 连续，常数为 $(M K + v_max) op("TV")(rho_0)$，其中 $K$ 是 $v$ 在 $[0, M]$ 上的 Lipschitz 常数。初始化用分布函数之差定义重标度的 1-Wasserstein 距离
$ W_(L,1)(f, g) = integral abs(F_f(x) - F_g(x)) dif x $，
并用严格分位数原子化把初值切成质量恰为 $w_i$ 的小段，使初始欧拉密度与初值之差为 $O(op("max")_i w_i)$。

#theorem[跟驰模型到熵解的收敛][设初值 $rho_0$ 满足 $0 <= rho_0 <= M$ 几乎处处、紧支于 $[a, b]$ 且有界变差，$rho_(0, N)$ 为由严格分位数原子化得到的分片常数欧拉密度。则沿相应跟驰系统的欧拉密度在每个时刻按 $L^1(bb(R))$ 收敛，其极限是 $partial_t rho + partial_x (rho v(rho)) = 0$ 的唯一 Kružkov 熵解。]

#proof[离散 Kružkov 熵不等式、离散极值原理与总变差不增给出紧性；用 Helly 选择与对角线抽取子列，再由熵解的唯一性得到全序列收敛。]

最后考虑一维分数阶热方程 $partial_t u + (-Delta)^(1/2) u = 0$。Cauchy–Poisson 热核为
$ k(x, t) = 1 / (pi t) · 1 / (1 + abs(x)^2 / t^2) $（$t > 0$），其质量为 1。半拉普拉斯取主值：
$ I_epsilon f(x) = pi^(-1) integral_(abs(x - y) > epsilon) frac(f(x) - f(y), abs(x - y)^2) dif y $，
$ (-Delta)^(1/2)_(upright("PV")) f(x) = lim_(epsilon -> 0^+) I_epsilon f(x) $。
在加权尾类 $integral f(y) / (1 + y^2) dif y < infinity$ 中，$C^2$ 函数的主值处处存在且连续，并满足对称二阶差分公式以及与 $C_c^2$ 试验函数的分布对称性。热核是基本解：
$ (-Delta)^(1/2)_(upright("PV")) k(y - y_0, t)(x) = - partial_t k(x - y_0, t) $。
此外 $ -(-Delta)^(1/2)_(upright("PV")) op("log") k(y - y_0, t)(x) >= -2 / t $，等号当且仅当 $x = y_0$。

#theorem[Widder 表示与唯一性][设 $v$ 是 $bb(R) times [tau, T)$ 上非负强解。则对一切 $x in bb(R)$ 与 $t in (tau, T)$，
$ v(x, t) = integral k(x - y, t - tau) v(y, tau) dif y $。
因此初值相同的两个非负强解处处相等，并且 $v$ 在 $bb(R) times (tau, T)$ 上光滑。]

#proof[先建立下 Poisson 卷积界以及各时间片的一致加权尾界，再用 Abel–Poisson 边界收敛（借助 Schwarz 反射在紧集上一致）与主值半拉普拉斯的分布对称性，把解与其 Poisson 延拓比较。]

仅有上半平面的调和性不足以保证唯一性：$u(x, t) = t$ 非负、光滑、调和且初值为零，却不是分数阶热方程的解。

== 平面 Green 公式、退化算子与层位势

把平面等同于 $bb(C)$，并设 $F$ 为实 Banach 空间。

#definition[平面环量、旋度与通量][设 $P, Q, X, Y : bb(C) -> F$，曲线 $gamma$ 写作 $gamma(t) = x(t) + i y(t)$。环量被积函数为 $x'(t) P(gamma(t)) + y'(t) Q(gamma(t))$，旋度为 $partial_x Q - partial_y P$；外通量 1-形式为 $X dif y - Y dif x$，沿 $gamma$ 的外通量被积函数为 $X(gamma(t)) y'(t) - Y(gamma(t)) x'(t)$，散度为 $partial_x X + partial_y Y$。]

这些运算与连续线性映射相容，并满足 Leibniz 法则；实值向量场的散度等于其 Fréchet 导数的迹。记 $w_gamma$ 为闭曲线 $gamma$ 的绕数。

#theorem[绕数加权的 Green 公式][设 $U subset bb(C)$ 为开 $C^1$ 域，$gamma$ 为闭绝对连续曲线且在 $U$ 外的绕数为零，$P, Q : bb(C) -> F$ 在 $U$ 上为 $C^1$。则 $ integral_a^b lr((x'(t) P(gamma(t)) + y'(t) Q(gamma(t)))) dif t = integral.double_U w_gamma (partial_x Q - partial_y P) dif x dif y $。对有限 $bb(Z)$-加权曲线族与零同调闭链同样成立；若向量场在整个平面上为 $C^1$，则绕数条件可以去掉。]

#proof[在 $U$ 的光滑逼近上对带权区域应用经典 Green 公式，并以绝对连续曲线的逼近及绕数的局部常值性取极限；一般值域的情形由连续线性泛函的作用与对偶性得到。]

取 $F = bb(C)$ 并令 $f = P + i Q$，上式成为复 Green–Stokes 公式 $ integral.cont_gamma f dif z = 2 i integral.double_U w_gamma overline(partial) f dif x dif y $；全纯函数沿闭曲线的积分为零，而在曲线外的点处得到 Cauchy–Pompeiu 表示，全纯时即退化为 Cauchy 积分公式。

#theorem[星凸域上的 Poincaré 引理][设 $U subset bb(C)$ 为关于 $z_0$ 星凸的开集，$P, Q$ 在 $U$ 上为 $C^1$。则以下条件等价：$P dif x + Q dif y$ 在 $U$ 上有势函数；沿 $U$ 中任意闭绝对连续曲线的环量为零；在 $U$ 上处处有 $partial_x Q = partial_y P$；沿 $U$ 中任意正向圆周的环量为零。]

#proof[沿直线段 $[z_0, z]$ 作径向积分定义势函数，对参数求导后用 $partial_x Q = partial_y P$ 消去交叉项；反向推论则由恰当形式的环量与路径无关得到。]

恰当形式沿曲线的积分只依赖端点，因而闭形式在同伦与同调变形下环量不变，零同调闭曲线上的环量为零。星凸性不可去掉：穿孔平面上的角形式 $-y/(x^2+y^2) dif x + x/(x^2+y^2) dif y$ 是闭的，但绕任一圆周的环量为 $2 pi$。

#theorem[平面 Green 恒等式][设 $U$ 为开域，$u, v in C^2(U; bb(R))$，$gamma$ 为闭绝对连续曲线且在 $U$ 外的绕数为零。则 $ integral_a^b v(gamma(t)) lr(chevron.l nabla u(gamma(t)), -i gamma'(t) chevron.r) dif t = integral.double_U w_gamma lr((v Delta u + lr(chevron.l nabla v, nabla u chevron.r))) dif x dif y $。]

#proof[把向量场 $v nabla u$ 代入绕数加权的 Green 公式，并注意外法向与 $-i gamma'$ 的对应；交换 $u, v$ 后相减即得第二恒等式。]

于是调和函数的法向通量守恒，第二恒等式给出 Green 第三恒等式及其边界层表示；在 Jordan 域上，边界取常值的调和函数恒为常数。

对实矩阵 $M$，记 $tau_+(M)$ 与 $tau_-(M)$ 为其对称部分特征值的正部与负部之和。Pucci 极值算子由二者线性表出，而 $tau_+(M) + tau_-(M)$ 等于 $M$ 的核范数；对任一子空间 $V$ 的正交投影 $P_V$，子空间迹满足 $-tau_-(M) <= op("tr")(P_V M) <= tau_+(M)$，且两端可由子空间逼近达到。

在 $bb(R)^(N_1) times bb(R)^(N_2)$ 上固定 $s >= 0$，Grushin 算子为 $Delta_s u = Delta_x u + norm(x)^(2 s) Delta_y u$，其各向异性伸缩为 $delta_r (x, y) = (r x, r^(1+s) y)$，齐次维数为 $N_s = N_1 + (1 + s) N_2$，齐次规范为 $norm((x, y))_s = (norm(x)^(2(s+1)) + norm(y)^2)^(1/(2(s+1)))$。

#theorem[Grushin 算子的齐次性与极值原理][$Delta_s$ 与 $norm(nabla_s u)^2$ 关于 $delta_r$ 均为二次齐次，且 $ integral f(delta_r z) dif z = r^(-N_s) integral f(z) dif z $；乘积法则 $ Delta_s (u v) = u Delta_s v + 2 lr(chevron.l nabla_s u, nabla_s v chevron.r) + v Delta_s u $ 成立；若 $u$ 在内点 $z_0$ 处二阶可微并取局部极大值，则 $Delta_s u(z_0) <= 0$。]

#proof[齐次性由链式法则及伸缩下 $norm(r x)^(2s) = r^(2s) norm(x)^(2s)$ 得到；极值原理把 $Delta_s$ 写成水平方向二阶导数与 $norm(x)^(2s)$ 加权的竖直方向二阶导数之和，在极大点处每一项均非正。]

当 $s = 0$ 时 $Delta_s$ 退化为欧氏 Laplace 算子，而在 $norm(y)^2$ 上有 $Delta_s = 2 N_2 norm(x)^(2s)$，沿退化轨迹 $x = 0$ 为零。

对屏蔽 Poisson 算子 $-Delta + I$，平面基本解为 $G(x) = (2 pi)^(-1) K_0(norm(x))$，其在上半平面 $Pi$ 的齐次 Dirichlet Green 函数为 $G_Pi (x, y) = G(x - y) - G(x^* - y)$，其中 $x^*$ 为关于水平轴的反射。相应的势与动能泛函在 $omega in L^1(Pi) inter L^2(Pi)$ 上满足由 $norm(omega)_1^(1/2) norm(omega)_2^(1/2)$ 给出的统一界，边界迹为零，并在无穷远处衰减；经奇延拓后它可写成全平面上的 Bessel 核卷积，并获得 $W^(2,q)$ 正则性。

设 $n >= 3$，$Omega subset bb(R)^n$ 为有界 $C^(1,alpha)$ 域，$0 < alpha < 1$。记 $s_n$ 为单位球面的面积，$S_n(x) = norm(x)^(2-n) / ((2-n) s_n)$ 为 Laplace 算子的基本解。单层位势为 $v_Omega[mu](x) = integral_(partial Omega) S_n(x - y) mu(y) dif sigma_y$，双层位势为 $w_Omega[mu](x) = - integral_(partial Omega) nu_Omega(y) dot nabla S_n(x - y) mu(y) dif sigma_y$，二者的边界迹分别记为 $V_Omega$ 与 $W_(partial Omega)$。

#theorem[层位势的 Schauder 理论与 Fredholm 择一][单层位势把 $C^(0,alpha)(partial Omega)$ 连续地映入 $C^(1,alpha)$ 调和函数空间，且 $V_Omega : C^(0,alpha)(partial Omega) -> C^(1,alpha)(partial Omega)$ 为同构；双层位势在内部满足 Schauder 正则性与法向导数的跃变关系，$W_(partial Omega)$ 在 $C^(1,alpha)(partial Omega)$ 上紧；若 $Omega$ 及其外部均连通，则 $1/2 I + W_(partial Omega)$ 是 $C^(1,alpha)(partial Omega)$ 上的自同构。]

#proof[用边界上的奇异积分估计与冻结系数法得到 Schauder 估计和紧性；跃变关系与 Green 表示由 Green 恒等式和立体角积分给出；Fredholm 性质则由紧性结合内部与外部 Dirichlet 唯一性得到。]

作为自由边界问题的例子，拟静态液滴模型在光滑连通有界初值域上有短时间经典解，且公共初值域上的解唯一。单位球上的扭转函数给出边界梯度模 $r_n = (n I_n)^(-1)$，其中 $I_n = integral_(B_1) (1 - norm(x)^2) / (2 n) dif x$；速度律满足 $F(r_n) = 0$ 时常值族是解，而 $F(r_n) != 0$ 时不是，说明该条件不可去。

== 热核、热多项式与粘性解

设 $E$ 为 $n$ 维实内积空间，记高斯热核为 $K_t(x) = (4 pi t)^(-n/2) exp(-norm(x)^2/(4t))$，其中 $t>0$。在二维情形，径向函数的积分化为 $integral_E g(norm(x)) dif x = 2 pi integral_0^infinity r g(r) dif r$；再作代换 $rho = r^2$，便得到高斯权与拉普拉斯权之间的转换
$ integral_E exp(-norm(x)^2/(4t)) h(norm(x)) dif x = pi integral_0^infinity exp(-rho/(4t)) h(sqrt(rho)) dif rho , $
且两种权下的可积性彼此等价。特别地，若 $E$ 的实维数为 $2$，$t>0$，$R>=0$，则中心开圆盘上的热核质量可以精确求出：
$ integral_(norm(x)<R) K_t(x) dif x = 1 - exp(-R^2/(4t)) . $

对非负可积函数 $u$，圆盘质量给出卷积 $K_t * u$ 的径向表示；把空间分成以 $x$ 为心、半径为 $R$ 的圆盘及其补集，可得两段估计：若 $norm(u)<=M_1$ 在该圆盘上成立，$norm(u)<=M_2$ 在其补集上成立，则
$ norm((K_t * u)(x)) <= (1 - exp(-R^2/(4t))) M_1 + exp(-R^2/(4t)) M_2 , $
非负情形还有由圆盘质量给出的下界，以及圆盘上取 $L^infinity$ 界、补集上取 $L^1$ 界的变体。热核本身的光滑化效应是精确的：
$ D K_t(x)(v) = -(2t)^(-1) K_t(x) chevron.l x, v chevron.r , quad norm(D K_t(x)) = (2t)^(-1) norm(x) K_t(x) , $
并且 $integral_E K_t(x)^q dif x = q^(-n/2) (4 pi t)^(-n(q-1)/2)$。由此得到尖锐的光滑化估计
$ norm(K_t * f)_infinity <= q^(-n/(2q)) (4 pi t)^(-n/(2p)) norm(f)_p , $
其中 $1<p<infinity$，$q$ 为共轭指数；$L^1$ 与 $L^infinity$ 的相应情形作为变体成立。径向递减的非负函数与热核卷积后仍径向递减，并在原点取得最大值。

#definition[Appell–Rosenbloom–Widder 热多项式][设 $a in bb(R)$。一维热生成函数为 $g(x,t,z;a) = exp(x z + t a^2 z^2)$，第 $n$ 个热多项式为
$ v_n(x,t;a) = sum_(m=0)^(floor(n/2)) frac(a^(2m) n!, m! (n-2m)!) x^(n-2m) t^m . $]

生成函数本身满足热方程，且 $sum_(n=0)^infinity v_n(x,t;a) z^n / n! = g(x,t,z;a)$。热多项式满足三项递推 $v_(n+2) = x v_(n+1) + 2(n+1) a^2 t v_n$、Appell 型求导关系 $partial_x v_(n+1) = (n+1) v_n$ 与 $partial_t v_(n+2) = a^2 (n+2)(n+1) v_n$，因而每个 $v_n$ 都是热方程 $partial_t v_n = a^2 partial_x^2 v_n$ 的解；此外还有 $v_2 = x^2 + 2 a^2 t$、标度恒等式 $v_n(x,t;a) = v_n(x, a^2 t; 1)$、空间奇偶性、第一象限上的非负性、模估计 $abs(v_n(x,t;a)) <= v_n(abs(x), abs(t); a)$，以及 $t<0$ 时与概率论 Hermite 多项式的对应。有限线性组合 $sum_(n=0)^N c_n v_n$ 在 $t=0$ 处退化为普通多项式 $sum_(n=0)^N c_n x^n$，并保持热方程与求导的线性性。

#theorem[热多项式级数的光滑性与唯一性][设 $a != 0$，$t_0>0$，系数满足 $abs(b_n) <= C (e/(2 n a^2 t_0))^(n/2)$（$n>=1$）。则 $U(x,t) = sum_(n=0)^infinity b_n v_n(x,t;a)$ 在带域 $bb(R) times (-t_0, t_0)$ 上处处收敛，各阶空间导数可逐项求导，且在每个紧子矩形上一致收敛；因此 $U$ 在该带域上光滑并满足 $partial_t U = a^2 partial_x^2 U$。若两个这样的级数在 $t=0$ 的某个非退化区间上取值相同，则其系数逐项相同。]

#proof[正射线上的柯西估计 $v_n(abs(x),abs(t);a) z^n / n! <= exp(abs(x) z + abs(t) a^2 z^2)$ 与阶乘上界 $n! <= e n (n/e)^n$ 给出可求和的定量控制子，由 Weierstrass 判别法得到紧集上各阶导数的一致收敛；唯一性则由 $t=0$ 处退化为幂级数及解析函数的恒等性得到。]

接着考虑双线性算子。沿方向 $v$ 的直线导数记作 $D_v$；在开集上对 $C^k$ 函数，方向表的任意置换不改变迭代方向导数，且它与 $k$ 阶 Fréchet 导数在相应方向上的取值一致，坐标方向的情形以及与坐标导数的相容性一并成立。

#definition[有限阶 Hirota 双线性算子][设 $L = (v_1, dots, v_k)$ 为实赋范空间中的方向表。归纳地令 $D_emptyset(f dot g)(p) = f(p) g(p)$，并令
$ D_(v, L)(f dot g)(p) = D_L((D_v f) dot g)(p) - D_L(f dot (D_v g))(p) . $]

该算子可展开为对方向表的所有子表求和，低阶情形给出熟知的显式公式；在适当的光滑性假设下，它关于两个变元是双线性的、平移等变的，并满足交换奇偶律 $D_L(g dot f) = (-1)^(|L|) D_L(f dot g)$，故奇数阶时 $D_L(xi dot xi)$ 恒为零。它也可表示为平移切片上的混合坐标导数，从而在 $C^(|L|)$ 假设下与方向表的排列无关。对仿射指数函数有
$ D_L(e^(ell_1 + c_1) dot e^(ell_2 + c_2))(p) = product_(v in L) (ell_1(v) - ell_2(v)) e^(ell_1(p) + c_1 + ell_2(p) + c_2) . $
在正性区域上，二阶对数恒等式为 $D_(u,v)(xi dot xi)(p) / (2 xi(p)^2) = D_(u,v)(log xi)(p)$，四阶情形则多出 Bell 型修正项 $6 D_(u,u)(log xi)(p) D_(u,v)(log xi)(p)$，五阶的势函数约化及其坐标特例同样成立。

空间均匀 Boltzmann 方程的弱形式建立在速度空间 $bb(R)^3$ 上：取多项式权 $w_p(v) = (1 + norm(v)^2)^(p/2)$ 得到加权空间 $L^1_p$，并定义动能 $E(f) = integral norm(v)^2 f(v) dif v$ 与熵泛函 $H(f) = integral f(v) log f(v) dif v$。碰撞核取因子化形式 $B_(gamma, b)(r,u) = r^gamma b(u)$，并区分带截断的硬势类、非截断硬势类与一致强制类；碰撞后速度在球面表示下为 $v' = (v + v_*) / 2 + norm(v - v_*) / 2 sigma$，$v'_* = (v + v_*) / 2 - norm(v - v_*) / 2 sigma$。弱解由对有界 $C^1$ 试验函数的球面配对定义，并附带能量守恒、熵单调性以及在 $C([0,infinity); L^1_2)$ 或 $L^infinity([0,infinity); L^1_q)$ 中的解类。

三维向量场的分解基于库仑势 $G_3 * f (x) = integral_(bb(R)^3) f(y) / (4 pi norm(x-y)) dif y$。它具有平移不变性，并给出带无穷远衰减的 Poisson 方程解的唯一性；调和的 $L^q$ 场（$1<=q<infinity$）恒为零。

#theorem[三维 Helmholtz–Hodge 分解与 Biot–Savart 还原][设 $F$ 为紧支的 $C^2$ 向量场，令 $Phi = G_3 * op("div") F$，$A = G_3 * op("curl") F$，则 $F = -nabla Phi + op("curl") A$；正号公式 $F = nabla Phi + op("curl") A$ 成立当且仅当 $op("div") F$ 恒为零。若 $F$ 无散，则 Biot–Savart 算子 $cal(B)(F) = op("curl")(G_3 * F)$ 满足 $cal(B)(op("curl") F) = F$，更一般地对任意 $k$ 有 $cal(B)^k (op("curl")^k F) = F$。]

最后考虑一阶 Hamilton–Jacobi 方程的粘性解。记 $L$ 为 Hamilton 量 $H$ 的 Legendre–Fenchel 共轭，定义演化算子 $Q_t G(x) = inf_y (G(y) + t L((x-y)/t))$（$t>0$），并令 $Q_0 G = G$。

#theorem[演化型 Hopf–Lax 半群][设 $E$ 为有限维实内积空间，$H$ 连续、凸且超线性，$G$ 为 Lipschitz 常数是 $M$ 的初值。则对 $s,h>=0$ 有动态规划原理 $Q_(s+h) G = Q_h (Q_s G)$；每个 $Q_t G$ 仍以 $M$ 为 Lipschitz 常数；存在只依赖于 $M$ 与 $L$ 的常数 $C_0$ 使 $abs(Q_t G(x) - G(x)) <= C_0 t$ 且 $abs(Q_(t+h) G(x) - Q_t G(x)) <= C_0 h$。此外 $u(t,x) = Q_t G(x)$ 是初值问题 $partial_t u + H(nabla_x u) = 0$、$u(0, dot) = G$ 的粘性解。]

一维热方程的解在空间变量上总是实解析的：开柱体上连续的粘性解以及经典解，在每个固定时刻都关于空间变量实解析。设 $s$ 在 $[0,T]$ 上连续且严格为正，考察移动区域 $lr(\{ (x,t) | 0<t<T, 0<x<s(t) \})$。若热方程的解在该区域上连续到闭区域，并在侧边界上连同法向导数同时消失，则解恒为零；把这一结论用于两个解之差即得唯一性。侧边界上的法向条件不可省略，否则反例存在。

== 一维 Neumann 抛物方程与区间 Laplace 算子

设 $0 < L$，记 $I = [0, L]$。区间上的 Neumann 问题可由实直线上的偶周期延拓统一处理。

#definition[折叠、热半群与预解式][
设 $0 < L$。折叠映射 $p_L (x) = inf_(k in bb(Z)) abs(x - 2 L k)$ 把 $bb(R)$ 映到 $I$ 并逐点固定 $I$；对区间函数 $u_0$ 令 $tilde(u)_0 (x) = u_0 (p_L (x))$。取扩散系数 $d > 0$，齐次 Neumann 热半群定义为
$ S(t) u_0 (x) = integral_(-infinity)^infinity G_(d t) (x - y) tilde(u)_0 (y) dif y $，
其中 $G_tau$ 为一维高斯核。又设
$ K_L (x, s) = frac(cosh(min(x, s)) cosh(L - max(x, s)), sinh L) $，
并令 $R_L g (x) = integral_0^L K_L (x, s) g(s) dif s$。
]

#lemma[余弦 Parseval 恒等式与高阶模不等式][
设 $0 < L$。对 $h in L^2(I)$，记 $c_n = integral_0^L h(x) cos(n pi x / L) dif x$。则
$ sum_(n in bb(Z)) L^(-1) c_n^2 = integral_0^L h(x)^2 dif x $。
若 $v in C^2(I)$ 与前 $N+1$ 个余弦模 $cos(j pi x / L)$（$0 <= j <= N$）正交，则
$ integral_0^L v(x)^2 dif x <= (L / ((N+1) pi))^2 integral_0^L (v'(x))^2 dif x $。
]

#proof[把函数作偶延拓并在 $bb(R)$ 上展开为 $2L$-周期的 Fourier 级数，对函数本身及其导数分别应用 Parseval 恒等式；正交性消去低阶模后，剩下的最低频率为 $(N+1) pi / L$。]

折叠延拓保持连续性与取值范围，高斯势保持偶性、周期性并满足半群律。因此 $S(t)$ 在 $I times [0, infinity)$ 上连续、保持区间 $[m, M]$、满足 $S(t) S(s) = S(t+s)$，且当 $t > 0$ 时空间光滑，逐点满足 $partial_t u - d partial_(x x) u = 0$ 及两端处的 $partial_x u = 0$。预解式方面，$R_L g$ 属于 $C^2(I)$，满足 $-u'' + u = g$ 与 $u'(0) = u'(L) = 0$，相应的边值问题解唯一。$R_L$ 可延拓为 $C(I)$ 上范数恰为 $1$ 的连续线性算子，其像集相对紧，并且 $R_L cos(j pi x / L) = frac(1, 1 + (j pi / L)^2) cos(j pi x / L)$；去掉前 $N+1$ 个余弦模后，算子范数不超过 $L^2 / ((N+1) pi)$。

#theorem[一维 Neumann 抛物比较原理][
设 $a < b$，$alpha > 0$。设 $u, v$ 在 $[a, b] times [t_0, T]$ 上连续、在内部关于 $x$ 可微，并满足
$ u_t - alpha u_(x x) <= g(x, t, u) $，$ g(x, t, v) <= v_t - alpha v_(x x) $，
其中 $g(x, t, dot)$ 在所涉值域上单侧 Lipschitz。再设 $u(., t_0) <= v(., t_0)$，且边界上 $u_x (a, t) >= 0$，$u_x (b, t) <= 0$，$v_x (a, t) <= 0$，$v_x (b, t) >= 0$。则 $u <= v$ 处处成立。
]

#proof[在 $w = u - v$ 的正部上考察 $w_t - alpha w_(x x)$，由单侧 Lipschitz 条件与初边值符号得弱极大值原理；严格正性由对内部极大点的局部障碍函数论证得到。]

椭圆情形有对应的结论：若 $z >= 0$、$z'' - c z <= 0$（$0 <= c <= M$）并满足内向 Neumann 条件，则 $z$ 或恒为零或处处严格为正；抛物情形中，非负上解若在初始时刻不恒为零，则在 $t > t_0$ 时处处严格为正，常数上、下障碍则给出不变区间。边界条件不可去：$w(x, t) = x^2 + 2 t - 1$ 在 $[-1, 1]$ 上满足热方程且初值非正，却可取正值。

#theorem[区间 Laplace 算子的自伴性与谱分解][
设 $a < b$。在 $L^2(a, b; bb(C))$ 上以 $H^2(a, b) inter H_0^1(a, b)$ 为定义域定义 $A = -partial_(x x)$；在零均值闭子空间 $L^2_*(a, b)$ 上以 $lr(\{ v in H^2(a, b) | integral_a^b v = 0, v'(a) = v'(b) = 0 \})$ 为定义域定义 $A_* = -partial_(x x)$。则 $A$ 与 $A_*$ 均为非负自伴算子，定义域稠密，$0$ 属于其预解集，预解式为紧算子。令 $sigma_n = (n+1) pi / (b-a)$，$lambda_n = sigma_n^2$，则
$ e_n (x) = sqrt(2/(b-a)) sin(sigma_n (x-a)) $
构成 $L^2(a, b)$ 的标准正交 Hilbert 基且 $A e_n = lambda_n e_n$，零均值余弦模构成 $L^2_*(a, b)$ 的相应基。进而
$ (pi/(b-a))^2 norm(u)^2 <= "Re" chevron.l u, A u chevron.r $。
]

#proof[Green 函数给出 $A$ 与 $A_*$ 在 $0$ 处的满射性，结合对称性与非负性即得自伴性；三角模的正交完备性给出特征基与 Parseval 恒等式。]

谱分解还刻画了分数阶域：$"dom"(A^(1/2)) = H_0^1(a, b)$，且 $partial_x$ 是从该空间到 $L^2_*(a, b)$ 的等距同构，$norm(partial_x u) = norm(A^(1/2) u)$；对任意实数 $sigma$ 有 $chevron.l A_*^sigma v, partial_x u chevron.r = - chevron.l partial_x v, A^sigma u chevron.r$，并有分解 $A u = -partial_x^N (partial_x^D u)$。特别地得到尖锐的 Poincaré 不等式 $norm(u) <= frac(b-a, pi) norm(partial_x u)$。

#theorem[Neumann 梯度不等式][
设 $0 < L$，$d_1 > 0$，$f$ 在包含 $(m - delta, M + delta)$ 的区间上实解析并有实解析原函数 $F$。设 $w in C^2(I)$ 满足 $d_1 w'' + f(w) = 0$、$w'(0) = w'(L) = 0$ 且取值于 $[m, M]$。则存在 $w$ 的邻域、$theta in (0, 1)$ 与 $C > 0$，使邻域内满足齐次 Neumann 条件的 $v$ 均有
$ abs(E(v) - E(w))^(1-theta) <= C norm(E'(v)) $，
其中 $E(v) = integral_0^L (d_1 / 2 (v')^2 - F(v)) dif x$。
]

#proof[在 $w$ 处作实解析的 Lyapunov–Schmidt 约化，把能量分解为有限维核空间上的实解析函数与横截方向上的非退化二次型，再对有限维部分应用 Łojasiewicz 梯度不等式。指数不可任意小：$f(u) = -u^3$ 时任何 $theta < 3/4$ 都不成立。]

#corollary[渐近收敛到稳态][
设 $u$ 是 $u_t - d_1 u_(x x) = f(u) + g(x, t)$ 在 $I times [T_0, infinity)$ 上的有界经典解，满足齐次 Neumann 边界条件，$f$ 实解析，$g$ 指数衰减。则存在 $w in C^2(I)$ 满足 $d_1 w'' + f(w) = 0$ 及齐次 Neumann 条件，使 $E(w) = lim_(t -> infinity) E(u(t))$ 且 $u(t) -> w$ 于 $C^1(I)$。
]

#proof[能量恒等式给出能量的单调性与解轨道的有限弧长，$L^2$ 到 $C^1$ 的插值与 Arzelà–Ascoli 定理给出非空紧的 $omega$-极限集，其中含有达到极限能量的稳态；再由梯度不等式推出整条轨道收敛。]

对于两个分量的耦合反应扩散方程组，同样的方法给出全局经典解的存在唯一性、不变矩形 $[0, M_1] times [0, M_2]$ 以及各分量在正时刻的严格正性。线性非齐次 Neumann 热方程在 $W^(1,2)$ 中强适定，并具有精确的 $L^2$ 与 $H^1$ 能量恒等式及 $L^2(0, T; W^(2,2))$ 正则性；余弦模与正弦模分别给出 $W^(1,2)$ 与 $W_0^(1,2)$ 的正交基。

三维不可压流体的涡度计算与上述一维理论平行。若 $u in C^1(bb(R)^3, bb(R)^3)$，则 Lamb 向量恒等式为 $ (u dot nabla) u = frac(1, 2) nabla norm(u)^2 - u times (nabla times u) $；取旋度消去压力梯度即得涡度输运方程，在光滑性逐阶提高时可继续取旋度得到迭代旋度方程。剪切流 $u(x, t) = (0, f(x_0, t), 0)$ 在 $f$ 满足一维热方程时给出精确解，Couette 流表明此类解可具有非零涡度，而径向膨胀场 $x$ 的散度恒为 $3$，因而不是不可压解。

KdV 方程族可在任意带导子的交换 $bb(Q)$-代数上形式地构造。取 $L = D^2 + u$ 及其形式平方根 $P = L^(1/2)$，令 $B_n = 4^n (P^(2n+1))_+$，$w_n = 2 dot 4^n "Res"(P^(2n+1))$，流为 $F_(2n+1) = D w_n$。则 Lax 交换子方程为 $[B_n, L] = F_(2n+1)$，流满足 Lenard–Magri 递推 $F_(2n+3) = D^2 F_(2n+1) + 4 u F_(2n+1) + 2 (D u) w_n$，并有零曲率方程与流的相互交换性；在泛微分多项式实现中，密度 $rho = frac(1, 2) u_x^2 - u^3$ 沿每个流满足守恒律 $partial_(t_(2n+1)) rho = partial_x J_(2n+1)$。

一维双曲守恒律组 $partial_t u + partial_x f(u) = 0$ 的基础是 Jacobian 矩阵 $A(u) = D f(u)$：严格双曲性要求特征值严格递增并配以规范化的左、右特征向量，而真正非线性与线性退化分别由 $D lambda(u) r(u) != 0$ 与 $D lambda(u) r(u) = 0$ 刻画。沿 $u^-$ 与 $u^+$ 的线段取平均得 $bar(A)(u^+, u^-) = integral_0^1 A(theta u^+ + (1-theta) u^-) dif theta$，并有 $bar(A)(u^+ - u^-) = f(u^+) - f(u^-)$，故平均 Jacobian 形式的 Rankine–Hugoniot 条件 $bar(A)(u^+ - u^-) = s (u^+ - u^-)$ 与通量跳跃形式等价；在严格双曲且第 $k$ 族跳跃分量非零时，它又等价于谱形式 $s = lambda_k$ 且 $l_i dot (u^+ - u^-) = 0$（$i != k$）。Lax 熵条件为 $lambda_k(u^+, u^+) <= lambda_k(u^+, u^-) <= lambda_k(u^-, u^-)$。

== 等温管流、各向同性 Landau 方程、周期 Burgers 方程与 Kimura 扩散

#emph[等温可压缩管流。] 直径为 $D$ 的圆管截面积为 $pi D^2 / 4$，质量通量为 $phi = rho v pi D^2 / 4$。摩擦项中的带符号平方映射 $x |-> x abs(x)$ 严格单调，其奇逆与它构成 $bb(R)$ 上的保序同构。等温状态方程 $p = a^2 rho$（$a$ 为声速）是 $bb(R)$ 上的线性同构。以参考密度 $p_0 / a^2$、参考通量 $p_0 / a$、参考时间 $ell / a$ 作声学无量纲化，带量纲的方程组
$ partial_t rho + partial_x phi = 0, quad partial_x p = rho g_parallel - frac(lambda, 2 D) frac(phi abs(phi), rho), quad p = a^2 rho $
与无量纲形式以及平方密度 $rho^2$ 的形式三者互相等价。

#proposition[常数通量下的平方密度平衡][
设 $beta = - frac(2 ell g_parallel L, a^2)$ 为无量纲倾斜参数，$psi(beta) = frac(e^beta - 1, beta)$（约定 $psi(0) = 1$）为指数相对斜率；它严格为正、全局连续，并满足 $integral_0^L e^(beta x / L) dif x = L psi(beta)$。若 $x |-> rho(x)^2$ 在 $[0, L]$ 上满足平方密度动量方程且通量为常数 $phi_p$，则
$ e^beta rho_j^2 - rho_i^2 = - frac(lambda ell L, D) psi(beta) phi_p abs(phi_p) $
一般通量剖面的情形是带权积分恒等式；$N$ 段均匀倾斜管串联时，节点平方密度降只依赖总长 $N L_"seg"$ 与总倾斜参数 $N beta_"seg"$。水平极限 $beta -> 0$ 给出 $rho_j^2 - rho_i^2 = - frac(lambda ell L, D) phi_p abs(phi_p)$。若密度的时间导数是仿射剖面，则质量守恒由梯形公式精确给出：$L (dot(rho)_j + dot(rho)_i) = - 4 phi_-$，$phi_-$ 为出口与入口通量之半差。
]

#emph[各向同性 Landau 方程。] 记牛顿势卷积 $a_d[u] = G_d star u$，各向同性 Landau 算子为 $op("div")(a_d[u] nabla u - u nabla a_d[u])$。对 $C^2$ 的场，乘积法则给出 $op("div")(a nabla u - u nabla a) = a Delta u - u Delta a$；当 $- Delta a = u$ 时它化为展开式 $a Delta u + u^2$。径向非增性在全空间与去心空间上分别定义，在原点连续时二者一致。三维熵 $H[u] = integral u log u dif x$ 的耗散
$ D[u] = integral.double frac(u(x) u(y), 2 norm(x - y)) norm(frac(nabla u(x), u(x)) - frac(nabla u(y), u(y)))^2 dif x dif y $
的被积函数非负。

#theorem[全局光滑径向解的有界性][
设 $u$ 是三维各向同性 Landau 方程 $partial_t u = a_3[u] Delta u + u^2$ 的全局光滑非负径向解，初值为 $u_0$。则对每个 $t > 0$，$u(t, dot)$ 在 $bb(R)^3$ 上有界，并在每个紧时间区间 $[t_1, t_2] subset (0, infinity)$ 上一致有界。零质量的初值只给出一个时刻非零的解；严格正性所需的正质量假设不可去掉，而截断的径向弱 $L^7$ 剖面 $norm(x)^(-3/7)$ 无界、质量严格为正且二阶矩与熵有限。
]

#emph[周期强迫粘性 Burgers 方程。] 周期热核的 Cauchy 势有只依赖 $integral_0^1 g$ 的两侧严格正界，可与空间导数交换，故连续 $1$-周期初值在正时间被瞬间光滑化。设 $V$ 与 $g$ 连续且关于空间 $1$-周期，线性 Schrödinger–热方程 $partial_tau u = partial_(y y) u - V u$ 的全局温和解由积分方程
$ u(tau, y) = (G_tau star g)(y) - integral_0^tau (G_(tau - s) star (V(s) u(s)))(y) dif s $
（$tau >= 0$；$tau <= 0$ 时取 $u = g$）唯一确定，它联合连续、空间周期、对初值线性并满足半群重启律；$V$ 光滑时它在 $(0, infinity) times bb(R)$ 上联合光滑并满足经典方程，$abs(V) <= B$、$g >= 0$ 时有两侧 Feynman–Kac 正界。正函数锥上的 Hilbert 射影度量
$ d_H(f, g) = sup_(x, y in [0, 1]) log frac(f(x) g(y), g(x) f(y)) $
满足非负性、对称性、三角不等式与数乘不变性，$d_H(f, g) = 0$ 当且仅当 $f$ 是 $g$ 的正数倍；两侧正性界使正线性算子对它严格压缩。

#theorem[周期强迫粘性 Burgers 方程的全局适定性][
设 $epsilon > 0$，$F$ 为光滑 $bb(Z)^2$-周期势，$c in bb(R)$。方程
$ partial_t u - epsilon partial_(x x) u + u partial_x u = partial_x F(x, t) $
有唯一光滑 $bb(Z)^2$-周期古典解，其空间平均恒为 $c$。强迫只依赖空间时，$1$-周期稳态解有与粘性无关、只依赖势与 $c$ 的先验界。
]
#proof[在 Galilean 坐标 $(tau, y) = (epsilon t, x - c t)$ 下作 Cole–Hopf 变换 $u = - 2 epsilon partial_x log psi$，问题化为线性方程。周期传播算子保持连续性、周期性与线性，并满足两侧一致正界；Birkhoff 压缩定理给出唯一严格正的光滑 Floquet 势，由此得到存在性、光滑性与唯一性。]

#corollary[粘性正性的尖锐性][
零强迫时常数解唯一；零粘性与光滑势 $F_0(x) = frac(1, 2) cos^2 (2 pi x)$ 下则有两个不同的光滑 $1$-周期稳态解。先验界亦不能脱离平均：零强迫下平均为 $M + 1$ 的常数解即超出界 $M$。
]

#emph[Kimura 扩散。] 在 $[0, 1]$ 上取退化扩散系数 $a(x) = x(1 - x)$ 与漂移 $M(x)$：前向 Fokker–Planck 算子为 $cal(K) f = - partial_(x x)(a f) + partial_x (M f)$，后向 Kolmogorov 算子为 $cal(K)^* phi = a phi'' + M phi'$，概率流为 $cal(J) f = - partial_x (a f) + M f$。前向算子是流的导数，分布函数上的对应算子与流一致；零通量边界条件下有分部积分恒等式 $integral_0^1 (cal(K) f) phi dif x = integral_0^1 f (cal(K)^* phi) dif x$。对自然选择漂移 $M(x) = x(1 - x)(eta x + beta)$，固定概率有显式解
$ theta(x) = frac(integral_0^x e^(- frac(eta, 2) s^2 - beta s) dif s, integral_0^1 e^(- frac(eta, 2) s^2 - beta s) dif s) $
它光滑、严格递增、取值于 $[0, 1]$，是边值问题 $cal(K)^* theta = 0$、$theta(0) = 0$、$theta(1) = 1$ 的唯一解。

#lemma[加权 Sturm–Liouville 谱][
记 $U(x) = - frac(eta, 2) x^2 - beta x$，权 $w = e^(-U) / (x(1 - x))$。Dirichlet 型 $B(u, v) = integral_0^1 e^(-U) u' v' dif x$ 在 $H_0^1(0, 1)$ 上连续、对称、强制，嵌入 $H_0^1(0, 1) arrow.r.hook L^2((0, 1), w dif x)$ 紧。于是存在由 $B$ 对角化的标准正交基 $eta_j$ 与非减的正特征值 $0 < lambda_0 <= lambda_1 <= dots$，并有 $sum_j lambda_j^(-2) < infinity$ 与 $c sqrt(j + 1) <= lambda_j$。对偶模态 $alpha_j = w eta_j$ 经 $x(1 - x)$ 的 Hadamard 除法延拓后在 $[0, 1]$ 上光滑，满足 $cal(K)^* eta_j = - lambda_j eta_j$、$cal(K) alpha_j = lambda_j alpha_j$ 及 $abs(partial_x^k alpha_j(x)) <= C (1 + lambda_j)^(k + 2)$。
]

给定支集在 $[0, 1]$ 内的有限 Borel 测度 $f_0$，前向内部密度与后向半群由谱级数
$ r(t, x) = sum_j hat(f)_j e^(- lambda_j t) alpha_j(x), quad (P_t f)(x) = sum_j c_j(f) e^(- lambda_j t) eta_j(x) $
给出，其中 $hat(f)_j = integral eta_j dif f_0$，$c_j(f) = integral f alpha_j dif x$。二者关于时间与空间光滑直到端点，分别满足 $partial_t r + cal(K) r = 0$ 与 $partial_t P_t f = cal(K)^* P_t f$；对紧支光滑的 $f$，系数超多项式衰减，$P_t$ 满足极小值原理，对偶恒等式 $integral f r(t, dot) dif x = integral (P_t f) dif f_0$ 给出 $r >= 0$。

#theorem[测度值弱解的全局适定性][
对支集在 $[0, 1]$ 内的任意有限 Borel 测度 $f_0$ 与任意 $eta, beta in bb(R)$，Kimura 方程
$ partial_t f - partial_(x x)[x(1 - x) f] + partial_x [x(1 - x)(eta x + beta) f] = 0 $
在 $[0, infinity) times [0, 1]$ 上有测度值弱解，且几乎处处唯一。当 $t > 0$ 时它分解为内部密度与两个边界原子：$f(t) = r(t, x) dif x|_(0, 1) + a(t) delta_0 + b(t) delta_1$，原子权重非负并满足 $a'(t) = r(t, 0)$、$b'(t) = r(t, 1)$；$r$、$a$、$b$ 均以速率 $lambda_0 > 0$ 指数收敛到各自的极限。概率初值时总质量恒为 $1$；纯漂移时期望守恒，稳态恰为边界 Dirac 测度的凸组合；反号的后向算子会扭曲守恒的固定概率泛函。
]
#proof[由谱分解构造 $r$，再由边界通量的常微分方程定出 $a$、$b$，所得轨迹满足弱解的定义。唯一性来自多项式检验函数逼近、分离变量后模态常微分方程的唯一性与谱测度的确定性。]

== 动理学变分、Korteweg–de Vries 方程、对数 Laplace 算子与磁静力学

设 $E$ 为赋范相空间。给定时间分割与速度序列，轨道终点是各段时长与速度乘积之和，跳跃序列的作用量为各段代价的累加。单调压缩分割不增大作用量，故最优值可由动态规划取得；三级约化把它化为单位三维单纯形上的紧表示，并在 $T -> 0$ 时收敛到抛物型障碍的松弛初值。所得值函数在 $(0, infinity) times E times E$ 上联合连续，满足受约束非局部动理学 Hamilton–Jacobi 方程组 $(cal(P)^0)$ 的粘性次解与上解不等式，并由变量加倍法得到比较原理。

设 $alpha, beta in bb(R)$。Korteweg–de Vries 方程 $partial_t u + beta partial_x^3 u + alpha u partial_x u = 0$ 的空间向量场在 Schwartz 空间上为 $f mapsto -(beta partial_x^3 f + alpha f partial_x f)$。

#definition[Korteweg–de Vries 守恒量][
对 $f in cal(S)(bb(R), bb(R))$，质量为 $integral_(-infinity)^infinity f dif x$，$L^2$ 动量为 $frac(1,2) integral_(-infinity)^infinity f^2 dif x$，Hamilton 量为
$ integral_(-infinity)^infinity lr(( frac(beta,2) (partial_x f)^2 - frac(alpha,6) f^3 )) dif x $，
Gardner 的 $H^2$ 不变量为
$ integral_(-infinity)^infinity lr(( frac(beta^2,2) (partial_x^2 f)^2 - frac(5,6) beta alpha f (partial_x f)^2 + frac(5,72) alpha^2 f^4 )) dif x $。
]

#theorem[守恒律与孤子][
四个泛函沿向量场的方向变分在 Schwartz 空间上恒为零，其密度沿向量场的变化都是显式通量的导数，故空间周期经典解的质量与 Gardner 不变量守恒。若 $alpha != 0$，则
$ u(t,x) = frac(12 beta kappa^2, alpha) op("sech")^2 (kappa (x - 4 beta kappa^2 t - x_0)) $
是整体经典解；当 $beta, kappa$ 也非零时它关于 $x$ 与 $t$ 均非常值，而 $t + x$ 不是解。
]
#proof[第一部分由分部积分得到，第二部分直接代入并用双曲函数的求导法则验证。由 $integral_(-infinity)^infinity op("sech")^2 z dif z = 2$ 可算出孤子的质量 $frac(24 beta kappa, alpha)$、$L^2$ 范数平方 $frac(192 beta^2 kappa^3, alpha^2)$ 与 Hamilton 量 $-frac(1152 beta^3 kappa^5, 5 alpha^2)$。]

对数 Laplace 算子的符号 $psi_(ln)(xi) = 2 ln (2 pi norm(xi))$ 是偶函数，在 $E without {0}$ 上连续且 Borel 可测，满足伸缩律 $psi_(ln)(c xi) = psi_(ln)(xi) + 2 ln abs(c)$，其零点恰为 $norm(xi) = (2 pi)^(-1)$，并在非平凡空间上取遍 $bb(R)$；它是 $(2 pi norm(xi))^(2 s)$ 在 $s = 0$ 处的生成元，且在有界集上局部平方可积。

#definition[对数 Laplace 算子][
设 $E$ 为有限维实内积空间。在 $L^2(E, bb(C))$ 上取定义域 $lr(\{ u | psi_(ln) dot cal(F) u in L^2(E, bb(C)) \})$，并令 $cal(F)(ln(-Delta) u) = psi_(ln) dot cal(F) u$；在实值情形取复化的原像，得到 $L^2(E, bb(R))$ 上的极大实实现 $ln(-Delta)_bb(R)$。
]

#theorem[自伴性与谱][
$ln(-Delta)$ 是 $L^2(E, bb(C))$ 上定义域稠密的自伴闭算子，定义域包含全体 Schwartz 函数；实实现 $ln(-Delta)_bb(R)$ 是闭对称算子。若 $E$ 非平凡，则 $ln(-Delta)$ 的谱与 Fredholm 本质谱均为整条实轴，点谱为空。
]
#proof[算子是极大乘法算子经酉 Fourier 变换的共轭，自伴性与闭性由此继承；符号的本质值域为 $bb(R)$，而其水平集为零测集，故结论成立。]

卷积一侧，$G in L^1(E, bb(R))$ 给出 $L^2$ 上的有界算子 $phi mapsto G * phi$，其算子范数不超过 $norm(G)_(L^1)$，并在 Fourier 变换下化为乘以 $hat(G)$；满足 $m(-xi) = overline(m(xi))$ 的乘子保持实值性。共振球商 $hat(G)(p) / ln(norm(p) / e^a)$ 在 $norm(p) = e^a$ 处有奇性：差高斯核的变换为 $e^(-norm(p)^2 / 2) - e^(-3 e^(2a) / 8) e^(-norm(p)^2 / 8)$，恰在该球面上消失，相应的商在匹配半径 $a$ 处有限，而在失配半径处 $L^infinity$ 范数无穷。

#theorem[Logistic 椭圆方程正解的唯一性][
设 $Omega subset bb(R)^n$ 为有界开 $C^1$ Gauss–Green 区域，$d > 0$，$b > 0$，$m in C(overline(Omega))$。则 $-d Delta psi = m psi - b psi^2$ 的 Dirichlet 问题至多有一个 $C^2$ 正解。
]
#proof[令 $u_i = psi_i + epsilon$，$phi_i = u_i - u_j^2 / u_i$。正则化 Picone 恒等式把梯度项与反应项的配对化为非正，余项被 $2 (psi_1 - psi_2)^2$ 一致控制，令 $epsilon -> 0^+$ 即得 $psi_1 = psi_2$。]

一维区间与周期圆周上，非平凡非负解同样唯一，常值稳态满足 $b C = a$；但方程 $-psi'' = psi - psi^2$ 有非常值周期解，取 $1 - psi$ 即得 $b = -1$ 时正解不唯一的反例。

柱坐标 $x = (r cos phi, r sin phi, z)$ 给出正交规范标架，立体圆环 $lr(\{ y | R_1 <= rho(y) <= R_2, Z_1 <= y_2 <= Z_2 \})$ 紧，体积为 $pi (R_2^2 - R_1^2)(Z_2 - Z_1)$。以弦距 $d = sqrt(r^2 + R^2 - 2 r R cos phi + zeta^2)$ 构造的对数核 $integral_0^(2 pi) ln (r - R cos phi + d) cos phi dif phi$ 关于 $phi$ 光滑，并可把子午截面上的二重积分化为四角交错和。

#theorem[厚圆环电流的磁场][
设电流环的子午截面为 $lr([R_1, R_2]) times lr([Z_1, Z_2])$，$0 < R_1 < R_2$，$Z_1 < Z_2$，总电流为 $I$，电流密度 $J_phi(r) = I / (r (Z_2 - Z_1) ln (R_2 / R_1))$。记 $A_phi(R, Z)$ 为 Biot–Savart 矢势的方位分量，$B_R, B_Z$ 为磁感应强度的径向与轴向分量，则在中心孔 $abs(R) < R_1$ 内
$ B_R = -partial_Z A_phi, quad B_Z = frac(1, R) partial_R (R A_phi) quad (R != 0) $，
且 $B_R$ 可化为对数核四角交错和的方位积分；轴上 $B_R$ 恒为零，$B_Z(0, Z)$ 有闭式表达，并在 $mu_0 I > 0$ 时严格为正。
]
#proof[三重积分先对 $r$ 与 $z$ 用微积分基本定理，再对 $phi$ 分部积分；$(M+1)$ 点 Gauss–Legendre 求积在轴上精确，在 $0 <= R < R_1$ 上以 $2M+2$ 阶误差收敛到 $B_R$。]

== 度量局部斜率、正则测试函数类与度量黏性解

设 $(X, d)$ 为度量空间。度量空间没有线性结构，梯度只能由差商在一点附近的行为来刻画，这正是度量黏性解理论中替代欧氏梯度 $|nabla u|$ 的对象。

#definition[度量局部斜率][
对 $f : X -> bb(R)$ 与 $x in X$，令 $abs(nabla f)(x) in [0, infinity]$ 为 $f$ 在 $x$ 处的局部 Lipschitz 常数，即 $f$ 在 $x$ 附近关于距离 $d(x, y)$ 的最佳局部 Lipschitz 界；并定义上斜率与下斜率
$ abs(nabla^+ f)(x) = op("limsup")_(y -> x, y != x) frac((f(y) - f(x))_+, d(x, y)), quad abs(nabla^- f)(x) = op("limsup")_(y -> x, y != x) frac((f(x) - f(y))_+, d(x, y)) $
其中 $r_+$ 表示 $r$ 的正部。若 $abs(nabla f)(x) < infinity$，则称 $f$ 在 $x$ 处的度量局部斜率有限，并把它视为实数；否则该点处的斜率取为 $+infinity$。
]

三个斜率之间总有 $abs(nabla^+ f)(x) <= abs(nabla f)(x)$，而当 $f$ 局部 Lipschitz 时它们都有限。斜率的链式法则提供了把一元微积分搬到度量情形的工具。

#theorem[一元链式法则][
设 $g : bb(R) -> bb(R)$，$f : X -> bb(R)$。则复合函数 $x mapsto g(f(x))$ 的度量斜率、上斜率与下斜率，均可由 $g$ 在相应点的一阶行为与 $f$ 的相应斜率给出上界；若 $g$ 单调且在相应点可微，则这些上界成为等式。
]

#proof[
把差商 $frac(g(f(y)) - g(f(x)), d(x, y))$ 按 $g$ 的增量与 $f$ 的增量分解，再沿使差商趋于斜率的点列取上极限，即得所述上界；等号情形则由可微性给出的增量主部与单调性保证反向不等式。
]

在测地空间中，沿测地线可以把径向函数的斜率化为一元计算。

#proposition[径向函数的斜率][
设 $X$ 为测地空间，$x_0 in X$。则二次函数 $x mapsto frac(1, 2) d(x, x_0)^2$ 与日式括号函数 $x mapsto sqrt(1 + d(x, x_0)^2)$ 的度量局部斜率及其上、下斜率变体，都可沿测地线由相应一元径向函数的导数显式给出。
]

#proof[
上界由三角不等式与径向函数的单调性给出，下界则沿连接 $x_0$ 与 $x$ 的测地线取点列得到。
]

为了在 $X times (0, infinity)$ 上表述发展方程，需要选取合适的测试函数类，并使空间斜率具有足够的正则性。

#definition[测试函数类][
记 $cal(C)$ 为这样的函数 $psi : X times bb(R) -> bb(R)$ 所成的类：它在 $X times (0, infinity)$ 上局部 Lipschitz，对每个固定的 $x$，映射 $t mapsto psi(x, t)$ 在 $t > 0$ 处可微，且偏导 $partial_t psi$ 在 $X times (0, infinity)$ 上连续。记 $underline(cal(C))$ 为 $cal(C)$ 中满足下斜率与度量斜率相等、并且空间斜率 $x mapsto abs(nabla psi)(x, t)$ 连续的那些函数所成的子类。
]

由于 $cal(C)$ 中的函数只假定局部 Lipschitz，空间斜率未必上半连续，故常以它的上半连续包络
$ abs(nabla psi)^*(x, t) = op("limsup")_((y, s) -> (x, t)) abs(nabla psi)(y, s) $
代替斜率本身。这一测试函数类的选取，使黏性解的定义在 $u$ 的 Lipschitz 扰动下保持一致。

#definition[哈密顿量的松弛包络与度量黏性解][
对 $H : bb(R) -> bb(R)$ 与 $a, p in bb(R)$，令
$ H_a (p) = op("inf") lr(\{ H(q) | q >= 0, abs(q - p) <= max(a, 0) \}) $
称 $H_a$ 为 $H$ 的下松弛包络。称上半连续函数 $u : X times bb(R) -> bb(R)$ 是方程 $partial_t u + H(abs(nabla u)) = 0$ 在 $X times (0, infinity)$ 上的度量黏性下解，若对任意 $psi_1 in underline(cal(C))$、$psi_2 in cal(C)$ 以及任意 $p = (x, t)$（$t > 0$），只要 $u - psi_1 - psi_2$ 在 $p$ 处取局部极大，就有由 $partial_t psi_1 (x, t)$ 与 $H$ 在 $psi_2$ 的空间斜率处的取值（取其松弛形式）所给出的相应一阶不等式。上解以局部极小与相反方向的不等式相应定义；同时为下解与上解者称为度量黏性解。方程 $partial_t u - H(abs(nabla u)) = 0$ 的下解，则定义为把 $H$ 换成 $-H$ 所得方程的下解。
]

在带紧参数族的变分问题中，下面的变分原理把 Ekeland 原理的结论限制在空间变量上。

#theorem[乘积紧致的空间 Ekeland 变分原理][
设 $M$ 为完备度量空间，$K$ 为拓扑空间，$s subset K$ 非空紧，$Phi : M times K -> bb(R)$ 在 $M times s$ 上半连续且有上界。则存在 $(hat(x), hat(k)) in M times s$，其函数值与 $Phi$ 在 $M times s$ 上的上确界之差不超过事先给定的误差，并且对一切 $(x, k) in M times s$ 有
$ Phi(x, k) <= Phi(hat(x), hat(k)) + C thin d(x, hat(x)) $
其中 $C$ 为相应的罚项常数；关键之处在于罚项只含空间距离 $d(x, hat(x))$，而参数分量 $k$ 可以遍历整个紧集 $s$。
]

#proof[
取 $M times s$ 上的近似极大点；沿参数方向利用紧致性取收敛子列，再对完备度量空间 $M$ 应用 Ekeland 原理，上半连续性保证所得极限点仍满足变分不等式。
]

== 蒙日–安培方程的全局古典可解性

设 $Omega subset bb(R)^n$（$n >= 1$）。对开集 $U$，记 $C^(k,alpha)(overline(U))$ 为 $U$ 上这样的函数构成的 Banach 空间：直到 $k$ 阶的各阶 Fréchet 导数都能连续延拓到闭包 $overline(U)$，并且 $k$ 阶导数在 $overline(U)$ 上是 $alpha$-Hölder 的（$0 < alpha < 1$）；取 $alpha = 0$ 时所得空间与 $C^k(overline(U))$ 等价范数。开集上的一致连续函数可以唯一地延拓到闭包，闭包上的有界连续场也可以在外部补零延拓到全空间，这两个延拓算子在下面的局部化与坐标拉回论证中反复使用。

#definition[一致凸区域][设 $k >= 2$。有界非空开凸集 $Omega subset bb(R)^n$ 称为一致凸的 $C^k$ 区域，如果存在包含 $overline(Omega)$ 的开邻域 $W$ 以及定义函数 $rho in C^k(W)$，使得 $Omega = lr(\{ x in W | rho(x) < 0 \})$，$rho$ 在 $partial Omega$ 上梯度不为零，并且 $D^2 rho$ 在 $partial Omega$ 上一致正定。]

一致凸的 $C^k$ 区域（$k >= 3$）自动是 $C^(2,alpha)$ 区域与 $C^(1,1)$ 区域，这由定义函数与 $C^3$ 逆函数定理直接得到。开球是任意阶的一致凸区域；空集、全空间与圆环都不是一致凸区域，它们分别违反非空性、有界性与凸性。

#definition[蒙日–安培算子][对 $u in C^2(Omega)$，以 $D^2 u(x)$ 记 $u$ 在 $x$ 处的 Hessian 矩阵，其 $(i,j)$ 元为 $D^2 u(x)(e_i, e_j)$；蒙日–安培行列式定义为 $op("det") D^2 u(x) = op("det")(D nabla u)(x)$，余因子矩阵定义为 $op("cof") D^2 u(x) = op("adj")(D^2 u(x))$。]

在二阶可微点处，Hessian 矩阵与余因子矩阵都是对称的，并且恒有 $op("det")(op("cof") D^2 u) = (op("det") D^2 u)^(n-1)$ 与 $D^2 u (op("cof") D^2 u) = (op("det") D^2 u) I$。凸函数的 Hessian 矩阵处处半正定。

#lemma[谱一致椭圆性][设 $u$ 在 $Omega$ 上凸且二阶可微，$0 < lambda <= op("det") D^2 u(x)$，$norm(D^2 u(x)) <= M$，且 $lambda <= M^n$。则存在只依赖 $n, lambda, M$ 的常数 $lambda_0 > 0$ 与 $Lambda_0 > 0$，使 $lambda_0 I <= D^2 u(x) <= Lambda_0 I$ 在 $Omega$ 上处处成立；余因子矩阵 $op("cof") D^2 u$ 也满足同样类型的一致正定界。]

#proof[由 $op("det") D^2 u = product_i lambda_i$ 与 $abs(lambda_i) <= M$，对特征值用算术–几何平均不等式即可得到每个特征值的正下界与上界；余因子矩阵的特征值是各特征值的 $n-1$ 重乘积，故结论随之成立。]

先验估计按由弱到强的顺序建立。比较原理给出解的 $C^0$ 估计与边界上的 $C^1$ 估计；在边界点处用 Householder 反射作刚体运动把法向规范化，再结合切向一阶、二阶导数恒等式与障碍函数，得到切向二阶导数和混合二阶导数的边界估计；配合内部的二阶约化即得全局 $C^2$ 估计。半空间上的变系数 Schauder 估计由冻结系数得到，平边界上的法向导数由 Krylov 边界 Harnack 不等式控制，而内部的二阶导数由 Evans–Krylov 估计控制。

#theorem[全局二阶先验估计][设 $Omega$ 为有界一致凸的 $C^4$ 区域，$u in C^4(overline(Omega))$ 为凸函数，满足 $op("det") D^2 u = g$ 于 $Omega$、$u = phi$ 于 $partial Omega$，其中 $0 < c_g <= g <= C_g$。则 $u$ 的 $C^2$ 范数被只依赖 $Omega$、$n$、$c_g$、$C_g$ 与边值数据的常数控制；并且存在 $gamma in (0,1)$，使 $D^2 u$ 在 $overline(Omega)$ 上是 $gamma$-Hölder 的。]

#proof[以边界展平图把边界附近拉回半空间，在半空间上用冻结系数与反射延拓得到 $C^(2,alpha)$ 型估计；Krylov 的平边界 $C^(1,gamma_1)$ 估计与内部 Evans–Krylov 的 $C^(0,gamma_0)$ 估计经有限紧致覆盖拼接，并利用余因子矩阵的 Schur 补扰动估计处理法向分量，即得所述的全局估计。]

线性理论是最后一步的基础。设 $L u = -(sum_(i,j) a_(i j) partial_i partial_j u + D u(b) - c u)$，系数属于 $C^(0,alpha)(overline(Omega))$，$c >= 0$，且 $lambda I <= (a_(i j)) <= Lambda I$。在有界一致凸的 $C^5$ 区域上，利用保持区域、闭包与边界不变的微分同胚单参数族作差商，可以把 $C^(2,alpha)$ 估计逐阶提升。

#theorem[线性 Schauder 理论与连续性方法][在上述假设下，对任意 $f in C^(0,alpha)(overline(Omega))$ 与 $phi in C^(2,alpha)(overline(Omega))$，Dirichlet 问题 $L u = f$ 于 $Omega$、$u = phi$ 于 $partial Omega$ 有唯一解 $u in C^(2,alpha)(overline(Omega))$，并满足相应的全局先验估计；若系数与右端项更光滑，则解相应地属于 $C^(3,alpha)$ 或 $C^(4,alpha)$。]

#proof[全局先验估计由半空间估计与边界展平图得到，存在性由 Leray–Schauder 延拓（等价地，由连续性方法）给出，唯一性由最大值原理给出；高阶正则性由差商算子与系数交换子的 $C^(0,alpha)$ 估计逐阶提升。]

#theorem[蒙日–安培方程的全局 $C^(4,alpha)$ 可解性][设 $Omega subset bb(R)^n$ 为有界一致凸的 $C^5$ 区域，$0 < alpha < 1$，$phi in C^5(overline(Omega))$，$g in C^(2,alpha)(overline(Omega))$ 且 $g > 0$。则 Dirichlet 问题 $op("det") D^2 u = g$ 于 $Omega$、$u = phi$ 于 $partial Omega$ 有唯一凸解 $u in C^(4,alpha)(overline(Omega))$，并且该解连续依赖于数据 $(g, phi)$。]

#proof[方程的线性化算子以余因子矩阵为主部，由 Jacobi 恒等式与逆 Hessian 系数的 $C^(0,alpha)$ 估计，可把微分后的方程纳入线性 Schauder 理论，从而把 $C^(2,gamma)$ 解提升为 $C^(4,alpha)$ 解。行列式的逐次伸缩恒等式与余因子扰动估计说明非线性映射在 $C^(4,alpha)$ 的一个开集上是开的；结合全局二阶先验估计与线性理论，用 Leray–Schauder 延拓得到存在性，由压缩映射得到唯一性与连续依赖性。]

== 蒙日–安培方程的边界校正与高阶正则性

设 $Omega subset.eq bb(R)^(m+1)$ 为有界开集，写 $x = (x_0, y')$，其中 $y' in bb(R)^m$ 是切向坐标，$x_0 = t$ 是法向坐标。赫尔德空间 $C^(k,alpha)(overline(Omega))$ 赋以通常的范数。

#definition[赫尔德延拓与奇反射][
设 $u$ 定义在闭半空间 $lr(\{ x_0 >= 0 \})$ 上，并以 $K$ 为常数 $alpha$-赫尔德连续，其中 $0 < alpha <= 1$。McShane–Whitney 延拓给出一个定义在 $bb(R)^(m+1)$ 上的有界 $alpha$-赫尔德函数，其赫尔德常数不超过 $K$。记 $sigma$ 为关于超平面 $lr(\{ x_0 = 0 \})$ 的等距反射，令
$ tilde(u)(x) = cases(u(x) & "若" x_0 >= 0, - u(sigma(x)) & "若" x_0 < 0). $
则 $tilde(u)$ 在全空间上以 $2K$ 为常数 $alpha$-赫尔德连续。
]

#lemma[切向磨光校正子][
设 $g : bb(R)^m -> bb(R)$ 有界且 $alpha$-赫尔德连续，$rho$ 为 $bb(R)^m$ 上的标准磨光核。定义
$ w_0(t, y') = frac(1, 2) t^2 integral_(bb(R)^m) rho(z) g(y' + t z) dif z. $
则 $w_0$ 在 $bb(R) times bb(R)^m$ 上二次连续可微，在 $lr(\{ t = 0 \})$ 上一阶消失，并且
$ partial_0 partial_0 w_0(0, y') = g(y'), quad partial_0 partial_a w_0(0, y') = partial_a partial_b w_0(0, y') = 0. $
此外 $w_0$ 的二阶导数在全空间上 $alpha$-赫尔德连续，其赫尔德常数由 $g$ 的界与赫尔德常数显式控制。
]

借助该校正子，可以把边界数据局部地延拓到区域内部，并在规范化边界点处得到解的切向二阶导数的一致正下界。

#theorem[切向二阶导数的一致正下界][
设 $n >= 2$，$tilde(u)$ 为蒙日–安培方程在规范化边界点 $0 in partial tilde(Omega)$ 附近的经典凸解。则存在仅依赖于区域与方程数据的常数 $c_0 > 0$，使得
$ D^2 tilde(u)(0)(e_1, e_1) >= c_0. $
]
#proof[
在规范化边界点处构造一个显式的整体二次上障碍函数，再与严格比较原理相结合。障碍函数在边界上从上方控制解，其切向二阶导数为正，于是解的切向二阶导数不能任意小；构造中只用到区域的一致凸性与方程右端的一致正界。
]

与切向估计相配套的是线性问题的整体可解性，它为高阶估计提供了标准工具。

#proposition[狄利克雷泊松问题的整体可解性][
设 $U subset.eq bb(R)^(m+1)$ 为有界开集。负拉普拉斯算子给出连续线性映射
$ - Delta : C^(2,alpha)(overline(U)) -> C^(0,alpha)(overline(U)), $
其限制到零边值子空间 $C_0^(2,alpha)(overline(U))$ 上是单射；若 $0 < alpha < 1$ 且 $U$ 是有界 $C^(2,alpha)$ 区域，则该限制也是满射，从而是这两个巴拿赫空间之间的同构。
]

高阶正则性的核心是一套局部估计。对函数 $f$ 与集合 $W$，局部 $C^(k,alpha)$ 正则性是指：$f$ 在 $W$ 上 $k$ 次连续可微，到 $k$ 阶的各阶导数被常数 $B$ 一致控制，且 $k$ 阶导数以 $K$ 为常数 $alpha$-赫尔德连续。这一性质对线性组合、乘积与复合封闭；当代数 $abs(f) >= c > 0$ 时对倒数 $f mapsto f^(-1)$ 也封闭，并且每一步都有显式的递推界。在拉直边界的坐标卡中，由切向导数的正则性连同主部一致椭圆的二阶方程，可以恢复法向导数的正则性；其中的线性代数由舒尔补给出：把 $(m+1) times (m+1)$ 矩阵按法向与切向分块，切向块、混合向量与舒尔补之间满足精确恒等式，逐点矩阵扰动不等式则把局部界沿分块传递。

差商是连接低阶与高阶估计的技术手段。取保持区域不变的位移族 $Psi_h$，则拉回 $u compose Psi_h$ 与差商 $h^(-1) (u compose Psi_h - u)$ 仍属于 $C^(2,alpha)(overline(Omega))$，并且当 $h -> 0$ 时相应的界一致有界，因而可以取收敛子列。

#lemma[局部到整体的拼接][
设 $Omega subset.eq bb(R)^(m+1)$ 为有界一致凸 $C^5$ 区域，$u$ 为方程 $op("det") D^2 u = g$ 的经典一致椭圆解，$k in lr(\{ 1, 2 \})$。若 $u$ 在 $overline(Omega)$ 上属于 $C^(k+1,alpha)$，则 $u$ 属于 $C^(k+2,alpha)$；该结论对所有 $m$ 一致成立，包括 $m = 0$ 的情形。
]
#proof[
在每个边界坐标卡内，用舒尔补把法向二阶导数表示为切向导数与右端的组合，再由局部 $C^(k,alpha)$ 代数与法向正则性得到高一阶的界。内部与边界两部分估计拼成整体估计。
]

#theorem[蒙日–安培方程的全局高阶正则性][
设 $Omega subset.eq bb(R)^n$（$n >= 1$）为有界一致凸 $C^5$ 区域，$g in C^(2,alpha)(Omega)$ 满足 $0 < c_g <= g <= C_g$，并取 $phi in C^5(Omega) inter C(overline(Omega))$。若 $u$ 是方程 $op("det") D^2 u = g$ 的经典凸解，在边界上取 $phi$ 的值，且 $u in C^(2,gamma)(overline(Omega))$，则 $u in C^(4,alpha)(overline(Omega))$，并有只依赖于区域、$alpha$、$gamma$ 以及 $g$ 与 $phi$ 的相应范数的先验估计。
]
#proof[
先由位移差商得到切向二阶导数的 $C^(2,theta)$ 估计；结合切向二阶导数的一致正下界，主部在边界附近一致椭圆。再用法向正则性恢复法向导数的估计，最后两次应用局部到整体的拼接引理，把正则性由 $C^(2,gamma)$ 依次提升到 $C^(3,alpha)$ 与 $C^(4,alpha)$。
]

== 移动边界热方程、移动平面法与周期通道滑移流

设 $s : bb(R) -> bb(R)$，$T > 0$，考虑随时间移动的一维区域 $0 < x < s(t)$。

#definition[移动边界时空区域][
开区域 $Omega(s,T) = lr(\{ (x,t) | 0 < t < T, 0 < x < s(t) \})$，闭柱体 $overline(Omega)(s,T) = lr(\{ (x,t) | t in [0,T], 0 <= x <= s(t) \})$。抛物边界由 $t = 0$、$x = 0$ 与 $x = s(t)$ 三部分组成；只含 $t = 0$ 与 $x = s(t)$ 的部分称为右下抛物边界。
]

当 $s$ 在 $[0,T]$ 上连续时闭柱体紧致；区域随右边界曲线单调变化，开区域与其抛物边界不交。在一维区间 $[0,a]$ 上，若 $f(0) <= f(x)$ 对一切 $x in [0,a]$ 成立且 $f$ 在 $0$ 处有右导数，则该右导数非负；若 $f_1(0) = f_2(0)$ 且 $f_1 <= f_2$，则 $f_1$ 在 $0$ 处的右导数不超过 $f_2$ 的右导数。内点处限制在 $[0,a]$ 上的导数与通常导数一致，迭代的二阶导数亦然。

#lemma[移动边界的通量恒等式][
设 $s(0) = 0$，$s > 0$ 于 $(0,T]$，$u$ 在闭柱体上连续且 $u(s(t),t) = 0$。若 $u_t = u_(x x)$ 在开区域内成立且 $u_t$ 连续到移动边界，则 $ integral_0^(s(t)) u_t(x,t) dif x $ 由 $u_x$ 在区间两端点的取值给出。
]
#proof[对 $t mapsto integral_0^(s(t)) u(x,t) dif x$ 用 Leibniz 法则，移动边界项因 $u$ 在其上消失而消去；再把热方程在 $[0,s(t)]$ 上积分即可，全程无需把 $u$ 延拓到柱体之外。]

#theorem[移动边界柱体上的极值原理][
设 $u$ 在闭柱体上连续，在开区域内关于时间可微、关于空间二阶连续可微，并满足 $u_t <= u_(x x)$。若 $u <= M$ 在抛物边界上成立，则 $u <= M$ 在闭柱体上成立。超解的对偶结论、相应的比较原理与唯一性同样成立。
]
#proof[若 $u - M$ 在内部取正的最大值，则在该点时间导数非负而二阶空间导数非正，与严格化的下解条件矛盾；在 $x = 0$ 处改用法向导数的符号条件，即得法向边值情形的结论。]

移动平面法用超平面反射 $R(x) = x - 2 (chevron.l x - c, e chevron.r - mu) e$（$norm(e) = 1$）研究球内的解。反射是等距同构，保持 Laplacian 不变并使沿 $e$ 的方向导数变号；当 $mu >= 0$ 时它把球内高于高度 $mu$ 的点映回球内，由此得到球冠上的比较。球面点 $x_0$ 处，若 $u$ 在球内为正、在球面上为零，则一切外向方向导数非正；若 $x_0$ 又是 $u$ 的临界点，则 $D^2 u(x_0)$ 的秩不超过一且沿外法向非正。

#theorem[球上的 Gidas–Ni–Nirenberg 定理][
设 $E$ 为有限维实内积空间，$R > 0$，$u$ 在闭球上二阶连续可微，在球内严格为正，在球面上为零，并在球内满足 $- Delta u = f_1(u) + f_2(u)$，其中 $f_1$ 单调不减、$f_2$ 单调不增。则 $u$ 关于球心径向对称，且沿径向严格递减，即 $D u(x)(x - c) < 0$ 对 $x != c$ 成立。
]
#proof[将反射平面从球面一侧移向球心，在球冠上对 $u$ 与其反射作比较，由极值原理排除差值的正最大值，直到平面到达球心；关于所有方向反射的不变性给出径向对称，边界上的单调性与 Hessian 的秩一结构给出严格递减。]

#corollary[区间、全空间与轴对称情形][
一维时上述结论化为：区间 $(a,b)$ 上的正解满足 $u(a+b-x) = u(x)$，在 $(a, (a+b)/2)$ 上严格递增，中点为临界点。在 $bb(R)^N$ 上，严格正且衰减的 $C^2$ 解 $- Delta phi + phi = lambda (phi - W)_+$（$lambda > 0$，$W > 0$）关于其唯一全局最大点径向对称并严格递减。在 $bb(R)^4$ 中，把子午面上的函数除以柱面半径提升到四维，有 $Delta_(bb(R)^4)(psi(y_3, r)/r) = Delta_(bb(R)^2) psi(y_3, r)/r$（$r > 0$）；有界、全局 $alpha$-Hölder 且衰减的非负解若在轴外二阶连续可微并满足同一正部方程，则轴上的奇性可去，解为 $C^(2,alpha)$ 并径向对称。
]

设通道为 $bb(R) times [-1,1]$，水平方向以 $2 pi L$ 为周期，胞腔 $Omega_L = (0, 2 pi L) times (-1,1)$，速度 $u = (u_1,u_2)$、压力 $q$、粘性 $mu > 0$、滑移系数 $Xi = (xi_-, xi_+)$。Navier 滑移条件要求壁面不可穿透，并在 $x_2 = plus.minus 1$ 上给出 $mu partial_2 u_1 = xi_(plus.minus) u_1$。分析工具是垂直方向 $[-1,1]$ 上的正弦、余弦标准正交基及其 Parseval 恒等式，以及水平方向的 Fourier 系数 $hat(f)_n(y)$（波数 $n/L$）：水平求导与差商分别对应乘子 $i n/L$ 与 $(e^(i n h slash L) - 1)/h$，后者的模长不超过 $abs(n/L)$。

#theorem[周期通道 Navier 滑移流的整体适定性][
对任意 $L > 0$、$mu > 0$ 与 $Xi in bb(R)^2$，二维不可压 Navier–Stokes 方程在周期通道上的初值问题存在整体强解；解唯一，并保持初值的奇偶反射对称性与零水平均值。此外存在只依赖 $(L, mu, Xi)$ 的 $delta_0 > 0$ 与 $C > 0$，使周期 $H^2$ 范数不超过 $delta_0$ 的初值所对应的解满足 $ sup_(t >= 0) norm(u(t))_(H^2(Omega_L)) <= C norm(u_0)_(H^2(Omega_L)) $。
]
#proof[在周期胞腔上分部积分，压力梯度与不可穿透无散场正交，对流项与自身的内积为零；用周期 $H^2 arrow.r.hook L^infinity$ 嵌入、迹插值不等式与 Young 不等式控制非线性项，并以有限个紧支无散模态的 Poincaré 不等式吸收耗散。线性 Stokes–Navier 滑移系统的梯度、水平二阶导数与涡量梯度估计给出完整的周期 $H^2$ 控制，Gronwall 型论证即闭合小数据估计与唯一性。]

沿解对时间求导还可得到时间导数的 $L^2$ 范数被 $H^2$ 范数二次控制，以及 $L^2$ 能量的线性增长估计。零滑移时 $u(t,x) = e^(- mu pi^2 t) (c cos(pi x_2), 0)$、$q = 0$ 是显式的整体解；同时粘性为正这一条件不可省去，$mu < 0$ 时不存在这样的正阈值与常数对。

== 非局部能量、Neumann 抛物演化与抛物 Hölder 正则性

设 $E$ 为有限维实内积空间，$d = dim_R E$，$Omega subset E$。给定视界 $delta$，非局部相互作用环带为 $Omega_delta = Omega^c inter B_delta(partial Omega)$，扩张区域为 $tilde(Omega)_delta = Omega union Omega_delta$。环带与 $Omega$ 不交，有界性与 Borel 可测性分别由 $Omega$ 继承，一维区间的环带与扩张区域有显式表达式。

对径向核 $gamma$ 与 $delta > 0$，扩散型缩放核取 $gamma_delta^("diff")(r) = delta^(-(d + 2)) gamma(r \/ delta)$，对流型缩放核取 $gamma_delta^("conv")(r) = delta^(-(d + 1)) gamma(r \/ delta)$，二者在 $r > delta$ 处均为零。归一化扩散核要求 $gamma >= 0$、在 $r > 1$ 处为零、在 $[0, 1]$ 上非增，并满足 $integral_(B_1) gamma(norm(s)) norm(s)^2 dif s = 1$；归一化对流核带参数 $eta > 0$，满足 $integral_(B_1) gamma(norm(s)) norm(s) dif s = d \/ eta$。若 $gamma_("conv")(r) = (r \/ eta) gamma_("diff")(r)$，则两种缩放核逐点对应。核的 Borel 可测性、乘积可测性以及内部阈值处的正性保证由它们诱导的算子良定。

#definition[体积约束非局部能量空间][$S_delta(Omega)$ 是 $L^2(tilde(Omega)_delta)$ 中在环带 $Omega_delta$ 上几乎处处为零且非局部能量有限的函数全体，其上配以对称双线性型
$ cal(E)_(delta, gamma)(u, v) = integral_(E times E) gamma_delta^("diff")(norm(y - x)) (u(y) - u(x)) (v(y) - v(x)) dif x dif y $
当 $gamma >= 0$ 时有 $cal(E)_(delta, gamma)(u, u) >= 0$。]

#theorem[非局部 Poincaré 不等式与 Hilbert 完备性][设 $E$ 非平凡，$Omega$ 为有界 Borel 集，$delta > 0$，$gamma$ 为归一化扩散核。则存在常数 $C > 0$ 使 $norm(u)_(L^2(Omega))^2 <= C cal(E)_(delta, gamma)(u, u)$，故能量型正定；$S_delta(Omega)$ 关于该双线性型诱导的内积是完备的实 Hilbert 空间，且到 $L^2(tilde(Omega)_delta)$ 与 $L^2(Omega)$ 的自然嵌入连续。]

#proof[在环带上几乎处处为零把能量化为区域内部的非局部差分积分，核的归一化与区域的有界性给出强制性。完备性则由 $L^2$ 的完备性以及能量范数控制 $L^2$ 范数得到。]

维数假设是尖锐的：零维空间上零核合法，却存在能量为零的非零元；在无界域 $Omega = bb(R)$ 上不存在正的 Poincaré 常数。一维核 $gamma(r) = frac(3, 2)$（$abs(r) <= 1$）与 $gamma(r) = frac(3, 2) abs(r)$（$abs(r) <= 1$）分别是归一化扩散核与 $eta = 1$ 的归一化对流核，区间 $(frac(1, 4), frac(3, 4))$ 的示性函数给出 $S_(frac(1, 2))((0, 1))$ 的非零元，而常数函数因不满足外部体积约束被排除。

转向 Neumann 边值问题。设 $Omega subset E$ 开，$a_lambda(u, v) = lr(chevron.l nabla u, nabla v chevron.r)_(L^2) + lambda lr(chevron.l u, v chevron.r)_(L^2)$ 为 $W^(1, 2)(Omega)$ 上的移位 Neumann 型。当 $lambda > 0$ 时它以 $lambda$ 与 $1$ 的较小者为强制常数，故相应的变分问题唯一可解。

#theorem[Neumann 拉普拉斯算子的压缩半群与谱分解][对每个 $lambda > 0$，弱 Neumann 预解式 $R_2(lambda) : L^2(Omega) -> L^2(Omega)$ 连续；由 $u = R_2(1) g$ 时取 $u - g$ 定义的 $Delta_(N, 2)$ 生成 $L^2(Omega)$ 上的压缩 $C_0$-半群。当 $Omega$ 的测度有限且 $1 <= p < infinity$ 时，同一算子在 $L^p(Omega)$ 上生成压缩半群，并在 $L^p$–$L^q$ 对偶下 $p$ 侧半群的伴随恰为 $q$ 侧半群。若 $Omega subset bb(R)^N$ 光滑有界，则存在可数正交归一特征基 $b_i$ 与非负特征值 $mu_i$，使
$ sum_i mu_i lr(chevron.l u, b_i chevron.r) lr(chevron.l v, b_i chevron.r) = lr(chevron.l nabla u, nabla v chevron.r)_(L^2) . $]

#proof[强制性给出预解式的有界性，耗散性与稠定性经 Yosida 逼近产生压缩半群。$L^p$ 情形来自正、对称、次马尔可夫算子在有限测度空间上的 $L^p$ 压缩性。光滑有界域上的 Rellich–Kondrachov 紧性给出紧预解式，谱分解随之成立。]

设 $Omega subset bb(R)^N$ 光滑有界，$T > 0$，$kappa > 0$，$u_0 in W^(1, 2)(Omega)$，$h in L^2(0, T; L^2(Omega))$。称 $u$ 为强意义下的线性 Neumann 抛物解，若 $u in C^0([0, T]; W^(1, 2)(Omega))$，$u' in L^2(0, T; L^2(Omega))$，$u(0) = u_0$，且对几乎处处的 $t$ 与一切 $v in W^(1, 2)(Omega)$ 有 $kappa lr(chevron.l nabla u(t), nabla v chevron.r) = lr(chevron.l h(t) - u'(t), v chevron.r)$。

#theorem[线性 Neumann 抛物方程的适定性][在上述假设下存在唯一的强意义解，并且对每个 $t in [0, T]$ 有能量恒等式
$ frac(kappa, 2) norm(u(t))_(L^2)^2 + integral_0^t norm(nabla u(s))_(L^2)^2 dif s = frac(kappa, 2) norm(u_0)_(L^2)^2 + integral_0^t lr(chevron.l h(s), u(s) chevron.r) dif s . $]

#proof[在 Neumann 特征基上作 Galerkin 逼近，由抛物能量估计得一致界，再用 Rellich–Kondrachov 紧性与弱紧性取极限。唯一性由同一恒等式作用于两个解之差得到。]

以 $(u - c)^+$ 作检验函数可得上水平集能量恒等式，于是若 $u_0 <= c$ 且在 $lr(\{ x | u(s)(x) > c \})$ 上 $h(s) <= 0$，则 $(u(t) - c)^+ = 0$。更一般地，Bochner–Sobolev 意义下的 Lipschitz 原函数链式法则给出 $t$ 映射到 $integral_Omega Phi(u(t))$ 的绝对连续性及其几乎处处的导数；强意义解还可提升为弱热解。

#theorem[平面非线性双曲 Goursat 问题的唯一性][设 $H$ 对后三个变量满足局部 Lipschitz 条件。若两个 $C^2$ 解定义在包含 $[a, b] times [c, d]$ 的开集上，并在特征线段 $lr(\{ a \}) times [c, d]$ 与 $[a, b] times lr(\{ c \})$ 上相同，则二者在整个矩形上相等；围绕内部或边界基点的对称情形同样成立。]

#proof[在带指数权重的 Bielecki 范数下把方程写成第二类 Volterra 型积分方程，局部 Lipschitz 条件给出压缩，从而由 Gronwall 型估计得到唯一性。]

最后考虑抛物 Hölder 空间中的非线性项。设 $F(x, z, p, R)$ 光滑，$alpha in (0, 1]$，$w$ 属于抛物 $C^(2, alpha)$ 空间，记其空间 2-射流为 $"jet" w = (x, w, nabla w, D^2 w)$。在参考函数 $P$ 与初值 $u_0$ 的 2-射流管邻域内，截断 Nemytskii 残差算子 $N(w)$ 逐点等于 $F$ 在该射流处的取值减去线性化部分，并在 $w = 0$ 处退化为参考残差。

#theorem[截断 Nemytskii 算子的压缩估计][在 $0 < tau <= 1$ 上，$N$ 是 $alpha$-Hölder 范数下的压缩算子，其压缩常数由 $F$ 的各阶射流偏导在管上的一致界与 Lipschitz 界控制；若扰动 $w$ 的范数不超过管半径，则 $"jet"(P + w)$ 始终落在管内，且 $N(w)$ 在初值时间片上为零。]

#proof[沿射流空间中的线段作 Hadamard 型基本定理线性化，用管内一阶与二阶导数的一致界以及 Hölder 范数的乘法估计逐项控制积分表示。]

抛物 2-射流的增量满足抛物尺度的 $alpha$-Hölder 估计，空间平移拉回不增大范数，空间差商与射流映射可交换；一致有界的抛物 $C^(2, alpha)$ 序列有子列极限，且沿射流线段对称化的主矩阵保持一致抛物性。

== 非局部多孔介质方程、非局部弥散方程与归一化 p-Laplace 方程

多孔介质型方程的非线性由带符号幂函数给出。设 $m>0$，令 $Phi_m(x) = abs(x)^(m-1) x$。它是奇函数、严格递增且对乘法封闭，并诱导实直线上的保序同构与同胚，其逆为 $Phi_(m^(-1))$。以水平截断 $u_k^+ = max(u-k, 0)$ 与 $u_k^- = max(k-u, 0)$ 构造的凸原函数
$ integral_Q^P (Phi_m(R) - Phi_m(Q))_+ dif R $
满足两侧的多项式型等价估计，相应的 Cozzi 换位子不等式在 $m>=1$ 时对任意水平成立，并在截断被钳制的情形给出强制性。

#definition[对称 Lévy 核与非局部弥散算子][设 $J: bb(R) -> bb(R)$ 可测、非负、偶，且 $integral_(-1)^1 y^2 J(y) dif y < infinity$、$integral_(abs(y)>=1) J(y) dif y < infinity$；称 $J$ 非平凡，若 $integral_(bb(R)) min(y^2, 1) J(y) dif y > 0$。对 $delta>0$ 令
$ cal(D)_(J, delta)[u](x) = integral_(abs(y) >= delta) (u(x-y) - u(x)) J(y) dif y $
并以对称二阶差分定义内层算子 $cal(D)_J^(< r)$、以尾积分定义外层算子 $cal(D)_J^(>= r)$，主值算子为 $cal(D)_J = cal(D)_J^(< 1) + cal(D)_J^(>= 1)$。]

高斯核 $pi^(-1/2) e^(-y^2)$ 与分数阶核 $abs(y)^(-(1+2s))$（$0<s<1$）都是非平凡的对称 Lévy 核，而零核与奇核 $y$ 不满足上述条件。

#theorem[主值收敛与尺度不变性][设 $u$ 有界可测，且在某邻域 $[x-eta, x+eta]$ 上为 $C^2$。则
$ lim_(delta -> 0^+) cal(D)_(J, delta)[u](x) = cal(D)_J[u](x) $
且对任意 $r>0$ 有 $cal(D)_J[u](x) = cal(D)_J^(< r)[u](x) + cal(D)_J^(>= r)[u](x)$；若 $J in L^1(bb(R))$，则 $cal(D)_J[u](x) = integral_(bb(R)) (u(x-y) - u(x)) J(y) dif y$。]

#proof[在 $[-1,1]$ 上把积分写成二阶差分形式并作 Taylor 展开，尾积分由 $J$ 的可积性控制，再应用控制收敛定理。]

该算子在接触点处单调：若 $u_1 <= u_2$ 且 $u_1(x) = u_2(x)$，则 $cal(D)_J[u_1](x) <= cal(D)_J[u_2](x)$。对任意对称 Lévy 核，还存在光滑、偶、在 $+infinity$ 处强制、全局 Lipschitz 且二阶导有界的次可加慢增长障碍函数，其增长率由 $J$ 的尾积分决定。

考虑反应—弥散方程 $partial_t u - cal(D)_J[u] - tilde(f)(u) = 0$，其中 $tilde(f)(s) = f(max(0, min(1, s)))$。黏性下解与上解按局部极值处的检验函数不等式定义；逐点满足方程的经典函数自动是黏性解，下解的逐点最大值仍为下解，在 $f(0)=0$ 时从下方截断到 $0$ 保持下解性质，上解在 $f(1)=0$ 时从上方截断到 $1$。上半松弛极限与下半松弛极限分别保持下解与上解性质，非空一致有界族的上确界的上半连续包络仍是下解，下确界的下半连续包络仍是上解。

#theorem[Cauchy 问题][设 $J$ 为对称非负 Lévy 核，$f$ 在 $[0,1]$ 上 Lipschitz 且 $f(0)=f(1)=0$，$u_0: bb(R) -> [0,1]$ 连续。则存在唯一的全局连续黏性解 $u$ 满足 $u(0, x) = u_0$；它保持初值的序、空间平移与时间平移，且 $u(t,x) in [0,1]$。若 $u_0 <= v_0$，则相应解满足 $u <= v$；若 $u_0(x) <= v_0(x) + delta$，则 $u(t,x) <= v(t,x) + delta e^(L_f t)$。]

#proof[存在性由局部障碍函数与 Perron 方法给出：包络稳定性与比较原理排除 Perron 解在内部同时是下解与上解的极端情形，从而得到连续解；唯一性是全空间比较原理的直接推论。]

#theorem[行波解与发端速度][设 $J$ 非平凡，$f$ 在 $[0,1]$ 上 Lipschitz，$f(0)=f(1)=0$ 且在 $(0,1)$ 上为正。则存在最小速度 $c_*>0$，使对每个 $c >= c_*$ 存在从 $1$ 到 $0$ 的反单调行波黏性解，而 $c<c_*$ 时不存在；每个行波解的波形连续。若初值在某半直线上有正下界，则解以正速度侵入：对任意 $lambda in (0,1)$ 与 $X in bb(R)$，存在 $T$ 使 $t >= T$ 时 $u(t,x) > lambda$ 对一切 $x >= X$ 成立。]

#proof[先由光滑障碍与截断构造行波上解并沿空间平移取上确界得到临界速度，再用 Helly 选择原理与半松弛极限稳定性得到极限波形，最后以发端速度的正下界和比较原理排除低于最小速度的行波。]

归一化 $p(x)$-Laplace 方程是非局部理论的有限维对照。设 $n>=2$，临界可积指数为 $beta_*(n,t) = -1 + frac(n-2, 2(n-1)) (t-1)$，次临界区域在 $n<=2$ 时为全区域，在 $n>=3$ 时由 $p(x) < 3 + frac(2, n-2)$ 刻画。

#definition[归一化 $p(x)$-Laplace 算子][设 $E$ 为有限维实内积空间，$p>1$。归一化 $p$-Laplace 算子为
$ -Delta_p^N v = -Delta v - (p-2) frac(lr(chevron.l D^2 v D v, D v chevron.r), norm(D v)^2) $
在梯度为零处取 Crandall–Lions 的上半连续包络 $F_p^*$ 与下半连续包络 $(F_p)_* = -F_p^*(-q, -X)$；变量指数情形逐点以 $p(x)$ 代入。黏性解为同时为上解与下解的连续函数。]

该算子在 $p>1$ 时退化椭圆，经典 $C^2$ 解必为黏性解。例如 $u(x) = frac(1,2) norm(x)^2$ 是 $bb(R)^2$ 上 $-Delta_3^N u = -3$ 的黏性解。记 $sigma_2(M)$ 为带符号的第二初等对称不变量，则 $sigma_2(M) = frac(1,2)(norm(M)_F^2 - op("tr") M^2)$，并有联系 $sigma_2(D^2 v)$、$norm(D^2 v D v)^2$ 与 $Delta_infinity v Delta v$ 的 Hessian–梯度不等式。同心球上的反向 Hölder 自改进与指数为 $frac(2n, n+1)$ 的向量值 Sobolev–Poincaré 振荡不等式给出所需的先验积分；$sigma_2(D F)$ 的散界型分部积分公式及其 Cauchy–Schwarz 吸收不等式与弱 $L^2$ 连续性使这些估计在弱极限下稳定。

#theorem[正则化方程的可解性与梯度估计][设 $B = B(z,R)$，$epsilon>0$，$p$ 局部有界、Lipschitz 且 $1 < t_- <= p(x) <= t_+$。则方程
$ -Delta v - (p(x)-2) frac(Delta_infinity v, norm(D v)^2 + epsilon) + v = g $
在 $B$ 上有经典解，光滑于 $B$ 且连续到边界；当 $norm(g)_(L^infinity(B)) <= M$ 时，其梯度满足与 $epsilon in (0,1]$ 及球心无关的内部 $L^infinity$ 与 $C^(0,alpha)$ 估计。]

#proof[方程的一致椭圆性给出经典 Dirichlet 可解性；梯度估计由 $sigma_2$ 恒等式、Sobolev–Poincaré 不等式与反向 Hölder 自改进经 Moser 迭代得到。]

相应的 $-Delta_(p(x))^N v + v = h$ 在有界开集上满足黏性比较原理，故边值相同的连续解唯一，而有界性假设是尖锐的。

== 单相 Stefan 自由边界问题与 Ornstein–Uhlenbeck 权空间

一维因果高斯热核定义为
$ K(x, sigma) = cases((4 pi sigma)^(-1/2) exp(- x^2 / (4 sigma)) & "若" sigma > 0, 0 & "若" sigma <= 0), $
其空间导数为 $K_x(x, sigma) = - x / (2 sigma) K(x, sigma)$ 与 $K_(x x)(x, sigma) = (x^2 / (4 sigma^2) - (2 sigma)^(-1)) K(x, sigma)$（$sigma <= 0$ 时均取零）。在 $sigma = 0$ 处的截断使得对每个 $x != 0$，函数 $tau |-> K(x, tau)$ 在整个 $bb(R)$ 上可微并满足 $partial_tau K = K_(x x)$；在 $sigma_0 > 0$ 处，$K$、$K_x$、$K_(x x)$ 关于 $(x, sigma)$ 联合连续。

#theorem[热核的一致估计与跳跃积分][若 $x != 0$，则对一切 $sigma$ 有 $K(x, sigma) <= (sqrt(pi) abs(x))^(-1)$；对每个 $delta > 0$，$K$、$abs(K_x)$、$abs(K_(x x))$ 在 $abs(x) >= delta$、$sigma in bb(R)$ 上一致有界。若 $sigma > 0$，则
  $ abs(K_x(x, sigma)) <= M / (4 sqrt(pi) sqrt(sigma)) quad (abs(x) <= M sigma), quad abs(K_(x x)(x, sigma)) <= 1 / (2 sqrt(pi) sigma sqrt(sigma)), $
  $ integral_(-infinity)^infinity abs(K_x(z, sigma)) dif z = 1 / sqrt(pi sigma). $
  对 $h > 0$ 与 $0 < d_0 <= d$，有
  $ 0 <= integral_0^d (-2 K_x(h, sigma)) dif sigma <= 1, quad 1 - integral_0^d (-2 K_x(h, sigma)) dif sigma <= h / sqrt(pi d_0). $]

归一化高斯 $rho(y) = (4 pi)^(-N/2) exp(- norm(y)^2 / 4)$ 与 $bb(R)^N$ 上的单位时间热核一致，它处处为正、任意阶光滑且总积分为 $1$。

#definition[高斯权空间][对 $theta in bb(R)$，$X_theta$ 是 $bb(R)^N$ 上满足
  $ norm(f)_theta = op("sup")_(y in bb(R)^N) exp(theta norm(y)^2 / 4) abs(f(y)) < infinity $
  的连续函数所成的 Banach 空间。]

当 $theta_1 <= theta_2$ 时有连续线性嵌入 $X_(theta_2) arrow.r.hook X_(theta_1)$；当 $theta > 0$ 时积分是 $X_theta$ 上的连续线性泛函，且 $rho in X_theta$（$theta <= 1$）。因此 $P f = (integral f) rho$ 与 $Q = I - P$ 是 $X_theta$ 上的连续线性投影，并满足 $norm(P) <= theta^(-N/2)$。所需的积分恒等式为
$ (4 pi b)^(-N/2) integral_(bb(R)^N) exp(- norm(y - omega x)^2 / (4 b) - gamma norm(x)^2 / 4) dif x = D^(-N/2) exp(- gamma norm(y)^2 / (4 D)), quad D = omega^2 + gamma b, $
其中 $b, gamma > 0$；特别地 $integral rho^q dif y = (4 pi)^(-N(q-1)/2) q^(-N/2)$。

#definition[单相 Stefan 自由边界问题][设 $alpha, beta, k > 0$，$T_"m" in bb(R)$，$s_0 > 0$，初值 $T_0$ 定义在 $[0, s_0]$ 上，边界热流 $q$ 在 $[0, infinity)$ 上分段连续。记
  $ overline(Omega)_s = lr(\{ (x, t) in bb(R)^2 | t >= 0, 0 <= x <= s(t) \}), quad Omega_s = lr(\{ (x, t) in bb(R)^2 | t > 0, 0 < x < s(t) \}). $
  称 $(T, s)$ 为古典解，若 $s(0) = s_0$，$T$ 在 $Omega_s$ 上满足 $T_t = alpha T_(x x)$，并且 $T(x, 0) = T_0(x)$，$T_x(0, t) = - q(t) / k$，$T(s(t), t) = T_"m"$，$dot(s)(t) = - beta T_x(s(t), t)$，其中最后一个导数取界面内侧的极限。]

相应的总焓为 $H(t) = (k / alpha) integral_0^(s(t)) (T(x, t) - T_"m") dif x + (k / beta) s(t)$。沿曲线 $gamma$、带密度 $mu$ 的因果单层热位势为
$ S[gamma, mu](x, t) = integral_0^T K(x - gamma(tau), t - tau) mu(tau) dif tau. $
若 $abs(gamma) <= Gamma$、$abs(mu) <= M$，则当 $x > Gamma$ 时 $abs(S[gamma, mu](x, t)) <= (T M / sqrt(pi)) / (x - Gamma)$；在曲线之外它是 $C^(2, 1)$ 的并满足热方程。

#lemma[单层位势的法向导数跳跃][设 $gamma$ 在 $[0, T]$ 上 Lipschitz，$mu$ 在 $[0, T]$ 上可测有界，$t_0 in (0, T]$ 且 $mu$ 在 $t_0$ 处连续。记直接值 $V(t_0) = integral_0^T K_x(gamma(t_0) - gamma(tau), t_0 - tau) mu(tau) dif tau$。则当 $(x, t)$ 从 $x > gamma(t)$ 一侧趋于 $(gamma(t_0), t_0)$ 时 $S_x(x, t) -> V(t_0) - mu(t_0) / 2$，从 $x < gamma(t)$ 一侧趋于时 $S_x(x, t) -> V(t_0) + mu(t_0) / 2$。]

在归一化参数 $alpha = beta = k = 1$、$T_"m" = 0$ 下，温度可写成 $u = U_0 + 2 S[0, q] + S[s, v] + S[-s, v]$，其中 $U_0$ 是偶延拓初值的 Cauchy 热位势。自由边界由界面梯度密度 $v$ 给出：$s(t) = s_0 - integral_0^t v(tau) dif tau$；$v$ 在 $[0, T]$ 上连续，在 $0$ 处取初值在 $s_0$ 处的导数，并满足曲线上的 Volterra 积分方程 $v(t) = 2 u_x(s(t), t)$（直接值意义下）。这样的解对使 $u$ 在外部区域 $x >= s(t)$ 上恒为零。若 $u_0 >= 0$、$q >= 0$，则 $u >= 0$、$v <= 0$、$s >= s_0$；若 $abs(u_0') <= G$ 且 $0 <= q <= B$，则 $abs(v(t)) <= op("max")(G, op("max")(B, 0))$，该界与时域长度无关。相应的不动点算子 $Phi$ 满足：若 $w_1 = w_2$ 于 $[0, t_s]$，$abs(w_1 - w_2) <= D$ 于 $[t_s, t]$，$0 < t - t_s <= 1$，则
$ abs(Phi w_1 (t) - Phi w_2 (t)) <= C sqrt(t - t_s) D, $
其中 $C$ 只依赖于数据。由此得到有限时域上的唯一性，并可沿嵌套时域延拓为整体解。

#theorem[Cannon–Fasano–Primicerio 全局古典适定性][设 $alpha, beta, k > 0$，$T_"m" in bb(R)$，$s_0 > 0$，$T_0 in C^1([0, s_0])$ 满足 $T_0 >= T_"m"$ 且 $T_0(s_0) = T_"m"$，$q$ 在 $[0, infinity)$ 上分段连续、非负且有上界。则单相 Stefan 问题存在唯一的古典解 $(T, s)$，并且 $T >= T_"m"$，$s$ 单调不减，$H(t) - H(0) = integral_0^t q(tau) dif tau$。若 $q$ 连续且 $0 <= q <= Q$，则还有 $dot(H)(t) = q(t)$ 以及 $s(t)$ 的线性上界。]

#proof[先用仿射变换把参数化为 $alpha = beta = k = 1$、$T_"m" = 0$。把温度写成上述层位势并令自由边界满足 $s(t) = s_0 - integral_0^t v$，问题化为关于 $v$ 的 Volterra 积分方程。抛物超解的极小原理与线性障碍函数给出 $v$ 的一致界，使解可以逐步延拓到任意长的时域；平方根型压缩估计给出有限时域上的唯一性；严格单调比较（以倾斜正弦函数为障碍）则把唯一性带回一般参数。]

上述定性结论的来源是弯曲时空板 $S_(t_1, t_2) = lr(\{ (x, t) | t in [t_1, t_2], 0 <= x <= s(t) \})$ 上的抛物极小原理：当 $s$ 连续时该板是紧的，并且在其上可以对带移动上界的积分求导。由极小原理得到 $T >= T_"m"$，进而界面梯度 $T_x(s(t)^-, t) <= 0$，界面速度 $dot(s)(t) >= 0$，故 $s(t) >= s_0$。在零热流与常值熔点初值的情形，这一单调性连同焓守恒说明平衡解是唯一的。

以 $s(t) = s_0 + c t$（$c >= 0$）为界面的指数行波 $T = T_"m" + (alpha / beta) (exp(c / alpha (s_0 + c t - x)) - 1)$ 是古典解，其边界热流为 $q(t) = (k c / beta) exp(c / alpha (s_0 + c t))$；$c = 0$ 时退化为平衡解。反之，若 $T_0(s_0) != T_"m"$，或常负热流 $q equiv -1$，则不存在整体古典解，这说明初值相容性与热流非负性不可省去。

== 半线性热方程的抛物容量方法与过去历史空间

设 $E$ 为有限维实内积空间，记其维数为 $N$。考虑 $(0, infinity) times E$ 上的非齐次半线性热方程
$ partial_t u - Delta_x u = abs(u)^p + w(x) , $
其中 $p > 1$，$w in L^1_"loc"(E)$。抛物容量方法的基本思想是用精心选取的截断函数检验弱解，并把非线性项与导数项逐点化为只含截断函数的容量泛函，再通过伸缩使这些容量趋于零。

#definition[检验函数、弱解与容量泛函][
设 $phi : bb(R) times E -> bb(R)$ 连续、紧支于 $(0, infinity) times E$，并且对时间变量一次连续可微、对空间变量二次连续可微；这样的 $phi$ 称为抛物检验函数。称 $u in L^p_"loc"((0, infinity) times E)$ 为方程的整体弱解，若对每个抛物检验函数都成立由分部积分得到的积分恒等式。记 $p' = p/(p-1)$。对时间型函数 $eta$ 与空间型函数 $phi$ 令
$ I_0(eta) = integral_0^infinity eta(t) dif t , quad I_1(eta) = integral_0^infinity abs(eta'(t))^(p') eta(t)^(-(p' - 1)) dif t , $
$ K_0(phi) = integral_E phi(x) dif x , quad K_2(phi) = integral_E abs(Delta phi(x))^(p') phi(x)^(-(p' - 1)) dif x . $
对一般的抛物检验函数，用同样的逐点表达式在 $(0, infinity) times E$ 上积分，分别得到时间容量 $J_1$ 与空间容量 $J_2$。
]

#lemma[可分离的容量估计][
设 $u$ 为整体弱解，$eta$ 非负且一次连续可微，$phi$ 非负、紧支且二次连续可微，并满足 $I_0(eta) > 0$、$I_1(eta) < infinity$、$K_2(phi) < infinity$。则
$ integral_E w(x) phi(x) dif x <= J_1(eta times.o phi) + J_2(eta times.o phi) = I_1(eta) K_0(phi) + I_0(eta) K_2(phi) . $
]
#proof[
把 $eta times.o phi$ 作为检验函数代入弱解定义，对非线性项与两个导数项分别使用 Young 不等式。当容量有限时，时间导数与空间 Laplace 算子在 $phi = 0$ 的集合上几乎处处为零，逐点估计因此不产生奇性。两个乘积分解则由 Fubini 定理直接得到。
]

#theorem[正质量不存在性][
设 $w in L^1(E)$ 且 $integral_E w(x) dif x > 0$。若 $N <= 2$ 且 $p > 1$，或 $N >= 3$ 且 $1 < p <= N/(N-2)$，则方程在 $(0, infinity) times E$ 上没有整体弱解。特别地，对任意维数与任意 $p > 1$，常数正强迫 $w equiv c > 0$ 时都没有整体弱解。
]
#proof[
取支撑在 $(1, 2)$ 内的光滑非负时间截断，作幂次与伸缩 $eta_T(t) = eta(t/T)^k$，则 $I_0(eta_T)$ 与 $T$ 成正比，而当 $p' < k$ 时 $I_1(eta_T) = C_eta T^(1 - p')$。次临界情形取代数径向截断 $theta_R(x) = xi(norm(x)^2/R^2)^k$，其空间质量与空间容量分别按 $R^N$ 与 $R^(N - 2p')$ 伸缩；临界情形改用对数径向截断，其空间容量满足
$ K_2(overline(theta)_R) <= C_1 op("ln")(R)^(1 - p') + C_2 op("ln")(R)^(1 - 2p') . $
适当选取 $R$ 随 $T$ 增长，可使可分离容量估计右端的两项同时趋于零，于是 $integral_E w(x) theta_R(x) dif x <= 0$，与 $theta_R$ 在原点附近恒为 $1$ 及 $w$ 的正质量矛盾。
]

#remark[稳态桥与解的见证][
若 $v in C^2(E)$ 几乎处处满足 $-Delta v = abs(v)^p + w$，则 $u(t, x) = v(x)$ 是整体弱解；这是 Green 第二恒等式的直接推论。由此得到若干见证：零函数对应 $w equiv 0$；常数 $c^(1/p)$ 对应常值负强迫 $w equiv -c$；紧支光滑鼓包给出具有严格负总质量的紧支强迫的稳态解。反之，当 $N >= 3$ 且 $p > N/(N-2)$ 时，径向剖面 $(1 + norm(x)^2)^(-(N-2)/2)$ 的小倍数给出具有正总质量的强迫的正稳态整体弱解，说明阈值 $N/(N-2)$ 是尖锐的。此外，$w equiv 0$ 时常数 $1$ 不是解，而 $w >= 0$ 且不几乎处处为零时零函数不是解。
]

带记忆的粘弹性模型需要另一类加权函数空间。设 $H$ 为复 Hilbert 空间，$g$ 为指数记忆核：它在 $[0, infinity)$ 上连续且非负，在 $(0, infinity)$ 上可积且一次连续可微，其导数以某个 $kappa_1 > 0$ 为速率指数衰减。零核满足同一组条件，但此时所得空间退化为零空间，说明核的非平凡性是必要的。

#definition[加权过去历史空间][
在 $(0, infinity)$ 上赋予密度 $g$ 的测度，定义
$ L^2_g(bb(R)^+; H) = L^2((0, infinity), g(s) dif s; H) , quad lr(chevron.l eta, zeta chevron.r)_g = integral_0^infinity g(s) lr(chevron.l eta(s), zeta(s) chevron.r)_H dif s . $
常值嵌入 $v mapsto (s mapsto v)$ 与记忆积分算子 $eta mapsto integral_0^infinity g(s) eta(s) dif s$ 都是有界线性算子，二者的范数均不超过 $sqrt(integral_0^infinity g(s) dif s)$，并且互为伴随。
]

#theorem[过去历史原函数算子][
设 $g$ 为衰减率 $kappa_1 > 0$ 的指数记忆核。映射 $cal(P) zeta (s) = integral_0^s zeta(tau) dif tau$ 定义了 $L^2_g(bb(R)^+; H)$ 上的有界单射，满足 $norm(cal(P) zeta)_g <= (2/kappa_1) norm(zeta)_g$，其值域在该空间中稠密。进一步有能量恒等式
$ op("Re") lr(chevron.l zeta, cal(P) zeta chevron.r)_g = 1/2 integral_0^infinity (-g'(s)) norm(cal(P) zeta (s))^2 dif s , $
从而 $kappa_1/2 norm(cal(P) zeta)_g^2 <= op("Re") lr(chevron.l zeta, cal(P) zeta chevron.r)_g$。对常值历史还有边界配对恒等式
$ lr(chevron.l s mapsto v, zeta chevron.r)_g = integral_0^infinity (-g'(s)) lr(chevron.l v, cal(P) zeta (s) chevron.r)_H dif s , $
其绝对值不超过 $sqrt(g(0)) sqrt(integral_0^infinity (-g'(s)) norm(cal(P) zeta (s))^2 dif s) norm(v)_H$。
]
#proof[
在 $g(s) > 0$ 处 Lebesgue 测度关于加权测度绝对连续，故原函数几乎处处有定义，算子范数界由指数衰减与 Fubini 定理得到。稠密性通过用紧支历史逼近任意元素并对其求原函数得到。能量恒等式由分部积分以及支撑端点处的边界项消失得到，强制性则直接来自指数衰减条件；边界配对估计是同一恒等式与 Cauchy--Schwarz 不等式的推论。
]

与上述两个主题相关的还有两部分准备。其一是拟线性二阶抛物算子
$ F(x, t, z, p, R) = sum_(i, j) a_(i j)(x, t, z, p) R_(i j) + b(x, t, z, p) $
关于对称 Hessian 变量 $R$ 的凹性与凸性条件，它构成非线性抛物正则性与极大延拓的谓词基础。其二是在光滑有界区域上把内点处与展平边界处的参数拟解局部化，得到余项的显式分解以及 $C^(1/2, 1/4)$ 抛物 Hölder 空间中的交换子估计与系数冻结估计。

== 周期色散方程、周期光栅边值问题与二维趋化方程

设 $T>0$。周期函数上的积分演算由分部积分及其高阶形式支配。

#lemma[周期分部积分][若 $f,g$ 均为 $T$-周期的 $C^1$ 实函数，则
$ integral_0^T f'(x) dif x = 0, quad integral_0^T f(x) g'(x) dif x = - integral_0^T f'(x) g(x) dif x. $]

#proof[周期性与连续性使端点项相消；把一个导数移到另一因子上时符号改变，对各阶导数反复施行即得高阶形式。]

由此可得各种消失型恒等式：$integral_0^T f^n f' dif x = 0$，$integral_0^T f^((k)) f^((k+1)) dif x = 0$，以及对 $C^3$ 的周期函数
$ integral_0^T (f')^2 f''' dif x = -2 integral_0^T f' (f'')^2 dif x, quad integral_0^T f f'' f''' dif x = -frac(1,2) integral_0^T f' (f'')^2 dif x. $
若 $G(s,x)$ 对参数与空间变量均连续可微，则可在周期积分号下对参数求导；特别地，当参数导数是某个周期函数的空间导数时，积分与参数无关。

一维环面上的显式 Sobolev 嵌入给出点值控制。

#theorem[周期 Sobolev 不等式][对 $mu>0$ 与任意 $C^1$ 的 $T$-周期函数 $f$，有
$ f(x)^2 <= lr((frac(1,T) + frac(1,sqrt(mu)))) integral_0^T lr((f(y)^2 + mu f'(y)^2)) dif y. $
对 $C^2$ 的周期函数，$abs(f(x))$ 由 $integral_0^T (f^2 + (f'')^2) dif y$ 线性控制。]

#proof[由周期情形下的基本定理与 Cauchy--Schwarz 不等式分别估计函数的增量与均值，再对 $f^2$ 与 $f'$ 平方加权即得。]

利用一阶方程的周期格林函数，可以显式构造色散算子的预解式。设 $zeta in bb(C)$ 且 $op("Re") zeta != 0$，令
$ (zeta - partial_x)^(-1) f (x) = frac(e^(zeta x), 1 - e^(-zeta T)) integral_x^(x+T) e^(-zeta y) f(y) dif y. $
它是 $T$-周期函数，求导得 $u' = zeta u - f$，并且把 $C^n$ 的周期函数映为 $C^(n+1)$ 的周期函数。取 $r = 1/sqrt(mu)$ 并复合 $r$ 与 $-r$ 两侧的一阶预解式，得到 Helmholtz 逆 $(1 - mu partial_x^2)^(-1)$；它满足 $u - mu u'' = f$，在周期 $C^2$ 解中唯一，并提升两阶正则性。同理由四次因式分解可得 $(1 + partial_x^4)^(-1)$，它提升四阶正则性且解唯一。这些预解式在周期有界连续函数空间上有界，故通量算子 $partial_x (1 - mu partial_x^2)^(-1)$ 与 $partial_x (1 + partial_x^4)^(-1)$ 是有界线性算子。预解式与参数的光滑依赖使光滑化自举成为可能，由此得到整体解。

#theorem[正则化色散方程的整体周期解][设 $mu>0$，$T>0$，$F$ 为光滑通量。对任意光滑的 $T$-周期初值 $u_0$，方程
$ (1 - mu partial_x^2) u_t + partial_x (F(u)) = 0 $
存在对所有时间光滑的空间周期解；对四阶方程 $(1 + partial_x^4) u_t + partial_x (F(u)) = 0$ 结论同样成立。]

#proof[把方程写成 $u_t = -P(F(u))$，其中 $P$ 为有界通量算子；在周期连续函数空间上用压缩映射得到局部解，再用预解式的光滑化效应逐阶提升空间正则性并延拓到任意长时间。]

空间常值解保持不变；对 Benjamin--Bona--Mahony 方程取 $u_0 = cos x$ 可得非平凡的非定常整体解。另有中心平衡点附近的可逆二阶自治方程 $w'' = G(w,w')$ 的小振幅实解析周期解存在性，其线性化满足 $partial_w G(0,0) = -omega^2$，$omega != 0$。

下面转向周期光栅。设周期为 $Lambda>0$，准动量为 $alpha$，波数为 $kappa$。第 $n$ 阶准周期切向波数为 $alpha_n = alpha + frac(2 pi, Lambda) n$，相应的 Rayleigh 纵向波数在 $abs(alpha_n) <= abs(kappa)$ 时为 $beta_n = sqrt(kappa^2 - alpha_n^2)$，否则为 $beta_n = i sqrt(alpha_n^2 - kappa^2)$，恒满足 $beta_n^2 = kappa^2 - alpha_n^2$。对 $u in H^(1/2)$，外域 Rayleigh 展开为
$ U(x,y) = sum_(n in bb(Z)) u_n e^(i alpha_n x + i beta_n (y-h)). $

#definition[外域 Dirichlet--Neumann 算子][外域 Dirichlet--Neumann 算子 $T : H^(1/2) -> H^(-1/2)$ 以 $i beta_n$ 为 Fourier 乘子，相应的边界形式为
$ b(u,v) = Lambda sum_(n in bb(Z)) (-i beta_n) u_n overline(v_n). $]

#proof[由色散关系可直接验证 $0 <= op("Re")(-i beta_n)$，即该形式实部非负；虚部恰为 $-Lambda sum_n op("Re")(beta_n) abs(u_n)^2$，即辐射损耗。]

展开式在上半平面光滑，逐项可求导并逐点满足 $Delta U + kappa^2 U = 0$；水平切片与 $e^(-i alpha_n x)$ 配对恢复 $Lambda u_n e^(i beta_n (y-h))$，因而给出 Parseval 恒等式、一致切片估计与切片唯一性。若所有传播模式消失，则展开式及其一阶偏导随高度指数衰减。截断胞腔 $Omega_h = lr(\{ (x,y) in bb(R)^2 | 0 < x < Lambda, f(x) < y < h \})$ 上的准周期 Sobolev 空间 $H^1_("qp")(Omega_h)$ 取光滑准周期核心函数的闭包；竖直方向的带状 Poincaré 不等式使全范数由梯度的 $L^2$ 范数控制，值映射 $H^1_("qp") arrow.r.hook L^2(Omega_h)$ 紧。配合 Green 恒等式、顶边界迹与外域形式，得到 Gårding--Fredholm 可解性。

#theorem[周期光栅边值问题的适定性][设 $Lambda>0$，$f$ 为 $C^2$ 的 $Lambda$-周期轮廓且 $f<h$，$kappa>0$，$alpha in bb(R)$。对任意顶边界数据 $rho in H^(-1/2)$，齐次 Dirichlet 条件下的准周期 Helmholtz 边值问题在 $H^1_("qp")(Omega_h)$ 中存在唯一变分解。]

#proof[齐次问题中取检验函数为解本身，由带状 Poincaré 不等式与外域形式的 accretivity 得解为零；存在性则由 Gårding 不等式与紧嵌入给出 Fredholm 择一，再由唯一性消去核。]

解可准周期地延拓到多个胞腔并与外域展开在 $y=h$ 处粘合，从而在内部实解析，并沿轮廓连续；经剪切坐标 $(x,y) mapsto (x,y-f(x))$ 拉平边界后可得 $W^(2,2)$ 边界正则性。

最后考虑平面上的抛物--椭圆 Patlak--Keller--Segel 方程组
$ partial_t n = Delta n - nabla dot (n nabla c), quad (-Delta) c = n. $
其趋化漂移核为 $-(2 pi norm(x)^2)^(-1) x$，$nabla c(x) = -(2 pi)^(-1) integral (x-y)/norm(x-y)^2 n(y) dif y$。热核散度算子满足 $abs(e^(tau Delta) op("div") F (x)) <= (4 pi tau^(3/2))^(-1) norm(F)_(L^1)$。Wei 的对称化热漂移核
$ K_sigma(u,v) = frac(lr(chevron.l p_sigma(u) u - p_sigma(v) v, u - v chevron.r), norm(u-v)^2) $
（对角线上取零）满足 $abs(K_sigma(u,v)) <= (2 pi sigma)^(-1)$，并有以 $frac(3,2)(p_sigma(u)+p_sigma(v))$ 为主的逐点下界；它使热散度趋化通量可写成二重积分，并在非负温和解上关于 $(tau,sigma,x)$ 联合连续。温和解在弱 $L^1$ 意义下连续，且当 $t -> 0^+$ 时 $p_(s-t) * n_t -> p_s * n_0$。

#theorem[临界质量二分性][对任意几乎处处非负的可积初值 $n_0$，存在极大非负温和解 $(T^*,n)$。总质量守恒，且 $t mapsto (p_(s-t) * n_t)(z)$ 在 $(0,min(s,T^*))$ 上单调并可微。进一步地，
$ T^* = infinity quad arrow.l.r.double quad integral n_0 dif x <= 8 pi. $
若初值质量严格大于 $8 pi$，则 $T^* < infinity$。]

#proof[极大解由局部存在性与延拓唯一性拼接而成。单调性不等式来自对称化核的下界与质量守恒：它给出超临界质量下某个二阶矩量的有限时间爆破，而次临界与临界质量下则给出整体存在性。]

零初值的唯一极大解为恒零解；质量恰为 $8 pi$ 的高斯初值 $8 pi p_1$ 亦有整体非负解。

== 周期哈密顿–雅可比方程、平面位势与拟线性发展方程

设 $d >= 1$。称 $u : bb(R)^d -> bb(R)$ 格周期，如果它对 $bb(Z)^d$ 的平移不变。基本立方体 $Q = [0,1)^d$ 上的积分与 $d$ 维环面上的 Haar 积分相等，$L^p$ 半范数亦然。

#definition[周期半凹函数][
称格周期函数 $u$ 是常数为 $C$ 的半凹函数，如果对任意 $x, y in bb(R)^d$ 都有
$ u(x+y) + u(x-y) - 2u(x) <= C norm(y)^2 $。
]

这一条件与插值形式 $t u(x_1) + (1-t) u(x_2) - t(1-t) C norm(x_1 - x_2)^2 <= u(t x_1 + (1-t) x_2)$ 等价，二者只相差一个因子 $2$。

#theorem[半凹函数的自动正则性][
连续的周期半凹函数自动是全局 Lipschitz 的，Lipschitz 常数可取 $sqrt(d) max(C,0)/2$；它的每个坐标偏导数在 $Q$ 的内部具有有界变差，全变差不超过 $2 d max(C,0)$。
]

#proof[先沿坐标方向对二阶差分作归纳，得到差商的一致界，再由周期性与紧性过渡到任意两点；变差估计则由分布导数的界求和得到。]

光滑磨光保持周期性与半凹性，其梯度在 $L^1(Q)$ 中收敛；分部积分与前向差商的 $L^1$ 梯度逼近同样成立。

设 $H : bb(R)^d -> bb(R)$ 连续，记 $H^*$ 为其 Legendre–Fenchel 共轭。若 $H$ 凸且在无穷远处强制，则 $H^*$ 满足线性下界 $R norm(q) - M <= H^*(q)$，对凸的有限值 $H$ 还有 $H^(**) = H$。给定初值 $g$ 与 $t > 0$，Hopf–Lax 算子定义为
$ S_t g (x) = inf_(H^*(q) < infinity) lr(( g(x - t q) + t H^*(q) )) $。

#theorem[周期粘性解的 Hopf–Lax 表示][
设 $H$ 凸，$g$ 为 Lipschitz 的格周期函数。则 $S_t g$ 是方程 $partial_t u + H(nabla u) = 0$ 的粘性解，它保持格周期性、Lipschitz 常数与周期半凹性，并满足动态规划律 $S_(t+s) g = S_t (S_s g)$。任何以 $g$ 为初值的连续周期粘性解都与 $S_t g$ 重合。
]

#proof[由 $H^*$ 的强制性与线性下界可知定义中的下确界在与 $x, t$ 无关的闭球上达到，由此验证动态规划律。唯一性来自 Crandall–Lions 比较原理。]

周期抛物方程方面，守恒型输运伴随方程在每个时空薄板上有唯一的周期经典解，并有一致的 $L^infinity$ 界、$L^2(Q)$ 能量恒等式与梯度耗散估计，正向与反向问题互为时间反演。

在平面位势论中，对 $f in L^p(B_1)$（$1 < p < infinity$），单位圆盘的 Green 势 $z mapsto integral_(B_1) G_D(z,w) f(w) dif w$ 在闭单位圆盘上连续；在闭圆盘上连续、在去心圆盘上调和且在圆周上为零的函数恒为零。平面流函数 $phi$ 通过 $u = (partial_1 phi, -partial_0 phi)$ 给出无散速度场，其涡度为 $-Delta phi$。

#theorem[二维涡度输运][
设 $(u,p)$ 是开集 $Omega subset bb(R)^2$ 上不可压 Navier–Stokes 方程的经典解，记 $omega = op("curl")_2 u$。则在相应的光滑性假设下
$ (partial_t + u dot nabla) omega = nu Delta omega $。
]

#proof[平面中标量旋度与梯度场相消，压力项在取旋度后消失；涡度拉伸项因二维性恒为零，剩下的只是对流项与粘性项的交换。]

非定常 Taylor–Green 涡给出显式的整体经典解，其涡度在原点处非零。三维中则存在无散而旋度处处非零的向量场，它不能由平面流函数的提升表示。

多原子动理学在相空间 $bb(R)^d times bb(R)^l$ 上进行，$l$ 是内能自由度数。双温度麦克斯韦分布为 $M(v, eta) = n G_(u, Lambda/m)(v) G_(0, Theta/m)(eta)$，其中 $G_(u,sigma)$ 是均值为 $u$、方差为 $sigma$ 的高斯密度，其质量、一阶矩与两个二阶矩分别为 $n$、$n u$ 与 $d n Lambda$、$l n Theta$。速度方向的线性 Fokker–Planck 算子为
$ cal(L)_v f = sigma sum_(i=1)^d partial_(v_i) lr(( (v_i - u_i) f + sigma partial_(v_i) f )) $，
它保持质量，内能方向有相应的算子与矩恒等式。

#theorem[熵耗散不等式][
设 $f$ 是满足相应正则性条件的正密度，$sigma > 0$。则
$ integral cal(L)_v f log f = d integral f - sigma I_v(f) <= sigma^(-1) integral norm(v - u')^2 f - d integral f $，
其中 $I_v(f) = integral sum_i (partial_(v_i) f)^2 / f$ 是速度 Fisher 信息；内能方向有同样的不等式及其变体。单组分情形下总耗散非正，取等号当且仅当 $f$ 是麦克斯韦分布且两个温度相等。
]

#proof[对 $f log f$ 作分部积分并配方即得第一行；再由平移的 Cramér–Rao 不等式得到耗散界。等号要求得分函数处处为零，而得分函数消失的密度只能是麦克斯韦分布。]

多调和算子方面，设 $n >= 3$ 为奇数且 $2m > n$，则 $(-Delta)^m$ 的基本解为 $K_(m,n)(x) = c_(m,n) norm(x)^(2m-n)$，其中
$ c_(m,n)^(-1) = (-1)^(m-1) lr(( product_(j=0)^(m-2) (2m - n - 2j)(2m - 2 - 2j) )) n (n-2) abs(B_1) $。
对任意 $C^(2m)$ 紧支检验函数 $phi$ 有 $ integral (-1)^m Delta^m phi(x) K_(m,n)(x) dif x = phi(0) $，相应的卷积势对带权可积源连续，并在分布意义下满足多调和方程。分布意义下 $m$ 次多调和且具有次数 $d$ 的多项式增长的连续函数必为次数不超过 $d$ 的多项式，证明基于 Pizzetti 球面平均恒等式与逐阶降阶论证。

最后考虑拟线性发展方程。设 $X, Y$ 为实 Hilbert 空间，$iota : Y -> X$ 为连续线性单射，$S : Y -> X$ 为拓扑线性同构，$A_Y(u)$ 为无界算子 $A(u)$ 在 $Y$ 中的部分。方程为
$ frac(d, dif t)(iota u)(t) + A(u(t)) u(t) = iota(f(u(t))), quad u(0) = u_0 $。
假设 (A1) 要求 $A(u)$ 在有界球上生成增长率一致的强连续半群；(A2) 要求 $iota y$ 属于 $A(u)$ 的定义域，且 $A_Y(u)$ 在球上 Lipschitz 地依赖于 $u$；(A3) 要求以 $S$ 共轭后只多出一个有界交换子；(A4) 要求 $f$ 在两个范数下局部 Lipschitz。

#theorem[拟线性发展方程的局部与最大适定性][
在 (A1)–(A4) 下，对每个 $u_0 in Y$ 存在最大存在时间 $T_"max" in (0, infinity]$ 与唯一的经典解 $u : [0, T_"max") -> Y$；若 $T_"max" < infinity$，则 $norm(u(t)) -> infinity$；解关于初值连续依赖。若解在每个有限时间区间上有一致先验界，则解整体存在。
]

#proof[冻结系数半群给出分段常值近似，Steklov 平均与冻结半群步链在 $X$ 与 $Y$ 上收敛为非自治线性发展族，Duhamel 恒等式把它化为 Volterra 不动点方程，由此得到局部存在性与稳定性；解的拼接与唯一性给出最大流。]

条件 (A4) 不可省去：一维例子 $f(u) = 2 sqrt(abs(u))$ 满足其余假设，却同时有 $u = 0$ 与 $u = t^2$ 两个解。

== 一维标量守恒律的变分解、熵解与分析工具

设 $f : bb(R) -> bb(R)$ 是 $C^2$ 严格凸通量，允许 $f''$ 在孤立点处为零，并假设 $f'$ 在 $plus.minus infinity$ 处分别趋于 $plus.minus infinity$。对这样的通量，可在 $[-R, R]$ 之外用与 $f$、$f'$、$f''$ 相接的三次多项式延拓，得到仍为 $C^2$ 严格凸的超线性通量；它在 $[-R, R]$ 上与 $f$ 及其导数一致，导数严格递增。于是 $f'$ 是 $bb(R)$ 上的同胚，记其逆为 $(f')^(-1)$，Legendre–Fenchel 共轭显式地写作
$ f^(*)(v) = v (f')^(-1)(v) - f((f')^(-1)(v)) $
且满足 Fenchel–Young 不等式 $u v - f(u) <= f^(*)(v)$，等号当且仅当 $u = (f')^(-1)(v)$。共轭 $f^(*)$ 属于 $C^1(bb(R))$，导数为 $(f')^(-1)$，严格凸并且有超线性仿射下界。

以下记 $L = f^(*)$。给定局部可积的初值 $u_0$ 及其原函数 $U_0(y) = integral_0^y u_0(s) dif s$（当 $abs(u_0) <= M$ 时它是 $M$-Lipschitz 的），变分解由下述极小问题给出。

#definition[Lax–Oleinik 变分公式][对 $t > 0$ 与 $x in bb(R)$，置
$ G(t, x, y) = U_0(y) + t L((x - y)/t) $。
定义值函数 $U(t, x) = op("inf")_(y in bb(R)) G(t, x, y)$、极小点集 $Y(t, x) = lr(\{ y in bb(R) | G(t, x, y) = U(t, x) \})$ 以及极小足点 $y_-(t, x) = op("inf") Y(t, x)$，并令
$ u_("LO")(t, x) = L'((x - y_-(t, x))/t) $。]

极小问题由下面的非交叉性质控制。

#lemma[极小点的非交叉性与直线特征][设 $L$ 严格凸且 $t > 0$。若 $x_1 < x_2$，而 $y_1$、$y_2$ 分别是 $G(t, x_1, dot.c)$ 与 $G(t, x_2, dot.c)$ 的极小点，则 $y_1 <= y_2$。因此 $x |-> y_-(t, x)$ 单调不减，且除至多可数个 $x$ 外极小点唯一。进一步，若 $y^*$ 是 $G(T, x, dot.c)$ 的极小点而 $0 < t < T$，则 $y^*$ 是 $G(t, xi(t), dot.c)$ 在
$ xi(t) = y^* + (t/T)(x - y^*) $
处的唯一极小点，从而 $u_("LO")(t, xi(t)) = u_("LO")(T, x)$。]

#proof[严格凸性使极小点关于 $x$ 保序；沿极小点作二阶变分可知中间时刻的极小点唯一，故后向特征是直线。]

此外，$U$ 在 $(0, infinity) times bb(R)$ 上联合连续，极小点在唯一时上半连续；若 $U_0$ 是 $M$-Lipschitz 的，则 $abs(u_("LO")(t, x)) <= M$。当 $x |-> f'(u_("LO")(T, x))$ 连续时，后向特征映射 $xi(x, T; t) = x - (T - t) f'(u_("LO")(T, x))$ 连续且单调不减。

熵不等式先在有限极小包络上验证，再取极限。

#theorem[有限极小包络的熵不等式][设 $f$ 是 $C^2$ 超线性通量且处处 $f'' > 0$，$y_0 < dots < y_n$，$c_i in bb(R)$，并令
$ U_S(t, x) = op("min")_(0 <= i <= n) (c_i + t f^(*)((x - y_i)/t)), quad u_S(t, x) = (f^(*))'((x - y_(i^*(t, x)))/t) $，
其中 $i^*(t, x)$ 是达到极小的最小指标。则对任意 $C^2$ 凸熵对 $(eta, q)$（$eta'' >= 0$，$q' = eta' f'$）与任意非负的 $phi in C_c^infinity((0, infinity) times bb(R))$，有
$ integral.double (eta(u_S) partial_t phi + q(u_S) partial_x phi) dif t dif x >= 0 $。]

#proof[包络由有限多个光滑分支组成，相邻两组分支之间的分界面是 Lipschitz 曲线。在每个分支内部用移动边界的 Leibniz 法则分部积分，熵等式使内部项消失；界面处向下跳跃满足 Rankine–Hugoniot 条件，凸熵的耗散项非负。再对 $eta_delta(u) = sqrt((u - k)^2 + delta^2)$ 令 $delta -> 0$，即得 Kružkov 熵不等式。]

取均匀网格上的有限极小逼近并令网格加密，极小点集在几乎处处收缩为单点，由此得到 Lax–Oleinik 解的 Kružkov 不等式；对仅有严格凸性的通量，再以 $f_m(u) = f(u) + (m + 1)^(-1) u^2$ 逼近并令 $m -> infinity$。

#theorem[熵解的存在唯一性与变分解的识别][设 $f$ 是严格凸的 $C^2$ 超线性通量，$u_0 in L^infinity(bb(R))$ 且几乎处处 $abs(u_0) <= M$。则上述变分解是 $partial_t u + partial_x (f(u)) = 0$ 的整体 Kružkov 熵解，属于 $C([0, infinity); L^1_("loc")(bb(R)))$ 且 $abs(u) <= M$；反之，具有同一初值的任何一维熵解与它几乎处处相等。]

#proof[熵不等式由有限极小逼近与网格极限给出，$L^1_("loc")$ 迹连续性来自变分公式在 $t -> 0$ 时的稳定性；唯一性则由一维 Kružkov 熵解的比较论证得到。]

作为最简单的例子，取 Burgers 通量 $f(u) = u^2/2$。

#example[无粘 Burgers 方程的中心稀疏波][对 $w_- < w_+$，令
$ w(t, x) = cases(w_- & "若" x <= w_- t, x/t & "若" w_- t < x <= w_+ t, w_+ & "否则") $，
则其空间导数在扇形区域 $w_- t < x < w_+ t$ 内为 $1/t$，在扇外为 $0$。光滑逼近取 $w_0(x) = (w_- + w_+)/2 + ((w_+ - w_-)/2) K_q integral_0^(epsilon x) (1 + y^2)^(-q) dif y$，其中 $K_q$ 是归一化常数。]

由特征线法，$w(t, x) = w_0(x_0(t, x))$，其中足点满足 $x_0 + t w_0(x_0) = x$；于是
$ partial_x w = w_0'(x_0)/(1 + t w_0'(x_0)), quad partial_t w = -w partial_x w $，
从而 $w$ 是 $partial_t w + w partial_x w = 0$ 的经典解，并且二至四阶空间导数都有显式公式；具有同一初值的有界 $C^1$ 经典解是唯一的。

#theorem[熵缺陷测度、初值 Young 测度迹与紧性][设 $f$ 是真非线性连续通量。则 $(0, infinity) times bb(R)$ 上一致有界的熵解列在 $L^1_("loc")$ 中相对紧；满足内部熵不等式的有界弱解在 $t -> 0$ 时具有有界的初值 Young 测度迹，且若该迹几乎处处等于 $delta_(u_0(x))$，则它是整体边界熵解。特别地，对局部 Lipschitz 的真非线性通量，满足内部熵不等式的有界弱 Cauchy 解本身就是整体边界熵解。]

#proof[Tartar 的交换关系把 Young 测度与所有熵—通量对的交换子约化为点质量，故测度退化为 Dirac；熵缺陷测度的局部尺度估计与 Vitali 覆盖给出紧性。零耗散判据则排除支撑在 $[-B, B]$、重心为 $u_0$ 而不退化为 $delta_(u_0)$ 的初始迹。]

余下的工具在别处使用，这里只列出其要点。记 $G(x) = (1/2) e^(-abs(x))$，$G'(x) = -(1/2) op("sgn")(x) e^(-abs(x))$。卷积 $f |-> G * f$ 与 $f |-> G' * f$ 是 $L^p(bb(R))$（$1 <= p <= infinity$）上的有界算子，范数不超过 $1$；$G * f$ 处处连续可微且导数为 $G' * f$，并保持质量。自伴性由 Fubini 定理给出，而在 $H^2(bb(R))$ 上有精确反演 $G * (u - u'') = u$ 与 $G' * (u - u'') = u'$，故每个 $f in L^2(bb(R))$ 有唯一的 $H^2$ 解 $w - w'' = f$。对指数权 $e^(-abs(x)/lambda)$（$lambda > 1$）与平移伸缩的 $op("sech")^2$ 权，$G$ 的作用有显式表达式及一致的上下界；对数多项式尺度 $lambda_c(t) = t^c / op("log") t$ 在 $c <= 1$ 时于任意尾部不可积，由此得到加权尾部的 $op("liminf")$ 消失判据。

在三维球 $B_rho$ 上，径向 Dirichlet 空间 $H^1_(0, "rad")(B_rho)$ 是 $H^1_0(B_rho)$ 中在所有线性等距变换下不变的闭子空间，因而是 Hilbert 空间；它连续嵌入 $L^2$、$L^4$ 与 $L^6$，且到 $L^2$ 的嵌入是紧的。对 $u in C^2(bb(R))$ 且 $u'(0) = 0$，径向提升 $U(x) = u(norm(x))$ 属于 $C^2(bb(R)^3)$，满足 $Delta U(0) = 3 u''(0)$，而在 $x != 0$ 处 $Delta U(x) = u''(norm(x)) + (2/norm(x)) u'(norm(x))$；若还有 $u(rho) = 0$，则 $U$ 给出 $H^1_(0, "rad")(B_rho)$ 中的元素并满足相应的弱散度公式。

最后，在时空柱 $Q_T = (0, T) times Omega$ 上，$L^2((0, T); H^1(Omega))$ 可按时间切片刻画：$u$ 具有空间弱梯度 $g$ 当且仅当对几乎处处的 $t$，切片属于 $W^(1, 2)(Omega)$ 且其梯度与 $g(t, dot.c)$ 一致。弱梯度几乎处处唯一，且对导数有界的 $f in C^1(bb(R))$，$f(u)$ 的弱梯度为 $f'(u) g$；带混合 Dirichlet 条件的子空间是它的闭子空间。

== 抽象双曲方程、半经典非线性 Schrödinger 方程与半线性热方程

设 $V$ 为实 Banach 空间，$H$ 为实 Hilbert 空间，$iota : V arrow.r.hook H$ 为连续单射且像稠密，于是 $V arrow.r.hook H arrow.r.hook V^*$ 构成 Gelfand 三元组。设 $a : V times V -> RR$ 为连续双线性型，$A$ 为由它诱导的算子，$rho > 0$。考虑 $(0, T)$ 上的抽象二阶双曲方程 $rho u''(t) + A u(t) = f(t)$。

#definition[弱解与强解][称 $(u, v)$ 为该方程在 $(0, T)$ 上、初值 $(u_0, u_1) in V times H$ 的正向弱解，若 $u in L^2(0, T; V)$，$v in L^2(0, T; H)$ 为 $iota(u)$ 的弱导数，$rho v' + A u = f$ 在 $V^*$ 中成立，并在 $t = 0$ 处取给定初值。若 $u in H^1(0, T; V) inter H^2(0, T; H)$ 且方程在 $H$ 中成立，则称 $(u, u', u'')$ 为强解。]

#theorem[Lions–Magenes 适定性][设 $V$ 可分且一致凸，双线性型满足 Gårding 强制条件 $alpha norm(x)_V^2 <= a(x, x) + lambda norm(iota x)_H^2$，其中 $alpha > 0$，$lambda >= 0$。若 $f in L^2(0, T; H) + H^1(0, T; V^*)$，则对给定的 $(u_0, u_1)$ 存在唯一正向弱解，且 $u in L^infinity(0, T; V)$、$v in L^infinity(0, T; H)$，并满足只依赖算子范数、$rho$、$alpha$、$lambda$ 与 $T$ 的能量稳定性界；若初值与外力满足一阶相容条件，则进一步存在唯一强解。]

证明思路是：Galerkin 逼近给出有限维常微分方程组的唯一 $C^2$ 解，一致的能量–Grönwall 估计给出逼近解的有界性，取弱极限即得解，而唯一性来自齐次问题的积分能量恒等式。时间反演把后向伴随弱解化归为正向情形，因而后向问题同样适定；正向强解与后向伴随弱解之间成立分部积分互反关系。若双线性型仿射地依赖于参数 $q in Q$，则强解映射 $q mapsto u(q)$ 是 Fréchet 可微的，其导数由线性化方程的弱解给出。

转向圆周上的半经典三次非线性 Schrödinger 方程。设 $H^s$ 为 $2 pi$-周期函数的 Sobolev 空间，$s > 1/2$。自由传播子 $S(t) = e^{i t (epsilon / 2) partial_(x x)}$ 在 $H^s$ 上是酉算子：它把第 $k$ 个 Fourier 系数乘以相应的相位，满足群律，关于 $t$ 强连续，并以 $i (epsilon / 2) partial_(x x)$ 为无穷小生成元。逐点复共轭是连续的实线性映射，三次非线性 $a mapsto abs(a)^2 a$ 局部 Lipschitz。

#lemma[乘积估计][若 $s >= 1$，则对 $a, b in H^s$ 有 $norm(a b)_(H^s) <= C(s) lr(( norm(a)_(H^1) norm(b)_(H^s) + norm(a)_(H^s) norm(b)_(H^1) ))$，其中 $C(s) = sqrt(2 * 4^s sum_(n in bb(Z)) (1 + abs(n))^(-2))$。一维周期情形还成立相应的 Gagliardo–Nirenberg 插值不等式。]

#theorem[局部温和解][设 $s > 1/2$。对任意 $u_0 in H^s$ 与耦合常数 $lambda$，存在只依赖 $abs(lambda)$、$s$ 与 $norm(u_0)_(H^s)$ 的时间 $T^* > 0$，使 Duhamel 积分方程 $u(t) = S(t) u_0 + integral_0^t S(t - s) lr(( lambda abs(u(s))^2 u(s) )) dif s$ 在 $C([0, T^*], H^s)$ 中有唯一解；相邻区间上的解可以粘合。]

证明只需把 Duhamel 算子限制在初值的小邻域上，由三次项的局部 Lipschitz 估计与乘积估计得到压缩映射。

再看全直线上的半线性热方程 $partial_t u - partial_(x x) u = F(t, x, u)$，其解有古典、弱（分布意义）与温和（常数变易公式）三种概念。热势算子保持常数、保序并保持闭区间不变，满足半群性质；对非负强迫的 Duhamel 势仍保序，对有界强迫有差值估计 $norm(w_f(t, x) - w_g(t, x)) <= M t$ 及其指数加权形式。桥接定理表明古典解是温和解、温和解是弱解，时间反演给出前向与后向抛物方程弱解之间的等价，行波拟设 $Theta(x - c t)$ 也有古典与弱意义下的对应。

#theorem[全局温和解的存在唯一与比较][设 $F$ 关于 $z$ 在 $[a, b]$ 上局部 Lipschitz 且在每个有限时间片上有界，初值 $u_0$ 可测并取值于 $[a, b]$。则存在唯一的取值于 $[a, b]$ 的全局温和解；若 $u_0 <= v_0$ 且两个反应项在 $[a, b]$ 上有序，则相应的解保持同样的次序。]

这由热势与 Duhamel 势的保序性、区间不变性和指数加权估计得到，并涵盖 Fisher–KPP 型反应 $u(1 - u)$ 的 $[0, 1]$-值解。去掉 Lipschitz 假设时唯一性失效：取 $F = 2 sqrt(abs(z))$ 与 $u_0 = 0$，零解与 $v(t, x) = "max"(t, 0)^2$ 同为全局温和解。此外，对有限维实内积空间中开集上的正 $C^2$ 函数成立 Quittner–Souplet 型二阶积分 Bernstein 不等式；对双稳反应项，行波导数在无穷远处消失，Fife–McLeod 型行波障碍给出与温和解的比较。

最后考虑 $(0, l)$ 上抛物方程与常微分方程的耦合系统 $partial_t x = a^2 partial_(z z) x + f_1(t, x, y)$，$dot(y) = c^2 y + f_2(t, x, y)$，$x(0, t) = x(l, t) = 0$。以梯度内积把 $H_0^1(0, l)$ 作成 Hilbert 空间，则 Dirichlet 正弦模态构成其标准正交基，Wirtinger 不等式 $norm(x)_(L^2) <= (l / pi) norm(x)$ 是最佳的，且 $norm(x)_(L^infinity) <= sqrt(l) norm(x)$。热半群在正弦基上是对角的，由模态 Laplace 关系可得一维椭圆 $H^2$ 正则性。

#theorem[耦合系统的适定性][设 $l > 0$，$a != 0$。若 $(f_1, f_2)$ 关于时间局部 Hölder、关于状态局部 Lipschitz，则每个初值 $(x_0, y_0) in H_0^1(0, l) times RR$ 都确定唯一的局部古典解；若强迫在每个紧区间上满足线性增长，或所有有限区间解保持一致有界，则解可延拓为 $[t_0, infinity)$ 上的全局古典解。]

证明是在 $H_0^1(0, l) times RR$ 中用常数变易公式作压缩映射得到温和解，再由 Hölder 强迫下 Duhamel 积分的 $C^1$ 正则性提升为古典解；能量估计与 Grönwall 不等式给出重叠区间上的唯一性以及线性增长下的先验界。温和解与古典解可以互相转化，并可在相邻区间上粘合。线性增长条件不可去掉：标量分量的强迫取二次增长时，解在有限时间内爆破。

== 反应扩散系统、定常 Navier–Stokes 方程与一维 Sturm–Liouville 谱

设 $Omega subset bb(R)^n$（$n >= 1$）为有界非空开集。若每个边界点附近存在把边界拉平为半空间的 $C^2$ 微分同胚，则称 $Omega$ 为有界 $C^2$ 区域；开球与有界开区间都是此类区域，有界 $C^{2,alpha}$ 区域也必如此。此时 $Omega$ 是正则开集，外法向量由局部图刻画且与图的选取无关。

在其上考虑弱耦合的 $m$ 分量反应扩散系统
$ partial_t u_i - d_i Delta u_i = F_i(x, u), quad u = 0 "on" partial Omega. $

#definition[容许反应与准正性][反应场 $F(x, z)$ 称为容许的，若存在 $alpha > 0$，使在每个状态盒 $abs(z_i) <= R$ 上，$F$ 关于 $x$ 为 $alpha$-Hölder 连续、关于 $z$ 为 Lipschitz 连续，且相应常数只依赖于 $R$。若对分量非负的 $z$ 及 $z_i = 0$ 恒有 $F_i(x, z) >= 0$，则称 $F$ 准正。]

容许反应在 $overline(Omega) times bb(R)^m$ 上联合连续，并在每个有界状态盒上一致有界；与逐分量截断 $z mapsto max(z_i, 0)$ 复合保持容许性与准正性。经典解关于时间区间单调，正时间平移仍是解。

平面上的奇异摄动问题为 $-epsilon^2 Delta u + b u = f$，在 $partial Omega$ 上取零边值；实解析边界可由周期参数化给出内法向领口坐标。

#proposition[奇异摄动边值问题的适定性][设 $Omega subset bb(R)^2$ 为有界开集，$epsilon > 0$，$b$ 连续且 $0 < c_b <= b <= C_b$。则该问题在 $H_0^1(Omega)$ 中存在唯一弱解；若 $b > 0$，则任意两个光滑经典解相等；光滑经典解与相应的弱解几乎处处一致。]

#proof[$b$ 的正下界给出双线性形式的强制性与连续性，由 Lax–Milgram 定理得到存在性与唯一性；经典解的唯一性来自极大值原理，光滑解经分部积分即为弱解。]

多孤波理论在伪度量空间 $X$ 中进行：给定波形 $Q_i$ 与调制参数 $gamma_i in G$，多孤波和 $sum_i gamma_i Q_i$ 在 $G$ 的对角作用下等变；参数集的像称为构型集。若参数组中不同指标的两两距离均不小于 $L$，则称其为 $L$-分离的；实直线上的算术级数给出非空的分离构型，常值构型则不是 $L$-分离的。群 $G$ 等距作用时，到轨道的距离下确界在 $G$ 下不变。

#theorem[管状 Lyapunov 判据][设 $phi$ 为 $X$ 上的连续实流，$S subset X$ 非空。若泛函 $W$ 在 $S$ 的 $r_0$-管上满足 $c d(u, S)^2 <= W(u)$（$c > 0$），在 $d(u, S) -> 0$ 时一致趋于零，且沿正向轨道非增，则 $S$ 是正向轨道稳定的。取 $S$ 为 $G$ 的轨道即得单个波形的轨道稳定性。]

#proof[若轨道离开 $S$ 的 $epsilon$-管，则 $W$ 在该处有正下界；由 $W$ 的单调性与它在 $S$ 附近的一致消失性，这和初值足够靠近 $S$ 矛盾。]

恒等流下任何非空子集都双向轨道稳定，而指数膨胀流下零平衡点不是正向轨道稳定的。

下面转向定常不可压 Navier–Stokes 方程。记 $H_0^1(Omega; bb(R)^d)$ 为零边值速度空间，散度为零的子空间记为 $V(Omega)$；零边值场的弱散度具有零均值。

#lemma[速度空间中的嵌入与紧性][设 $Omega subset bb(R)^d$ 为有界开集，$1 <= d <= 3$。则 $norm(u)_(L^2(Omega)) <= C norm(gradient u)_(L^2(Omega))$，嵌入 $H_0^1(Omega) arrow.r.hook L^6(Omega)$ 连续，且 $norm(u)_(L^3(Omega)) <= C sqrt(norm(u)_(L^2(Omega))) sqrt(norm(gradient u)_(L^2(Omega)))$。向量值情形有同样的 $L^6$ 嵌入与 $L^3$ 插值，而 $L^2$ 值嵌入 $H_0^1(Omega; bb(R)^d) -> L^2(Omega; bb(R)^d)$ 紧。]

对流项取 Temam 的反对称三线性形式 $b^*$，它满足 $b^*(w, v, v) = 0$，可由 $L^3$ 范数或 $L^2$–$H_0^1$ 插值范数控制；当 $v$ 无散时它与标准对流形式一致。全空间上的 Leray 投影符号为 $delta_(j k) - xi_j xi_k / norm(xi)^2$，它对称、零次齐次、与 $xi$ 横截且幂等；相应算子在 $L^2$ 上幂等、自伴且不扩张，并可延拓到 $1 < p < infinity$ 的 $L^p$。

#theorem[定常 Navier–Stokes 方程弱解的存在性][设 $Omega subset bb(R)^d$（$1 <= d <= 3$）为有界开集，$nu > 0$，$V_h$ 为 $H_0^1(Omega; bb(R)^d)$ 的完备子空间，$f$ 为其上的连续线性泛函。则方程 $nu (gradient u, gradient v) + b^*(u, u, v) = f(v)$ 在 $V_h$ 中有解，且 $norm(gradient u) <= nu^(-1) norm(f)_(V_h^*)$；$f = 0$ 时只有零解，无量纲参数 $M nu^(-2) norm(f)_(V_h^*) < 1$ 时解唯一。]

#proof[先由 Lax–Milgram 定理解出 Oseen–Picard 线性化步并得一致能量界；再由三线性形式的紧性估计与 Schaefer 不动点定理得到解。唯一性则将两个解相减，此时对流项因反对称性而消失。]

抽象地说，只需双线性形式 $A$ 为内积形式且 $b^*(w, v, v) = 0$；Oseen–Picard 步在有限维空间与 Hilbert 空间中唯一可解，并在小数据时给出压缩映射。反之，对任意 $nu > 0$ 都存在这样的抽象形式使解不唯一，故小数据条件不可去除。离散子空间上，离散 Stokes 算子与离散 Agmon 条件给出更精细的对流项估计，并在 inf–sup 条件下恢复压力。

最后考虑区间 $[0, ell]$（$ell > 0$）上的一维算子 $-d phi'' - b phi' = lambda phi$。Liouville 规范变换 $phi mapsto e^(b x/(2 d)) phi$（$d != 0$）消去一阶项，把方程化为自伴形式；Wronskian 的 Abel 恒等式给出初值唯一性与特征空间的单维性。

#theorem[一维对流扩散算子的谱][设 $ell > 0$，$d > 0$。在 Dirichlet 条件下，特征值恰为 $lambda_n = b^2/(4 d) + d n^2 pi^2 / ell^2$（$n >= 1$），相应特征函数为 $e^(-b x/(2 d)) sin(n pi x/ell)$；基态在 $(0, ell)$ 内严格为正，$n >= 2$ 的模态在 $(0, ell)$ 内变号。在外法向 Robin 条件 $phi(0) - sigma phi'(0) = phi(ell) + sigma phi'(ell) = 0$（$sigma > 0$）下，特征值严格为正，在每个区间 $(lambda_(n+1), lambda_(n+2))$ 中恰有一个，相应的激发态特征函数在 $(0, ell)$ 内变号。]

#proof[Dirichlet 情形由 Liouville 变换化为常系数方程，再由 Wronskian 的单调性排除其他谱点。Robin 情形用满足 $phi(0) = sigma$、$phi'(0) = 1$ 的射击解，其右端残差在相邻 Dirichlet 特征值处变号；加权 Wronskian 恒等式给出零点个数与根的唯一性。]

周期情形中，$b = 0$ 时 $2 pi$-周期特征值为 $d n^2$，正特征值的特征空间由 $cos(n x)$ 与 $sin(n x)$ 张成；$b != 0$ 时周期谱坍缩为 $lambda = 0$，特征函数为常数。$d = 0$ 时除平凡情形外没有 Dirichlet 与 Robin 特征值。

== 交通流模型、时变波动方程、环面椭圆算子与双分量 Degasperis–Procesi 方程组

#definition[钟形严格凹通量][设 $rho_"max" > 0$。区间 $[0, rho_"max"]$ 上的实函数 $f$ 称为钟形严格凹通量，如果 $f$ 在该区间上 Lipschitz 且严格凹，并且 $f(0) = f(rho_"max") = 0$。]

严格凹性与两端为零迫使 $f$ 在内部为正且只有一个峰。

#theorem[临界密度与对称化对合][设 $f$ 为钟形严格凹通量。则 $f$ 在 $[0, rho_"max"]$ 上有唯一极大点 $sigma$，并在 $[0, sigma]$ 上严格递增、在 $[sigma, rho_"max"]$ 上严格递减；因而对每个 $gamma in [0, f(sigma)]$，方程 $f(rho) = gamma$ 在这两段上各有唯一解，记作 $f_L^(-1)(gamma)$ 与 $f_R^(-1)(gamma)$。令
$ tau(rho) = cases(f_R^(-1)(f(rho)) & "若" rho <= sigma, f_L^(-1)(f(rho)) & "若" rho > sigma), $
则 $tau$ 是 $[0, rho_"max"]$ 上唯一满足 $f(tau(rho)) = f(rho)$ 的对合。]

入口道路的需求容量与出口道路的供给容量分别由 $D(rho) = cases(f(rho) & "若" rho <= sigma, f(sigma) & "否则")$ 与 $S(rho) = cases(f(sigma) & "若" rho <= sigma, f(rho) & "否则")$ 给出；给定初始密度与流量，入口处的波可容许边界状态按同一分支规则取为该密度本身或 $f_R^(-1)(gamma)$。

#example[Greenshields 通量][$f(rho) = u_"max" rho (1 - rho / rho_"max")$ 是钟形严格凹通量，其临界密度为 $rho_"max" / 2$，对称化对合为 $rho arrow.r.bar rho_"max" - rho$。]

设波速 $a : [0, infinity) -> (0, infinity)$ 为 $C^1$ 函数。在 $t < 0$ 上令 $tilde(a)(t) = a(0) exp(a'(0) t / a(0))$，则 $tilde(a)$ 是全直线上的 $C^1$ 函数，且在 $[0, infinity)$ 上与 $a$ 的导数一致。对实值函数 $g$ 记角频率 Fourier 变换 $hat(g)(xi) = integral_(-infinity)^infinity e^(- i x xi) g(x) dif x$；它与标准归一化变换只差常数因子，实值性表现为 Hermite 对称性，而对光滑紧支函数，它及其各阶导数按任意幂次快速衰减。固定 $xi$，考虑非自治频率方程
$ partial_t^2 w + tilde(a)(t)^2 xi^2 w = 0, quad w(0) = hat(u_0)(xi), quad partial_t w(0) = hat(u_1)(xi). $
它在整条实轴上有唯一解 $w(t, xi)$，且 $(t, xi) arrow.r.bar w(t, xi)$ 联合连续；初始能量尺度 $(norm(hat(u_1)(xi))^2 + tilde(a)(0)^2 xi^2 norm(hat(u_0)(xi))^2)^(1/2)$ 控制 $norm(partial_t w)$ 与 $norm(partial_t^2 w)$ 在任意紧区间上的上界，于是 $abs(xi)^k w$、$abs(xi)^k partial_t w$ 与 $abs(xi)^k partial_t^2 w$ 被某个 $L^1 inter L^2$ 函数一致控制。

#theorem[时变波速的波动方程][设 $u_0, u_1$ 为光滑紧支实值函数，令
$ u(t, x) = 1 / (2 pi) integral_(-infinity)^infinity e^(i x xi) w(t, xi) dif xi. $
则 $u in C^2(bb(R)^2)$，满足 $partial_t^2 u - tilde(a)(t)^2 partial_x^2 u = 0$，且 $u(0, x) = u_0(x)$、$partial_t u(0, x) = u_1(x)$；对每个 $k$，$x arrow.r.bar partial_x^k u(t, x)$ 属于 $L^2(bb(R))$ 并关于 $t$ 连续。]

#proof[快速衰减控制使反演积分及其对 $t$ 的两阶导数可以逐项求导，频率方程逐点成立即给出波动方程；初值由 Fourier 反演得到，而 $L^2$ 结论来自 Parseval 恒等式与紧区间上的一致控制。]

在 $bb(R)^N$ 上记 $D_j = - i partial_(x_j)$、$D^alpha = product_j D_j^(alpha_j)$，并考虑 $2 pi bb(Z)^N$-周期函数，其基本区域为 $(-pi, pi)^N$。Fourier 特征 $e^(i sum_j n_j x_j)$ 是 $D^alpha$ 的特征函数，特征值为 $n^alpha$；分部积分把导数转移到 Fourier 系数上，而 $D_j$、$D^alpha$ 都保持周期性并在 $L^2$ 中形式自伴。设 $m > 0$，算子 $A(D) = sum_(abs(alpha) = m) a_alpha D^alpha$ 的符号为 $A(xi) = sum_(abs(alpha) = m) a_alpha xi^alpha$；若存在 $c, C > 0$ 使
$ c abs(xi)^m <= A(xi) <= C abs(xi)^m quad (xi in bb(R)^N), $
则称 $A$ 为齐次椭圆算子。在正维数时此类算子的阶必为偶数，$-Delta = sum_j D_j^2$ 与 $sum_j D_j^(2k)$ 是其基本例子。以 Fourier 系数 $hat(g)(n)$ 定义环面 Sobolev 空间 $H^s(bb(T)^N)$ 与算子幂的定义域，则对 $tau >= 0$，
$ g in D(hat(A)^tau) arrow.l.r.double sum_(n in bb(Z)^N) A(n)^(2 tau) abs(hat(g)(n))^2 < infinity arrow.l.r.double g in H^(tau m)(bb(T)^N). $

#theorem[椭圆预解式的紧性][若 $abs(alpha) / m + N / (2m) < tau$，则 $D^alpha (hat(A) + I)^(-tau) : L^2(bb(T)^N) -> C(bb(T)^N)$ 是紧算子，其范数不超过 $((2 pi)^(-N) sum_(n in bb(Z)^N) abs(n^alpha)^2 (A(n) + 1)^(-2 tau))^(1/2)$。相应地，若 $k + N / 2 < s$，则 $H^s$ 中的函数是 $C^k$ 的且可逐项求导；一维时在临界指数 $tau = N / (2m)$ 处权不再可和，故该条件不可减弱。]

最后考虑双分量 Degasperis–Procesi 方程组。设 $m = u - u_(x x)$，其动量形式为
$ partial_t m + 3 m u_x + m_x u + rho rho_x = 0, quad partial_t rho + u rho_x + 2 u_x rho = 0. $
借助 Helmholtz 预解式 $(1 - partial_x^2)^(-1)$，它等价于非局部双曲形式
$ partial_t u + u u_x = F(u) + E(rho), quad partial_t rho + u rho_x + 2 u_x rho = 0, $
其中 $F(u) = - (3/2) partial_x (1 - partial_x^2)^(-1)(u^2)$，$E(rho) = - (1/2) partial_x (1 - partial_x^2)^(-1)(rho^2)$。两种表述的解在任意时间集上互相等价，且都对时间集的缩小稳定；任何非零初始密度都迫使速度场随时间演化，故常值对 $(0, rho_0)$ 不是解。在 $H^k(bb(R))$（$k >= 1$）中逐点乘法构成 Banach 代数，并且 $norm(u)_(L^infinity) <= norm(u)_(H^k)$，例如 $norm(u v)_(H^2) <= 5 norm(u)_(H^2) norm(v)_(H^2)$。预解式有物理空间核 $G(x) = (1/2) exp(-abs(x))$，其负导数核为 $(1/2) op("sgn")(x) exp(-abs(x))$，因而 $norm((1 - partial_x^2)^(-1) g)_(L^infinity) <= norm(g)_(L^infinity)$。结合一维 Gagliardo–Nirenberg 估计可得温和界
$ norm(F(u))_(H^3) <= 60 norm(u)_(W^(1, infinity)) norm(u)_(H^3), quad norm(E(rho))_(H^3) <= 30 norm(rho)_(L^infinity) norm(rho)_(H^2). $

#theorem[局部适定性与延拓准则][对任意初值 $(u_0, rho_0) in H^3(bb(R)) times H^2(bb(R))$，存在 $T > 0$ 与唯一的强解 $(u, rho) in C([0, T]; H^3(bb(R)) times H^2(bb(R)))$。若解定义在 $[0, T)$ 上且 $norm(u(t))_(W^(1, infinity)) + norm(rho(t))_(L^infinity)$ 一致有界，则它可延拓到 $[0, T]$。若 $norm(u_0)_(W^(1, infinity)) + norm(rho_0)_(L^infinity) <= 1 / 48$，则解在 $[0, 1]$ 上整体存在且唯一。]

#proof[先以频率截断作 Galerkin 逼近，并在球内加径向截断使向量场全局 Lipschitz，由非自治流得到局部解；一阶退出时间论证表明在以初值为中心的小区间内径向截断不起作用，于是得到未修改的 Galerkin 方程。沿解的 $H^3 times H^2$ 能量由温和估计给出二次增长，结合 Grönwall 型不等式得到一致能量界，再令截断半径趋于无穷取极限。唯一性来自 $H^1 times L^2$ 差能量估计：交叉项由分部积分的反对称性消去，非局部项由 Helmholtz 预解式的二阶导数恒等式控制。延拓准则与 $[0, 1]$ 上的整体结果分别由积分形式的先验界与沿拉格朗日特征线的 Riccati 型自举给出。]

== 波动方程的有限传播、边界散射与 Weyl 室上的热核

设 $I, Omega subset bb(R)$，$a in bb(R)$。称 $u(t,x)$ 是 $partial_t^2 u = a^2 partial_x^2 u$ 在时空矩形 $I times Omega$ 上的经典解，若它在该集合上二阶连续可微并逐点满足方程，其中偏导数均取集合内导数。经典解对加法、数乘、取负、时间平移、空间反射及定义域的限制封闭；在重叠矩形上相等的两个解还可沿一串重叠矩形拼接。d'Alembert 行波 $F(a t - x) + G(a t + x)$（$F, G$ 二阶连续可微）总是经典解，而偶延拓 $w(t,x) + w(t, 2 x_0 - x)$ 与奇延拓分别给出关于直线 $x = x_0$ 的 Neumann 与 Dirichlet 反射，并保持解的性质。

在闭矩形上定义截断特征锥能量
$ E(t) = (1/2) integral_(r(t))^(s(t)) lr(( (partial_t u)^2 + a^2 (partial_x u)^2 )) dif x $，
其中 $r, s$ 是始终留在矩形内的移动端点。

#theorem[特征锥唯一性][设 $u$ 是 $[t_0,t_1] times [X_A, X_B]$ 上的经典解，$0 <= a$，且 $u$ 与 $partial_t u$ 在 $t = t_0$ 处为零。若 $u$ 或 $partial_x u$ 沿左边界 $x = X_A$ 为零，则在自该边界出发的特征锥内 $u$ 恒为零；内部依赖锥、右边界以及半无限条带上的初边值问题等情形类似。]

#proof[对 $E(t)$ 求导并利用 Schwarz 混合偏导对称性，可知端点以速度 $a$ 移动时能量不增；于是 $E(t_0) = 0$ 蕴涵锥内处处为零。]

一维的传播几何由后向光锥 $K_c(t_0,x_0) = lr(\{ (t,x) | 0 <= t, c t + abs(x - x_0) < c t_0 \})$ 描述。包含初始切片 $\{0\} times bb(R)$、且每一点都落在某个含于其中的后向光锥里的集合称为锥并域。每个锥并域或为整个半平面 $[0,infinity) times bb(R)$，或由某个处处正且 $1/c$-Lipschitz 的寿命函数给出为 $lr(\{ (t,x) | 0 <= t < T(x) \})$，此时 $T$ 唯一；反之这类函数都给出锥并域。

三维波动方程的基本解是半径 $r$ 的球面上的归一化均匀测度 $G_r$。它与连续函数的卷积可写成 $S_r phi(x) = r integral_(S^2) phi(x - r u) dif sigma(u)$，并且只依赖于过去光锥内的值。其空间 Fourier 变换为 $xi mapsto frac(sin(t norm(xi)), norm(xi))$，在 $xi = 0$ 处按连续性取值 $t$，绝对值不超过 $min(t, norm(xi)^(-1))$。

设 $E$ 为有限维实内积空间，$K : E -> bb(R)$，考虑 $partial_t^2 u - op("div")(K nabla u) = F$。点态能量密度为 $(1/2) lr(( v^2 + K norm(nabla u)^2 ))$；初值紧支时齐次方程的总能量守恒，非齐次情形满足相应的能量平衡。

#theorem[有限传播速度][设 $0 < c$ 且 $0 <= K(x) <= c^2$。若初值在半径 $L$ 的球外为零，则对一切 $0 <= t$ 与 $c t + L < norm(x)$ 有 $u(t,x) = 0$；对时间原函数亦然。]

#proof[点态锥通量估计 $abs(lr(( K v chevron.l nabla u, nu chevron.r ))) <= c e$（$e$ 为能量密度，$norm(nu) = 1$）给出能量的锥内耗散，在后向光锥上作散度定理即得。]

设 $H$ 为实或复 Hilbert 空间。有界算子 $Z$ 称为增生的，若对一切 $x$ 有 $0 <= op("Re") chevron.l x, Z x chevron.r$；若存在 $gamma > 0$ 使 $gamma norm(x)^2 <= op("Re") chevron.l x, Z x chevron.r$，则称一致增生。Cayley 变换 $S = (Z - 1)(1 + Z)^(-1)$ 给出阻抗到散射的对应。

#theorem[Cayley 无源性判别][若 $1 + Z$ 可逆，则 $norm(S) <= 1$ 当且仅当 $Z$ 增生；$Z$ 一致增生时 $norm(S) < 1$；复情形中 $S$ 酉当且仅当 $Z$ 斜自伴。]

增生算子使 $1 + Z$ 可逆且其逆为压缩算子，功率平衡恒等式 $norm(x)^2 - norm(S x)^2 = 4 op("Re") chevron.l u, Z u chevron.r$（$u = (1 + Z)^(-1) x$）则给出上述各判别。记跃迁算子 $T = - i (S - 1)$，则通量守恒、算子关系 $i(T^* - T) = T^* T$ 与酉性彼此等价。

设 $Omega subset E$ 开，$1 < p < infinity$，$sigma$ 可测非负有界，$m$ 为 $E$ 上的测度。加权 $p$-能量为 $E_(sigma,p)(u) = integral_Omega sigma norm(nabla u)^p dif m$；容许类由条件 $u - g in W_0^(1,p)(Omega, m)$ 与梯度在理想导体 $D_infinity$ 上几乎处处为零组成。该类在范数下闭，能量在其上强制，故由弱下半连续性取到极小元；极小元由 Euler–Lagrange 关系刻画。若 $sigma$ 在 $D_0 union D_infinity$ 外几乎处处有正下界，则极小元唯一，且两个极小元之差属于 $W_0^(1,p)$、梯度在 $D_0$ 外几乎处处相同。逐点与积分形式的单调性不等式是唯一性的来源。

最后设 $R subset E$ 为约化有限根系统，$W$ 为其反射群，$H_alpha = (bb(R) alpha)^perp$。超平面并的补集分解为开凸的 Weyl 室；由 $x_0$ 确定的正根集给出基本室 $C_+ = lr(\{ x | forall alpha in R_+, chevron.l x, alpha chevron.r > 0 \})$，其闭包由非严格不等式刻画，面 $cal(F)_alpha$ 为闭包与 $H_alpha$ 之交。单根是 $R_+$ 中的不可分解者，反演集的大小等于字长，且对 $x, y in C_+$ 与 $g != 1$ 有 $norm(x - y) < norm(g x - y)$。给定符号特征 $eta : W -> bb(Z)^times$，$eta$-热核定义为 $K_eta(t,x,y) = sum_(g in W) eta(g) H_t(g x - y)$，其中 $H_t$ 为自由热核；它在反射超平面上满足相应于 $eta$ 的 Dirichlet 或 Neumann 条件，并在空间变量间对称。

#theorem[Weyl 室上的 Neumann 热核][对有限根系统与平凡特征，$K_eta$ 在闭室上与 $H_t$ 一致可比，并满足速率 $1/4$ 的精确 Gaussian 界：
$ K_eta(t,x,y) tilde.eq abs(lr(( B(x, sqrt(t)) inter C_+ )))^(-1) exp(- norm(x - y)^2 / (4 t)) $
对 $x, y in overline(C_+)$ 与 $t > 0$ 一致成立。]

#proof[反射原理给出有限和，室与球的交集体积一致可比于 $r^d$，再结合自由热核的精确 Gaussian 界。]

标准正交根系 $R_(d,k)$ 给出部分正象限，其 $eta$-热核分解为一维 Gaussian 乘积；平面二面体根系 $I_2(m)$ 给出角为 $pi/m$ 的楔形。函数 $op("Im")(x_1 + i x_2)^m$（$m$ 偶）或 $op("Re")(x_1 + i x_2)^m$（$m$ 奇）是该室上正、边界上为零的调和函数，并分解为 $m$ 个线性因子之积。Dirichlet 热核与由这些线性因子构造的有理饱和型之积一致可比的猜想尚未解决，它与用顶点及边界距离表述的版本无条件等价。

== 第一 Painlevé 方程与抛物型 Cauchy 问题的正则性

设 $y$ 是开集 $s subset bb(R)$ 上的 $C^2$ 函数。若对每个 $x in s$ 都有 $y''(x) = 6 y(x)^2 - x$，则称 $y$ 是第一 Painlevé 方程在 $s$ 上的解。由 Cauchy 优级数法与局部 Grönwall 能量估计，每个这样的解在 $s$ 的每一点附近都实解析，因而自动是光滑的。自治模型 $y'' = 6 y^2$ 以双极点 $(x - c)^(-2)$ 为解，而后者在任何非空开集上都不是非自治方程的解。

#definition[形式渐近级数][
设 $alpha_0 = -1/2$，$alpha_1 = 1/50$，$alpha_2 = 49/2500$，并对 $n >= 1$ 由
$ alpha_(n+1) = frac(25 n^2 - 1, 25) alpha_n + sum_(j=1)^n alpha_j alpha_(n+1-j) $
递推定义有理数序列 $(alpha_n)$。对满足 $sigma^2 = 1$ 的符号 $sigma$，令
$ T_k^sigma (x) = -(2 / sqrt(6)) sigma^(k+1) alpha_k (25 / (8 sqrt(6)))^k x^(-(5k-1)/2) $，
则 $sum_(k >= 0) T_k^sigma (x)$ 是符号为 $sigma$ 的形式渐近级数，其首项为 $sigma sqrt(x / 6)$。
]

系数满足 $alpha_n > 0$（$n >= 1$），而对任意 $r > 0$ 加权序列 $k |-> alpha_k r^k$ 都不可求和，故该级数处处以 Gevrey-1 阶发散。另一方面，归一化极限 $lim_(n -> infinity) alpha_n / ((n-1)!)^2$ 收敛，其值 $c_"PI" = sqrt(15) / (20 pi^2)$ 落在 $0.01962076$ 与 $0.01962077$ 之间。

#theorem[左半直线上的爆破][
对任意 $x_0 in bb(R)$，第一 Painlevé 方程在左半直线 $(-infinity, x_0)$ 上没有 $C^2$ 实解。特别地，该方程在 $bb(R)$ 上没有整体实解。
]
#proof[
以双极点模型作比较可知，任何向左侧延拓的局部实解都会在有限时刻出现可动奇点；左半直线上的解可以延拓到整条直线，故与之矛盾。
]

取 Boutroux–Liouville 坐标 $s = frac(4, 5) 24^(1/4) x^(5/4)$，并令 $y = Y_M^sigma + x^(-1/8) w(s)$，其中 $Y_M^sigma = sum_(k=0)^M T_k^sigma$。形式截断的残差满足 $R_M^sigma (x) = O(x^(-(5M+3)/2))$，于是 $w$ 满足 $w'' = sigma w + G_M^sigma (s, w)$，右端关于 $w$ 是二次多项式，其系数与非齐次项均有显式的负幂估计。

#theorem[截断解的存在性与唯一性][
存在 $x_0 > 0$ 以及第一 Painlevé 方程在右半直线 $(x_0, infinity)$ 上的实解析解 $y_+$ 与 $y_-$，它们分别具有正支与负支的全部阶渐近展开，并满足 $y_+(x) / sqrt(x / 6) -> 1$ 与 $y_-(x) / sqrt(x / 6) -> -1$。在相应的渐近条件下这样的解唯一，但二者都不能作为 $C^2$ 解延拓到任何左半直线。
]
#proof[
正支由双曲 Green 算子的压缩映射得到，负支由振荡 Volterra 算子的压缩映射得到，后者的唯一性来自 Liouville 型能量估计；最大值原理随后把首项渐近提升为全部阶展开。
]

现在转向热方程 $partial_t u - Delta u = 0$。设 $Omega subset bb(R)^n$ 与 $I subset bb(R)$ 为开集，$u$ 在 $Omega times I$ 上连续。若对每个在 $(x_0, t_0)$ 处从上方接触 $u$ 的光滑检验函数 $phi$ 都有 $partial_t phi - Delta phi <= 0$，则称 $u$ 为黏性下解；反向的不等式与从下方接触给出黏性上解，二者同时成立时称为黏性解。

#theorem[黏性解与分布解][
连续的黏性下解必是分布意义下的下解：对每个非负的光滑紧支检验函数 $phi$，
$ integral_(bb(R)^n times bb(R)) u (-partial_t phi - Delta phi) dif x dif t <= 0 $。
]
#proof[
借助热核在 $tau = 0$ 处的光滑延拓与截断的 Duhamel 表示，在紧柱体上用光滑检验函数逼近，再由 Fatou 引理与对称二阶差商的分部积分取极限。
]

设 $u$ 定义在 $[0, T] times bb(R)^n$ 上。若存在 $M, A >= 0$ 使 $abs(u(t, x)) <= M "exp"(A norm(x)^2)$，则称 $u$ 属于 Tychonoff 二次指数增长类。更精细地，若 $abs(u(t, x)) <= B "exp"(norm(x) h(norm(x)))$，其中 $h$ 非负单调且 $integral_1^infinity dif r / max(h(r), 1) = infinity$，则称 $u$ 属于速率 $h$ 的 Täcklind 增长类。

#theorem[Tychonoff–Täcklind 唯一性][
设 $P = partial_t - sum_(i, j) a^(i j) partial_i partial_j - sum_i b^i partial_i - c$ 的主部一致抛物、漂移项线性增长、零阶项有上界。则在 Tychonoff 增长类中经典解满足最大值原理与比较原理，Cauchy 问题唯一；对热方程，Täcklind 增长类已足以保证唯一性。
]
#proof[
以高斯型障碍 $"exp"(K t + mu norm(x)^2 / (1 - kappa t))$ 作比较：它在一个短时间片上是严格上解，并在空间无穷远处控制 $u$，于是先得短片上的最大值原理，再逐段平移时间得到整片结论；Täcklind 情形改用按几何级数选取的半径做同样的吸收迭代。
]

高斯型上解 $(1 - 4 alpha t)^(-n/2) "exp"(alpha norm(x)^2 / (1 - 4 alpha t))$ 属于该增长类并在 $t = (4 alpha)^(-1)$ 处爆破，说明上述增长条件是尖锐的。

#theorem[内部光滑化与 Cauchy 同构][
设 $0 < alpha < 1$，系数属于抛物 $alpha$-Hölder 类且一致抛物。则存在只依赖于维数、$alpha$ 与椭圆常数的 $C > 0$，使得解在正时间之后的抛物 $C^(2+alpha, 1+alpha/2)$ 范数被先前的界控制，且 $C$ 与时间片长度无关。由此得到正向与反向的 Cauchy 同构，以及系数与数据扰动下的稳定性。
]
#proof[
对时间作三次 Hermite 截断，在抛物柱上用障碍函数控制算子作用，再用插值与 Young 不等式吸收非强制项；与全空间的最大值原理结合即可消去零阶范数。
]

在散度型情形，初值取自 $cal(L)_1 (bb(R)^d) inter H^1 (bb(R)^d)$，其中 $cal(L)_gamma$ 是带日本括号权 $chevron.l v chevron.r^gamma$ 的 $L^1$ 与 $L^2$ 的交。Gelfand 三元组方法给出弱解的 $L^2$ 能量耗散与收缩；结合截断函数、全空间分部积分与加权 Grönwall 不等式可得矩的演化估计。经空间磨光的扩散矩阵保持对称性与一致椭圆性，由此可构造指数衰减的经典解，并得到非负性保持以及与权的选取无关的唯一性。

== 抛物型方程的 Cauchy 问题与光滑 Neumann 区域

设 $E$ 为实赋范空间，$t_0 < t_1$，$0 < alpha < 1$。闭时空板 $S = E times [t_0, t_1]$ 上赋予抛物度量，其上的二阶抛物型 Hölder 空间 $C_b^(2+alpha,1+alpha/2)(S)$ 由函数本身及其时间导数、空间一阶与二阶导数的抛物型 $alpha$-Hölder 范数定范。

#definition[抛物型算子与初值、终值数据算子][设 $a_(i j), b_i, c$ 为 $S$ 上的抛物型 $alpha$-Hölder 系数。定义
$ P_(a,b,c) u = partial_t u - sum_(i,j) a_(i j) partial_(x_i) partial_(x_j) u + sum_i b_i partial_(x_i) u + c u . $
初值数据算子 $Phi_(a,b,c)$ 把 $u$ 送到 $(P_(a,b,c) u, op("tr")_(t_0) u)$，其中 $op("tr")_t u$ 是 $u$ 在时刻 $t$ 的空间迹。反向算子由关于 $t_0 + t_1$ 的时间反演得到，终值数据算子把 $u$ 送到 $(P_(a,b,c)^("back") u, op("tr")_(t_1) u)$。]

这两个算子都是有界线性算子，其算子范数由系数控制：若 $A, B, C$ 分别为二阶、一阶、零阶系数算子，则 $norm(Phi_(a,b,c)) <= 1 + norm(A) + 24 (norm(B) + norm(C))$；它们对系数是 Lipschitz 依赖的，欧氏情形下可用各坐标系数范数之和给出界。时间平移 $(x, t) -> (x, t+s)$ 给出平移板之间 Hölder 空间的等距同构，并与抛物型算子交换；逐点乘以 $op("exp")(mu (t - t_0))$ 则把零阶系数 $c$ 平移为 $c - mu$。与时间无关的函数等距地嵌入抛物型空间，并给出拓扑直和分解
$ C_b^(2+alpha,1+alpha/2)(S) = cal(S) plus.o op("ker")(op("tr")_t) $，
其中 $cal(S)$ 为定常函数构成的闭子空间；在定常场上，抛物型算子化为相应的椭圆型算子，正向取负号，反向取正号。

#theorem[整体抛物型 Schauder 估计与 Cauchy 问题同构][设主部一致椭圆：
$ lambda norm(xi)^2 <= sum_(i,j) a_(i j)(p) xi_i xi_j <= Lambda norm(xi)^2, quad norm(a_(i j)), norm(b_i), norm(c) <= M, $
其中 $0 < lambda <= Lambda$，$M >= 0$。则存在只依赖于 $n, alpha, lambda, Lambda, M$ 及时间跨度上界的常数 $C > 0$，使
$ norm(u) <= C lr(( norm(P_(a,b,c) u) + norm(op("tr")_(t_0) u) )) $
对所有 $u in C_b^(2+alpha,1+alpha/2)(S)$ 成立；并且 $Phi_(a,b,c)$ 是 Banach 空间同构，其逆满足
$ norm(Phi_(a,b,c)^(-1)(f, g)) <= C (norm(f) + norm(g)). $]

#proof[用截断函数把问题局部化，并把主部冻结在球心，常系数估计经时间平移搬到任意闭板，冻结误差由系数的 Hölder 模吸收；再用全空间抛物型极值原理去掉函数值范数这一低阶项。满射性由常系数热算子出发的凸同伦与上述先验估计得到，单射性则取自退化椭圆情形下的唯一性。逆算子范数的一致界及其对系数的 Lipschitz 依赖由同一估计与预解式扰动不等式推出。]

一致椭圆 Hölder 系数组在乘积范数拓扑下构成开集，逆算子在该开集上按算子范数连续。初值项不可省去：与椭圆型方程中零阶项具有强制性时不同，抛物型 Cauchy 问题不能仅由 $norm(P_(a,b,c) u)$ 控制 $norm(u)$，常值函数即给出反例。

#corollary[终值问题][对终值数据算子，同样的同构、唯一可解性与逆算子的一致范数界成立；其逆由正向 Cauchy 问题之逆与时间反演共轭得到，对系数同样连续依赖。]

转向有界区域。设 $Omega subset bb(R)^n$（$n >= 2$）为有界开集，边界一致 $C^(2,theta)$（$0 < theta < 1$），外法向单位向量 $nu$ 在边界上连续，并满足 Gauss–Green 散度定理；称这样的 $Omega$ 为光滑 Neumann 区域。记 $Q_T = Omega times (0, T)$，其闭包上的各向异性 Schauder 范数由 $u$、$nabla u$、$partial_t u$ 与二阶空间偏导的抛物型 $C^(delta,delta/2)$ 范数以及 $partial_(x_i) u$ 关于时间的 $frac(1+delta, 2)$-Hölder 半范数组成。

#definition[经典 Neumann 问题][屏蔽 Neumann 边值问题为 $ -Delta V + lambda V = g $ 于 $Omega$ 内，$lr(chevron.l nabla V, nu chevron.r) = 0$ 于边界上；抛物型 Neumann 初边值问题为 $cal(P)_(b,c) u = f$ 于 $Q_T$ 内，$lr(chevron.l nabla u, nu chevron.r) = 0$ 于侧边界上，初值 $u(x,0) = u_0(x)$。两者的经典解分别要求 $V in C^2(overline(Omega))$ 与 $u in C^(2+delta,1+delta/2)(overline(Q_T))$，系数 $b, c$ 具有相应的抛物型 Hölder 正则性。]

这两个问题都是线性的：解对源项与初值的和、数乘与差封闭。几何上，区域所携带的抽象外法向与任意边界图坐标给出的几何外法向逐点一致，这由图坐标下的局部散度恒等式得到。欧氏球是光滑 Neumann 区域，其散度定理由极坐标与一维 Du Bois--Reymond 引理给出；若把单位球的外法向换成内法向，则所得区域不再是光滑 Neumann 区域。更一般地，一致 $C^(k,gamma)$ 定义函数边界给出无坐标的内法向，它等于定义函数梯度的单位化，在连续线性同构与平移下按相应方式变换，并对 Hölder 指数与可微阶数单调。

== 抛物型黏性解、仿微分传播与平面双李普希茨映射

设 $E$ 为有限维实内积空间。

#definition[二阶射流与二次上卷积][
设 $Omega subset E$，$u : E -> bb(R)$。$u$ 在 $x_0$ 处的二阶上射流由满足下述条件的对 $(p, X)$ 组成：$X$ 对称，且对任意 $epsilon > 0$，当 $x in Omega$ 充分接近 $x_0$ 时
$ u(x) <= u(x_0) + lr(chevron.l p, x - x_0 chevron.r) + frac(1, 2) lr(chevron.l X (x - x_0), x - x_0 chevron.r) + epsilon norm(x - x_0)^2. $
下射流由对 $-u$ 取上射流再变号得到。对依赖多个时间变量的 $u(x, t)$，单侧抛物型上射流由三元组 $(a, p, X)$ 组成，其定义只在 $t_i <= t_(0 i)$ 且 $sum_i (t_(0 i) - t_i)$ 充分小时要求该不等式成立。二次上卷积定义为 $u^lambda (x) = sup_(y in K) (u(y) - frac(norm(x - y)^2, 2 lambda))$。
]

射流是局部的：缩小定义域只会使上射流变大，闭包在逐点极限下封闭，抛物型情形把时间邻域换成单侧向后邻域。上、下射流互为对偶并可由光滑检验函数刻画，正数倍、平移与时间权乘除法则亦成立；和函数减去光滑检验函数取向后局部极大时，检验函数的导数属于抛物型上射流闭包。

#lemma[Jensen 引理与 Crandall–Ishii 预解式估计][
设 $w$ 在球 $B(x_0, r)$ 上半凸，凸性常数为 $K$。称 $x in B(x_0, r_1)$ 为接触点，若存在 $norm(p) <= delta$ 使 $w(y) - lr(chevron.l p, y chevron.r)$ 在该闭球上的最大值在 $x$ 处取得。Jensen 引理断言接触点集具有正测度，且在接触点处 $w$ 具有二阶 Alexandrov 展开，其 Hessian 满足 $-K I <= X <= 0$。对任意实对称矩阵 $A$、$kappa > 0$ 与 $0 < lambda <= frac(kappa, 1 + kappa norm(A))$，有 $A (I - lambda A)^(-1) <= A + kappa A^2$。
]

#proof[接触点集的正测度由半凸函数与支撑超平面族的覆盖论证得到，Alexandrov 定理随即给出展开及 Hessian 的界；预解式估计由精确的二次恒等式与正定性推出。]

#theorem[Crandall–Ishii 椭圆定理及其抛物型推广][
设各 $Omega_i subset E_i$ 局部紧，$u_i$ 在 $Omega_i$ 上上半连续，$u(z) = sum_i u_i(z_i)$。若 $(p, A) in overline(J)^(2, +)_Omega u(z_0)$，则对任意 $kappa > 0$ 存在 $(p_i, X_i) in overline(J)^(2, +)_(Omega_i) u_i(z_(0 i))$，使 $p = (p_i)$，且以 $X_i$ 为对角块的对称矩阵 $X$ 满足
$ -(kappa^(-1) + norm(A)) I <= X <= A + kappa A^2. $
抛物型情形把各 $u_i$ 换成 $Omega_i times I_i$ 上的上半连续函数：若 $(a, p, A)$ 属于和函数在 $(z_0, t_0)$ 处的单侧抛物型上射流闭包，则存在相应的 $(a_i, p_i, X_i)$，使 $sum_i a_i = a$，且空间矩阵满足上述两侧估计；对下半连续函数与下射流有对偶陈述。
]

#proof[把各分量打包成乘积空间上的函数并作二次上卷积；极大点满足 $y = x + lambda q$，该点处的射流可转移回原函数，而上卷积之和的二次上界由预解式估计导出。抛物型情形把 $E_i times bb(R)$ 等距嵌入更大的欧氏空间再投影到空间块，投影保持算子范数。]

转向仿微分传播。设 $F_1, F_2, F_3$ 为复 Banach 空间，$B$ 为有界双线性算子。谱 Minkowski 局部化指出：若 $f in L^(p_1)$、$g in L^(p_2)$ 的 Fourier 变换分别支在半径 $R_1, R_2$ 的闭球内，则 $B(f, g)$ 的 Fourier 变换支在半径 $R_1 + R_2$ 的闭球内。取非齐次 Littlewood–Paley 分解并令 $M >= 2$，仿积块与共振块分别为
$ Pi_B^((k))(f, g) = B lr((sum_(m <= k - M) f_m, g_k)), quad cal(R)_B^((k))(f, g) = sum_(abs(m - k) < M) B(f_k, g_m). $
有限部分和的配对恒等分解为低—高、高—低与共振三部分。

#theorem[Bony 仿积的连续性][
对任意实数 $s$ 与 $1 <= p, q <= infinity$，$(a, u) |-> T_B (a, u)$ 由部分和的分布极限定义，并延拓为连续双线性算子
$ L^infinity(E; F_1) times B^s_(p, q)(E; F_2) -> B^s_(p, q)(E; F_3), $
其范数不超过 $C norm(B) norm(a) norm(u)$，$C$ 只依赖于 $E$、截断函数与 $s$。若 $t < 0$，则调制项可取自 $B^t_(p_1, q_1)$，其中 $p_1^(-1) + p_2^(-1) = p^(-1)$、$q_1^(-1) + q_2^(-1) = q^(-1)$。
]

#proof[各二进块的环状谱局部化给出频率支集的分离，二进求和与嵌入 $L^p arrow.hook B^0_(p, infinity)$ 给出范数界。]

最后考虑平面上的双李普希茨映射。称 $f$ 在 $s$ 上对称 $L$-双李普希茨，若 $L^(-1) norm(x - y) <= norm(f(x) - f(y)) <= L norm(x - y)$；最优常数由这样的 $L$ 的下确界给出。有限维实赋范空间中的全局对称双李普希茨映射由区域不变性定理是自同胚；过渡点粘合与局部有限闭覆盖粘合保持同一常数。

#theorem[平面分离与格点粗满射性][
设 $xi : bb(R) -> bb(R)^2$ 连续、单射且为正常映射，则其值域闭且无界，并且 $bb(R)^2 without xi(bb(R))$ 恰有两个互不相交的非空开连通分支；特别地，对称 $L$-双李普希茨曲线分离平面。又设 $f$ 在整数格 $bb(Z)^2$ 上对称 $L$-双李普希茨，则每个 $q in bb(R)^2$ 到 $f(bb(Z)^2)$ 的距离不超过 $sqrt(2) L$，故该像不能包含在任何闭半平面内。
]

#proof[格点情形把 $f$ 按单位方格双线性插值为连续映射 $F$；插值与格点值相差不超过 $sqrt(2) L$，而 $F$ 连续、强制且粗单射，故满射。]

在度量空间中，$A$ 称为 $(r, R)$-分离网，若它 $r$-分离且每一点到它的距离不超过 $R$；整数格 $bb(Z)^2$ 即为 $(1, sqrt(2)/2)$-分离网，约化定理把一般分离网上的情形化为整数格情形。双向无穷的分片仿射曲线在各段速度有界、相邻顶点夹角有正下界、非相邻线段有正距离时是对称双李普希茨的。Jordan 包围唯一性表明：若连续单射 $T$ 定义在闭单位正方形上，有界开集 $W$ 的边界恰为 $T$ 作用于边界的像，则 $W$ 即为 $T$ 作用于内部的像。

#example[显式平面双李普希茨映射][
径向映射 $x |-> frac(norm(x), norm(x)_infinity) x$ 给出圆盘与正方形之间的双李普希茨同胚，经平移与缩放把闭单位圆盘映到闭单位正方形。设 $h > 0$、$0 < b_1 <= b_2$，则标准梯形的分片仿射参数化是对称双李普希茨的。对 $s >= 0$，圆盘扭转 $z |-> z exp(i theta_s (abs(z)))$ 是 $bb(C)$ 上的对称 $lr((1 + pi (s + 1)))$-双李普希茨同胚；在两两不交的开线段管状邻域中可同时交换任意多对点。
]

== 平面各向同性弹性：散射理论的分析基础

设 $M_2(bb(C))$ 为 $2 times 2$ 复矩阵所成的空间。对 $G in M_2(bb(C))$，记对称部分 $op("sym")(G) = frac(1, 2)(G + G^T)$、无迹部分 $op("dev")(G) = G - frac(1, 2) op("tr")(G) I_2$、Frobenius Hermitian 内积 $chevron.l A, B chevron.r_F = sum_(i, j) overline(A_(i j)) B_(i j)$ 及其平方范数。对位移场 $u : bb(R)^2 -> bb(C)^2$，记梯度矩阵 $(D u)_(i j) = partial_j u_i$、线性化应变 $epsilon(u) = op("sym")(D u)$、散度 $op("div")(u)$、标量旋度 $op("curl")_2 (u) = partial_0 u_1 - partial_1 u_0$、逐分量 Laplacian $Delta u$，以及旋转梯度 $nabla^perp psi = (partial_1 psi, - partial_0 psi)$。

#definition[本构算子、应变能与弹性算子][
设 $lambda, mu in bb(R)$。平面各向同性 Hooke 本构算子为
$ cal(C)_(lambda, mu)(E) = lambda op("tr")(E) I_2 + 2 mu op("sym")(E) $，
面积压缩模量与纵波模量分别为 $kappa_2 = lambda + mu$、$M_p = lambda + 2 mu$。应变能密度为
$ W_(lambda, mu)(E) = op("Re") chevron.l op("sym")(E), cal(C)_(lambda, mu)(op("sym")(E)) chevron.r_F $。
Cauchy 应力为 $sigma_(lambda, mu)(u) = cal(C)_(lambda, mu)(D u)$，余法向面力为 $T_(lambda, mu)(u, nu) = sigma_(lambda, mu)(u) nu$。Lamé–Navier 算子与时谐 Kupradze–Navier 算子分别为
$ cal(L)_(lambda, mu)(u) = mu Delta u + (lambda + mu) nabla op("div")(u), quad cal(K)_(lambda, mu, rho, omega)(u) = cal(L)_(lambda, mu)(u) + rho omega^2 u $。
]

对 $C^2$ 位移场，应力的逐行散度恒等于 $cal(L)_(lambda, mu)(u)$，而 Hodge–Laplace 恒等式 $Delta v = nabla op("div")(v) - nabla^perp op("curl")_2 (v)$ 给出另一种分解。称参数满足能量强制性条件，若 $mu > 0$ 且 $lambda + mu > 0$；称满足强椭圆条件，若 $mu > 0$ 且 $lambda + 2 mu > 0$。

#theorem[应变能的强制性与柔度反演][
$W_(lambda, mu)(E) > 0$ 对一切满足 $op("sym")(E) != 0$ 的 $E$ 成立，当且仅当 $mu > 0$ 且 $lambda + mu > 0$。本构算子在对称矩阵上的限制为双射，当且仅当 $mu != 0$ 且 $lambda + mu != 0$；此时其逆为柔度张量
$ cal(S)_(lambda, mu)(Sigma) = frac(1, 2 mu) Sigma - frac(lambda, 4 mu (lambda + mu)) op("tr")(Sigma) I_2 $。
]
#proof[
在球形部分与无迹部分的正交分解下，$W_(lambda, mu)$ 化为迹的模平方与无迹部分平方范数的线性组合，系数分别为 $lambda + mu$ 与 $2 mu$，正定性即两者为正。柔度公式由在对称矩阵上直接求解得到。
]

对 $xi in bb(R)^2$，算子 $- cal(L)_(lambda, mu)$ 的 Kelvin–Christoffel 主象征为 $A_(lambda, mu)(xi) = mu norm(xi)^2 I_2 + (lambda + mu) xi xi^T$。它以 $xi$ 与 $xi^perp = (- xi_1, xi_0)$ 为特征向量，特征值分别为 $(lambda + 2 mu) norm(xi)^2$ 与 $mu norm(xi)^2$，迹为 $(lambda + 3 mu) norm(xi)^2$，行列式为 $mu (lambda + 2 mu) norm(xi)^4$，并有显式的逆。

#theorem[主象征与 Legendre–Hadamard 强椭圆性][
对任意 $xi in bb(R)^2$ 与 $eta in bb(C)^2$，
$ op("Re") chevron.l eta, A_(lambda, mu)(xi) eta chevron.r = mu norm(xi)^2 norm(eta)^2 + (lambda + mu) norm(xi_0 eta_0 + xi_1 eta_1)^2 $，
故该实部夹在 $mu norm(xi)^2 norm(eta)^2$ 与 $(lambda + 2 mu) norm(xi)^2 norm(eta)^2$ 之间。它对一切 $xi != 0$、$eta != 0$ 为正，当且仅当 $mu > 0$ 且 $lambda + 2 mu > 0$；主象征对一切 $xi != 0$ 可逆，当且仅当 $mu (lambda + 2 mu) != 0$。
]
#proof[
将 $eta$ 沿纵向 $xi$ 与横向 $xi^perp$ 分解即得二次型公式与两侧的尖锐界，正性条件即两个特征值同时为正。
]

取压缩波与剪切波的波数 $k_p = omega sqrt(frac(rho, lambda + 2 mu))$、$k_s = omega sqrt(frac(rho, mu))$，并记势合成 $U(phi, psi) = nabla phi + nabla^perp psi$。在强椭圆条件下，$k_p < k_s$ 等价于能量强制性条件。

#theorem[Helmholtz–Lamé–Clebsch 分解][
设参数满足强椭圆条件且 $rho >= 0$。若 $phi, psi$ 在开集 $Omega$ 上为 $C^3$ 函数，则
$ cal(K)_(lambda, mu, rho, omega)(U(phi, psi)) = (lambda + 2 mu) nabla (Delta phi + k_p^2 phi) + mu nabla^perp (Delta psi + k_s^2 psi) $。
特别地，两个标量 Helmholtz 方程 $Delta phi + k_p^2 phi = 0$、$Delta psi + k_s^2 psi = 0$ 的解给出 Kupradze–Navier 方程的解；反之，该方程的任一 $C^n$（$n >= 2$）解可唯一地表为 $u = U(phi_u, psi_u)$，其中 $phi_u = - k_p^(-2) op("div")(u)$，$psi_u = k_s^(-2) op("curl")_2 (u)$。
]
#proof[
Hodge–Laplace 恒等式把 $cal(L)_(lambda, mu)$ 化为 $nabla op("div")$ 与 $nabla^perp op("curl")_2$ 的组合，代入后两个势各自满足 Helmholtz 方程；逆向构造与唯一性由 $phi_u$、$psi_u$ 的表达式直接得到。
]

特别地，沿单位方向 $d$ 的纵波 $u^p (x; d) = e^{i k_p chevron.l d, x chevron.r} d$ 与剪切波 $u^s (x; d) = e^{i k_s chevron.l d, x chevron.r} d^perp$ 都是 Kupradze–Navier 方程的解。柱面波则由整数阶 Bessel 函数给出：$J_n$、Neumann 函数 $Y_n$ 以及 Hankel 函数 $H_n^{(1)} = J_n + i Y_n$、$H_n^{(2)} = J_n - i Y_n$ 在正半轴上光滑，满足 Bessel 方程 $r^2 y'' + r y' + (k^2 r^2 - n^2) y = 0$ 及相邻阶的递推与求导公式。Lommel Wronskian 恒等式 $J_n Y_n' - J_n' Y_n = frac(2, pi x)$ 蕴含 $H_n^{(1)}$ 在正半轴上处处不为零；$Y_0$ 在原点的对数渐近与 $Y_m$（$m >= 1$）的极点渐近刻画了这些波在源点处的行为。若径向轮廓满足标度后的 Bessel 方程，则柱面多极势 $Z(norm(x)) e^{i n theta(x)}$ 在原点之外满足 Helmholtz 方程。

#lemma[Bessel 方程的 Rellich 唯一性与散射唯一性][
设 $k > 0$。若 $y$ 是 Bessel 方程在半直线 $(R_0, infinity)$ 上的 $C^2$ 解，且 $sqrt(r) norm(y(r)) -> 0$（或相应的径向能量积分趋于零），则 $y = 0$；若 $y$ 定义在 $(0, infinity)$ 上，径向通量 $r op("Im")(overline(y) y')$ 在原点趋于零而 $sqrt(r) norm(y' - i k y) -> 0$，则同样有 $y = 0$。若 $v$ 在外域上为 $Delta v + k^2 v = 0$ 的 $C^2$ 解且 $sqrt(norm(x)) norm(v(x)) -> 0$，则 $v = 0$；特别地，满足 Sommerfeld 辐射条件的整解恒为零。
]
#proof[
径向通量沿 Bessel 方程的解为常数，两个极限条件迫使它为零，Liouville 变换后的 Lyapunov 单调性随即给出 $y = 0$。二维情形化为极坐标下的角向 Fourier 模态，每个模态满足 Bessel 方程，而模态全为零蕴含原场为零。
]

Helmholtz 方程的弱解还享有内部实解析性：若 $u$ 在开集上局部可积，并对一切测试函数满足 $integral (Delta phi + c phi) u = 0$，则 $u$ 有实解析代表，并在预连通开集上具有唯一延拓性质；若 $u$ 连续、$Delta u = h$ 弱成立且 $h$ 调和，则 $u$ 仍为实解析函数。

沿单位圆方向 $d(theta) = (cos theta, sin theta)$ 叠加平面波，得到标量 Herglotz 波 $v(x) = integral_0^(2 pi) e^{i k chevron.l d(theta), x chevron.r} g(theta) dif theta$ 与弹性 Herglotz 波
$ u_g (x) = e^{- i pi / 4} integral_0^(2 pi) lr(( sqrt(frac(k_p, omega)) g_p (theta) u^p (x; d(theta)) + sqrt(frac(k_s, omega)) g_s (theta) u^s (x; d(theta)) )) dif theta $。
密度可积时，这些波是整的实解析函数，并分别满足 Helmholtz 方程与 Kupradze–Navier 方程。

#theorem[Herglotz 波的单射性][
设 $k != 0$，$g in L^1 (0, 2 pi)$。标量 Herglotz 波在某个非空开球上为零，当且仅当 $g = 0$ 几乎处处。弹性情形中，设参数满足强椭圆条件、$rho >= 0$ 且 $omega > 0$；若 $u_g$ 在某个非空开球上为零，则 $g_p = g_s = 0$ 几乎处处。因此把平方可积密度对映为整位移场的 Herglotz 算子在 $rho > 0$、$omega > 0$ 时为单射。
]
#proof[
整解析性允许逐项求导并展开为角向 Fourier 系数，于是密度唯一性化为正区间上 Fourier 系数的唯一性。弹性情形先由散度与旋度分别取出 $g_p$、$g_s$ 的标量 Herglotz 波，再应用标量结论。
]

最后，二维出射 Helmholtz 基本解 $gamma_k (x, y) = frac(i, 4) H_0^{(1)} (k norm(x - y))$ 与 Kupradze 基本位移张量
$ E(x, y) = frac(1, mu) gamma_(k_s) (x, y) I_2 + frac(1, rho omega^2) nabla_x nabla_x lr(( gamma_(k_s) (x, y) - gamma_(k_p) (x, y) )) $
给出时谐 Navier 系统的基本解：当 $x != y$ 时，$z mapsto E(z, y)$ 逐元光滑且关于两个变量对称，其每一列在 $x$ 处满足 Kupradze–Navier 方程，列散度为 $sum_i partial_(x_i) E_(i j) (x, y) = frac(1, lambda + 2 mu) partial_(x_j) gamma_(k_p) (x, y)$。为处理边界积分，引入斜对称矩阵 $A = mat(delim: "(", 0, -1; 1, 0)$ 与 Günter 算子 $(M(partial, nu) u)_i = sum_j (nu_j partial_i u_j - nu_i partial_j u_j)$；它等于 $A frac(d u, d s)$，并把面力分解为 $T_(lambda, mu)(u, nu) = (lambda + mu) op("div")(u) nu + mu partial_nu u + mu M(partial, nu) u$。梯度与 Hessian 的换位子 $partial_nu nabla R - M(partial, nu) nabla R = (Delta R) nu$ 以及闭曲线上的周期性分部积分，使基本张量在 $x$ 与 $y$ 两个变量处的面力都化为 Günter 形式。

== 圆盘上的 Biot–Savart 速度场与平面哈密顿系统的周期轨道

设 $D subset bb(C)$ 为以 $i$ 为心、半径 $1$ 的开圆盘，它在原点处与实轴相切。令 $rho(y) = -overline(y)$ 为关于竖直轴的反射，$J(y) = i + norm(y-i)^(-2) (y-i)$ 为关于 $partial D$ 的 Kelvin 反演。由镜像法，$D$ 的 Dirichlet Green 函数为
$ G(x,y) = frac(1, 4 pi) log frac(norm(x-y)^2, norm((y-i) overline(x-i) - 1)^2) $，
其符号约定为 $Delta_x G(x,y) = delta_y$。$G$ 关于 $x$ 的旋转梯度给出 Biot–Savart 核 $K(x,y)$。

对有界可测函数 $omega : D -> bb(R)$，Biot–Savart 速度场定义为
$ u(x) = integral_D omega(y) K(x,y) dif y $。

#theorem[速度场的性质][对任意有界可测的 $omega$，$u$ 在闭圆盘 $overline(D)$ 上连续，满足一致界 $norm(u(x)) <= 4 norm(omega)_infinity$ 以及对数 Lipschitz 估计。若 $omega$ 关于竖直轴为奇函数，则 $u(rho(x)) = rho(u(x))$，故 $u$ 的水平分量在对称轴上恒为零。又对每个内部源点 $y in D$，$K(dot, y)$ 在 $partial D$ 上与边界相切，因而 $u$ 在边界上亦处处相切。若 $omega$ 还局部 $alpha$-Hölder 连续（$alpha > 0$），则 $u in C^1(D)$，$op("div") u = 0$，且 $-op("curl") u = omega$；涡度依赖于时间且联合连续时，$u$ 的导数关于时空联合连续。]

#proof[镜像表示把核写成标准核与反演项之差，反演项在边界上抵消法向分量，一致界与正则性估计由对核的积分估计得到；奇涡度时把积分折叠到右半圆盘即得对称性。Hölder 情形下把核的导数分解为固定内球上的奇异积分与光滑余项，前者由圆盘上的 Gauss–Newton 恒等式 $integral_(B(x_0, r)) overline(x-y)^(-1) dif y = pi (x - x_0)$ 控制。]

转向平面哈密顿系统。设 $mu, epsilon in bb(R)$，$q > 0$，令 $P_q(x) = x abs(x)^(q-1)$，$Q(x) = -mu x + epsilon P_q(x)$，$U(x) = mu x^2 - frac(2 epsilon, q+1) abs(x)^(q+1)$，$E(x,y) = y^2 + U(x)$。系统 $x' = y$、$y' = Q(x)$ 与二阶方程 $w'' + mu w = epsilon w abs(w)^(q-1)$ 彼此等价，其中 $P_q$ 严格递增且连续，$U$ 处处可微并满足 $U' = -2 Q$。

#lemma[能量守恒与唯一性][当 $q>0$ 时，沿任意经典解能量 $E(x(t), y(t))$ 守恒，因而成立轨道方程 $y^2 = E - U(x)$。当 $1<q$ 时 $Q$ 局部 Lipschitz，初值问题的解整体唯一；当 $0<q<1$ 时 $Q$ 在原点不可微，但沿避开原点的轨道仍唯一。]

能量守恒把运动化为求积。对保守方程 $w'' = Q(w)$ 与能量 $E$，时间积分为 $ I(x) = integral_a^x frac(1, sqrt(E-U(u))) dif u $；在速度恒正的区间上 $I(w(t))$ 随时间线性增长，故反演 $I$ 即得解。在单转折点处被积函数可积，两个转折点之间的解于是延拓为周期解，最小正周期为 $2 T$；在退化端点处，若 $E-U(u) <= C (c-u)^2$，则 $I(x) -> infinity$，反演给出连接 $-c$ 与 $c$ 的异宿轨道。两种情形下，同一能量且进入相应区间的整体解都等于所构造解的时间平移或其时间反演，无需假设 $Q$ 满足 Lipschitz 条件。

在次线性聚焦情形 $epsilon = 1$、$mu > 0$、$0<q<1$，令 $omega = frac(1-q, 2) sqrt(mu)$，$x_* = (frac(q+1, 2) mu)^(1/(q-1))$，则
$ w_0(t) = x_* abs(sin(omega t))^(2/(1-q)) $
是非负的整体 $C^2$ 零能解，最小正周期为 $T_0 = 2 pi / omega$；把绝对值换成带符号幂即得变号解。零能周期解在单个拱上由拱长唯一确定，但当周期大于 $T_0$ 时，在每个拱后拼接长度 $T - T_0$ 的零段仍得到整体 $C^2$ 解。

与轨道形状相配的是绕数理论。对避开点 $S$ 的连续平面曲线，存在整体连续的极角提升 $theta$，沿可微曲线有
$ theta'(t) = frac((gamma(t)-S)_1 gamma'(t)_2 - (gamma(t)-S)_2 gamma'(t)_1, norm(gamma(t)-S)^2) $。
对周期曲线，$theta(t+tau) = theta(t) + 2 pi d$，其中 $d$ 是相应环路的度数；若叉积恒正，则 $theta$ 严格递增，旋转数由 $theta$ 的增长刻画。

周期函数的单调性由势阱的高阶导数控制。设 $W$ 是非退化中心 $v_0$ 附近的 $C^3$ 势阱，并令 $N(v) = 6 W(v) W''(v)^2 - 3 W'(v)^2 W''(v) - 2 W(v) W'(v) W'''(v)$。引入带符号平方根坐标 $u(v) = "sgn"(v-v_0) sqrt(W(v))$ 及其反函数 $g$，周期可写成无奇性的三角积分
$ T(E) = sqrt(2) integral_(-pi/2)^(pi/2) g'(sqrt(E) sin theta) dif theta $，
且当 $E -> 0^+$ 时 $T(E) -> 2 pi / sqrt(W''(v_0))$。

#theorem[周期函数的单调性判别][若在势阱内除去中心处恒有 $N(v) > 0$，则周期函数关于能量严格递增；若 $N<0$，则严格递减。特别地，若 $W''>0$ 且四阶量 $5 W'''^2 - 3 W'' W''''$ 在势阱上为正，则周期严格递增；该量为负时结论相反。]

#proof[周期关于能量的导数可表为 $g''$ 在正弦参数下的积分，而 $g''$ 是 $N$ 经 $g$ 拉回的两倍；四阶条件通过直接比较把 $N$ 的符号归结为四阶量的符号。]

可分离系统 $x' = -s G'(y)$、$y' = s F'(x)$ 的周期为
$ T(E) = frac(1, 2) integral_0^(2 pi) g_1'(sqrt(E) cos theta) g_2'(sqrt(E) sin theta) dif theta $，
小振动极限为 $2 pi / sqrt(F''(x_0) G''(y_0))$。两个势阱都满足四阶正条件时周期严格递增；此时角坐标的反演给出显式的整体周期轨道，其最小正周期即 $T(E)$。

回到带符号幂势。变号轨道的时间映射 $ T(X) = 4 integral_0^X frac(1, sqrt(U(X)-U(x))) dif x $ 在 $epsilon(q-1)<0$ 时严格递减，转折点关于初速度的对应在各类势阱几何中都是同胚。正轨道情形中，转折分支 $y(s) < c < z(s)$ 围绕 $c = abs(mu)^(1/(q-1))$，并成立分离不等式
$ y''(s) < -frac(2 U'''(c), 3 U''(c)^2) < z''(s) $，
由此
$ T'(s) = 2 integral_0^1 frac((z''(s t) - y''(s t)) t, sqrt(1-t^2)) dif t > 0 $。
端点极限给出精确值域：次线性聚焦时两端分别为 $2 pi / sqrt(mu(1-q))$ 与 $2 pi / ((1-q) sqrt(mu))$，超线性散焦时为 $(2 pi / sqrt(-mu(q-1)), infinity)$。

#theorem[常解与周期解的分类][设 $epsilon$ 取值 $1$ 或 $-1$，$q>0$ 且 $q != 1$。常解恰为零解，以及在 $epsilon mu > 0$ 时的一对非零平衡点 $c$ 与 $-c$。聚焦情形下只要 $mu <= 1$，所有 $2 pi$-周期经典解都是常解。对每个整数 $k >= 1$，方程 $T = 2 pi / k$ 的可解性由参数区间确定：例如 $epsilon = -1$、$1<q$、$mu > 0$ 的变号轨道当且仅当 $sqrt(mu) < k$ 时存在唯一解，$mu = 0$ 时对每个 $k$ 都有唯一解。]

周期理论可直接用于两点 Dirichlet 半波：$q>1$ 时半波零点有限，模式数由区间长度唯一确定，各阶幂矩可由重标度核 $ K_p(sigma,t) = 1 - t^2 + frac(sigma, p^*) (1 - t^(2 p^*)) $ 表示。记 $ V_p(sigma) = abs(sigma)^(p-1) integral_0^1 frac(t^2, sqrt(K_p(sigma,t))) dif t $，则 $p >= 3/2$ 时 $V_p$ 在 $lr([0, infinity))$ 上严格递增，$1<p<3/2$ 时单调性失效。

等时势可由对合刻画。设 $H$ 是原点邻域上 $C^1$ 的对合，$H(0)=0$，$H'(0)=-1$，则 $ V(x) = frac(omega^2, 8) (x - H(x))^2 $ 的闭轨道周期恒为 $2 pi / omega$；反之，周期恒定的 $C^3$ 势阱在原点邻域内必具有这种形式。取 $H(x) = -x$ 回到谐振子，取 $H(x) = -x/(1+a x)$ 得到非线性的等时势。对数势阱 $W(x) = frac(a K, r) log(1 + e^(r x)) - b x$ 的四阶量 $5 W'''^2 - 3 W'' W''''$ 可分解为 $2 a^2 r^4 K^2 p^2 (1-p)^2 (1 - p(1-p))$，其中 $p = (1 + e^(-r x))^(-1)$，故恒正。

== 多面体区域上的边界迹与 Steklov 谱

设 $E$ 为 $n$ 维实内积空间，$n >= 1$，并记 $X = bb(R) times E$，其元素写作 $z = (z_0, z')$，其中 $z_0$ 为法向坐标。记 $H_+ = lr(\{ z in X | z_0 > 0 \})$ 为半空间，其边界自然等同于 $E$。对 $u in H^1(H_+)$，以 $gamma_(H_+) u in L^2(E)$ 表示它在边界超平面上的迹；对一般区域 $Omega subset X$，相应地记其边界迹为 $gamma_Omega$。

#lemma[半空间上的乘法迹不等式][
  对任意 $epsilon > 0$ 与 $u in H^1(H_+)$，
  $ norm(gamma_(H_+) u)_(L^2(E))^2 <= epsilon norm(nabla u)_(L^2(H_+))^2 + epsilon^(-1) norm(u)_(L^2(H_+))^2. $
  适当选取 $epsilon$ 得尺度不变形式
  $ norm(gamma_(H_+) u)_(L^2(E))^2 <= 2 norm(u)_(L^2(H_+)) norm(nabla u)_(L^2(H_+)), $
  等价地 $norm(gamma_(H_+) u)_(L^2(E)) <= sqrt(2) norm(u)_(L^2(H_+))^(1/2) norm(u)_(H^1(H_+))^(1/2)$。若 $Omega_phi$ 为 $K$-Lipschitz 上图区域，则相应估计的常数为 $sqrt(2(1 + K))$。
]
#proof[沿法向坐标作一维 Sobolev 估计，再用带参数的 Young 不等式；上图情形经双 Lipschitz 坐标变换化归半空间。]

迹与切向微分可以交换：若 $u, d in W^(1,2)(H_+)$，$d$ 是 $u$ 的切向导数且 $gamma_(H_+) u = 0$，则 $gamma_(H_+) d = 0$。这一点使内部椭圆方程足以恢复法向二阶导数。

#proposition[法向二阶导数的恢复][
  设 $U in W^(1,2)(Omega)$ 对任意紧支检验函数 $v$ 满足
  $ integral_Omega a nabla U dot nabla v dif x = integral_Omega f v dif x, $
  且 $U$ 的全部切向二阶导数属于 $L^2(Omega)$。则 $U in W^(2,2)(Omega)$。
]
#proof[在以边界超平面为底的柱体上取检验函数并对迹作切向分部积分；切向导数的迹消失后，方程把 $frac(partial^2 U, partial z_0^2)$ 表示为切向二阶导数与低阶项的 $L^2$ 组合。]

多面体区域的棱与角点处的奇性由平面角域刻画。以 $r$、$theta$ 表示极坐标，对 $omega in (0, 2 pi)$ 令 $S_omega$ 为两条射线 $theta = plus.minus omega / 2$ 夹成的开角域，$S_(omega, R) = S_omega inter lr(\{ r < R \})$，并记 $Gamma_+(omega)$ 为上边界射线。

#definition[极坐标调和模态][
  对 $mu, alpha in bb(R)$，置 $u_(mu, alpha) = r^mu cos(mu theta + alpha)$，并有相应的对数幂模态；对 $m in bb(N)$，置 $lambda_m(omega) = m pi / omega$ 与 $U_(m, omega) = u_(lambda_m(omega), m pi / 2)$。这些函数在除去负实轴的平面上调和，且每个 $U_(m, omega)$ 沿 $Gamma_+(omega)$ 的外法向通量为零。
]

#theorem[角域模态的正则性阈值][
  逐点有
  $ abs(nabla u_(mu, alpha))^2 = mu^2 r^(2 mu - 2), quad abs(D^2 u_(mu, alpha))_F^2 = 2 mu^2 (mu - 1)^2 r^(2 mu - 4), $
  且对 $mu > 0$ 有 $integral_(S_(omega, R)) abs(nabla u_(mu, alpha))^2 dif x = frac(omega mu, 2) R^(2 mu)$。对 $p >= 1$ 与 $mu != 0, 1$，$abs(D^2 u_(mu, alpha))_F^p$ 在 $S_(omega, R)$ 上可积当且仅当 $mu > 2 - 2/p$。特别地，$abs(D^2 U_(1, omega))_F^2$ 可积当且仅当 $omega <= pi$；在 L 形角 $omega = 3 pi / 2$ 处，梯度平方可积，而 $abs(D^2 U_(1, 3 pi / 2))_F in L^p$ 当且仅当 $p < 3/2$。带径向权 $r^(2 gamma)$ 的 Kondratiev 型加权可积性同样具有精确阈值。
]
#proof[将逐点恒等式代入极坐标积分，角度方向积分为 $omega$，径向积分的收敛性给出各阈值。]

#theorem[有界 Lipschitz 区域上的迹算子][
  设 $Omega subset X$ 为非空有界 Lipschitz 区域，$mu_(partial Omega)$ 为限制在 $partial Omega$ 上的 $n$ 维 Hausdorff 测度。则 $mu_(partial Omega)(partial Omega)$ 有限且严格为正，$L^2(partial Omega, mu_(partial Omega))$ 无穷维；存在常数 $C$ 使
  $ norm(gamma_Omega u)_(L^2(partial Omega)) <= C norm(u)_(L^2(Omega))^(1/2) norm(u)_(H^1(Omega))^(1/2), $
  且 $gamma_Omega : H^1(Omega) -> L^2(partial Omega)$ 为紧算子。进一步，对每个满足相应次临界 Sobolev 迹条件的 $q > 2$，迹落在 $L^q(partial Omega)$ 中，并有 $H^1(Omega) -> L^q(partial Omega)$ 的范数估计。
]
#proof[用有限个 Lipschitz 上图图卡覆盖边界，逐片应用上图区域的乘法估计并作单位分解；紧性来自有界 Lipschitz 区域上 $H^1$ 的局部紧嵌入，超临界指数则由边界 Sobolev 嵌入给出。]

多面体区域指闭包为有限个紧凸多面体之并的连通有界 Lipschitz 区域；单位正方形与非凸的 L 形多边形都属于这一类，整个空间则不属于。在这类区域上可定义分数阶 Hilbert 尺度：$0 < sigma < 1$ 时，$H^sigma(partial Omega)$ 由边界上 Gagliardo–Slobodeckij 能量有限来刻画；$0 <= s <= 1$ 时，$H^(1+s)(Omega)$ 要求 $nabla u$ 的 Slobodeckij 能量有限，$s = 1$ 时归结为 $W^(2,2)(Omega)$。范数满足 $norm(u)_(H^1(Omega)) <= norm(u)_(H^(1+s)(Omega))$，常数函数属于全部这些空间且其分数阶范数等于 $H^1$ 范数；这些尺度是严格的，例如半平面边界上的示性函数 $1_([0, 1])$ 属于 $L^2$ 却不属于 $H^(1/2)$，而 $t |-> max(0, t - 1/2)$ 属于 $H^1(0, 1)$ 却不属于 $H^2(0, 1)$。

现在设 $Omega subset X$ 为非空有界 Lipschitz 区域。对 $u, v in H^1(Omega)$ 置 $cal(E)_Omega(u, v) = integral_Omega nabla u dot nabla v dif x$；称 $u$ 弱调和，若它与 $H_0^1(Omega)$ 中所有函数的梯度 $L^2$-正交。给定 $beta in bb(R)$，Robin–Steklov 形式为 $B_(Omega, beta)(u, v) = cal(E)_Omega(u, v) + beta integral_(partial Omega) gamma_Omega u gamma_Omega v dif mu$。非零函数 $u$ 称为变分 Steklov 特征函数、$sigma$ 称为相应特征值，若对所有 $v in H^1(Omega)$ 有 $cal(E)_Omega(u, v) = sigma integral_(partial Omega) gamma_Omega u gamma_Omega v dif mu$。当 $Omega$ 预连通时，Friedrichs–Maz'ya 估计给出：对每个 $beta > 0$，$B_(Omega, beta)$ 在 $H^1(Omega)$ 上强制。由此每个 $u in H^1(Omega)$ 唯一分解为 $u = u_0 + u_"harm"$，其中 $u_0 in H_0^1(Omega)$，$u_"harm"$ 弱调和且在具有相同迹的函数中使 Dirichlet 能量最小。特征函数必弱调和，特征值非负，且谱在移位下不变：$sigma$ 是 Steklov 特征值当且仅当 $sigma + beta$ 是 $B_(Omega, beta)$ 与迹配对的特征值。

#theorem[离散 Steklov 特征基与边界 Poincaré–Wirtinger 不等式][
  设 $Omega subset X$ 为非空有界预连通 Lipschitz 区域，$n >= 1$。则存在由 Steklov 特征函数组成的 $L^2(partial Omega, mu_(partial Omega))$ 的正交规范 Hilbert 基；$sigma_0 = 0$ 是特征值，其特征函数恰为常数。进一步成立尖锐的边界 Poincaré–Wirtinger 不等式：迹与其边界平均之差的 $L^2$ 范数由 Dirichlet 能量控制。此外，每个 Steklov 特征函数在边界上的迹与在区域内部的值都本质有界。
]
#proof[由 Robin 形式的强制性与迹算子的紧性，$gamma_Omega$ 把商空间 $H^1(Omega) / H_0^1(Omega)$ 上的 Dirichlet 型同胚地映到 $L^2(partial Omega)$，于是结论由紧自伴算子的谱定理得到。]

以平面单位圆盘为例，$0$ 是 Steklov 特征值，存在严格正的特征值，而负数（例如 $-1$）不是特征值。

== 多项式的根界、实根性与单位圆上的极值不等式

设 $n >= 1$，$p(X) = sum_(i=0)^n a_i X^i$ 为复系数多项式。记 $norm(p)_2 = sqrt(sum_i abs(a_i)^2)$，$norm(p)_bb(T) = sup_(abs(z) = 1) abs(p(z))$。Parseval 恒等式给出 $ norm(p)_2^2 = frac(1, 2 pi) integral_0^(2 pi) abs(p(e^(i theta)))^2 dif theta $，最大模原理则给出闭单位圆盘上的界 $ abs(p(z)) <= norm(p)_bb(T) $。系数全为正的多项式的根由 Eneström–Kakeya 定理限制在环 $ alpha_n(p) <= abs(w) <= beta_n(p) $ 内，两端由相邻系数之比给出；精确刻画表明，外边界圆上出现根当且仅当使相应系数比达到极值的指标集的最大公因数大于 $1$，此时边界根都是单根。实根性有代数判别：若 $P(X) = sum_(i=0)^n b_i X^i$ 的系数严格为正且 $4 b_(i-1) b_(i+1) < b_i^2$ 对 $1 <= i <= n-1$ 成立，则 $P$ 在实轴上完全分裂，根全为负且互不相同；常数 $4$ 换成等号或更小的数即有反例。

#definition[拉格朗日根界][
对 $n >= 1$ 与实数序列 $a_0, dots, a_n$，定义
$ L(n, a) = 2 max_(0 <= i < n) (max(a_i / a_n, 0))^(1/(n - i)) $。
]

#theorem[根的拉格朗日–柯西界][
设 $a_n > 0$。若 $x >= 0$ 满足 $a_n x^n <= sum_(i < n) a_i x^i$，则 $x <= L(n, a)$。特别地，设 $K$ 为赋范除环，$p in K[X]$ 非零而 $z in K$ 是它的根，则 $ norm(z) <= L(n, (norm(a_i))_i) $，其中 $n$ 是 $p$ 的次数；首项系数为正的实多项式在此界之上严格为正。因子 $2$ 在渐近意义下不可改进。
]
#proof[把最高次项移到不等式一侧，用几何级数控制低次项之和；赋范情形先对系数取范数再套用同一估计。]

#theorem[拉盖尔型导数不等式][
设 $g in bb(R)[X]$ 的次数为 $m$，且 $g$ 在实轴上完全分裂。则对任意 $x in bb(R)$，
$ (m - 1) g'(x)^2 - m g(x) g''(x) >= 0 $。
若 $f$ 的次数为 $m$、在实轴上完全分裂且 $x_0$ 是它的根，则
$ 3 (m - 2) f''(x_0)^2 - 4 (m - 1) f'(x_0) f'''(x_0) >= 0 $。
]
#proof[把 $g$ 写成 $c product_i (X - r_i)$，将 $g'/g$ 与 $g''/g$ 表成根的幂和，再应用柯西–施瓦茨不等式；根处的三阶形式由除去线性因子后的二阶表达式得到。]

#theorem[单位圆上的极值不等式][
设 $p in bb(C)[X]$ 的次数不超过 $n$。则 $ abs(a_0) + abs(a_n) <= norm(p)_bb(T) $；$ norm(p')_bb(T) <= n norm(p)_bb(T) $，且等号成立当且仅当 $p = a_n X^n$；若 $p$ 在开单位圆盘内没有根，则后一界可改进为 $ norm(p')_bb(T) <= frac(n, 2) norm(p)_bb(T) $。
]
#proof[第一个不等式由 $p$ 与其共轭倒数多项式在单位圆上的对称性得到，第二个由同一对称性配合导数的对偶公式推出。]

与之相关，判别式满足 $ abs("Disc"(p)) <= n^n M(p)^(2n-2) $，并在 $X^n - 1$ 处取等，由此可得不同根之间的显式分离下界。单位圆上非负的三角多项式可以写成某个多项式模的平方；而对共轭倒数多项式，其根全在单位圆上等价于导数的根全在闭单位圆盘内。Bernstein 基给出另一种包络：多项式在 $[0, 1]$ 上的值总落在其 Bernstein 系数的凸包内，Legendre 展开经基变换矩阵转换后可得到同样的安全包络与端点取等的精确判据。

#theorem[Beraha–Kahane–Weiss 定理][
设 $k >= 2$，$alpha_1, dots, alpha_k$ 与 $lambda_1, dots, lambda_k$ 为非零复多项式，且任意两个不同的 $lambda_i, lambda_j$ 不相差模为 $1$ 的常数因子。令 $P_n = sum_(j=1)^k alpha_j lambda_j^n$。序列 $(P_n)$ 的根极限集由两类点组成：在该点处有唯一一项严格占优，或至少有两项同时达到最大模且它们的比值所生成的单位元子群无限。
]
#proof[严格占优时用占优项控制 $P_n$ 的模并应用辐角原理；并列时在局部把 $P_n$ 化为指数和，再由局部解析形式的零点存在定理得到结论。]

#example[][
序列 $1 + X^n$ 的根极限集是单位圆 $lr(\{ z in bb(C) | abs(z) = 1 \})$；交错常数序列 $1 + (-1)^n$ 的根极限集为空，说明不成比例的假设不可省；单项序列 $X^n$ 的根极限集是 $lr(\{0\})$，说明 $k >= 2$ 不可省。
]

== 一元多项式的根定位、零点分布与插值界

本节汇集由系数直接控制零点位置的判据。先记 $p(X) = sum_(k=0)^n a_k X^k$。

#definition[系数比界与根界半径][设 $n >= 1$。称 $alpha_n(p) = min_(0 <= k < n) frac(a_k, a_(k+1))$ 与 $beta_n(p) = max_(0 <= k < n) frac(a_k, a_(k+1))$ 分别为 $p$ 的下、上比界。对赋范除环 $K$ 上的非零多项式，Fujiwara 半径 $B_"Fuj"(p)$ 由各系数绝对值与首项系数绝对值之比的 $n$ 次根给出，Kojima 半径 $B_"Koj"(p)$ 由相邻系数绝对值之比给出；零次多项式的两个半径均约定为 $0$。]

#theorem[Eneström–Kakeya 圆环与 Fujiwara–Kojima 根界][若 $a_k > 0$ 对 $0 <= k <= n$ 成立，则 $p$ 的每个复根 $z$ 满足 $alpha_n(p) <= norm(z) <= beta_n(p)$。对 $K$ 上任意非零多项式，每个根 $z in K$ 满足 $norm(z) <= B_"Fuj"(p)$；若 $a_k != 0$ 对 $1 <= k <= n$ 成立，则还有 $B_"Fuj"(p) <= B_"Koj"(p)$ 及 $norm(z) <= B_"Koj"(p)$。]

#proof[比较 $p(z)$ 与 $z p(z)$ 各项的模长即得比界圆环；Fujiwara 界来自按 $n$ 次根配对估计各项，Kojima 界是同一估计改用相邻系数之比。]

系数非负且单调不减时，上述圆环退化为单位圆盘。Rouché 定理给出另一类计数：若 $k <= n$，$r > 0$，且 $sum_(j != k) norm(a_j) r^j < norm(a_k) r^k$，则 $p$ 在开圆盘 $norm(z) < r$ 中恰有 $k$ 个根，按重数计；若 $r_1 < r_2$ 在同一指标 $k$ 处都满足这一优势不等式，则闭圆环 $r_1 <= norm(z) <= r_2$ 中没有零点。整系数方面，Perron 判据指出：首一且 $p(0) != 0$ 的整系数多项式，若 $norm(a_(n-1)) > 1 + sum_(j=0)^(n-2) norm(a_j)$，则在整系数多项式环中不可约，因而在有理数域上也不可约。

正根的位置可由系数的变号控制。称 $p$ 在次数 $k$ 处有一次变号，如果次数小于 $k$ 的系数全为非正且至少有一个为负，而次数不小于 $k$ 的系数全为非负且至少有一个为正。

#theorem[单变号多项式的正根][若 $p$ 在 $k$ 处有一次变号，则函数 $x mapsto p(x) / x^k$ 在 $(0, infinity)$ 上严格递增，故 $p$ 在 $(0, infinity)$ 上有唯一根 $r$，并且 $p(x) < 0$ 对 $0 < x < r$ 成立，$p(x) > 0$ 对 $x > r$ 成立。]

#proof[把 $p(x) / x^k$ 写成低次负项与高次正项之和，前者在 $(0, infinity)$ 上递减而后者递增，且两者不同时为常数。]

由此可得根的分离：若 $p$、$q$ 各有一次变号，且 $s > 0$ 满足 $p(s) > 0 > q(s)$，则 $p(x) <= 0$ 蕴涵 $q(x) < 0$。将 $X$ 换成 $X + 1$，同一论证给出 $(1, infinity)$ 上的唯一性与分离；这一平移可由整系数表上的 Horner 迭代计算，相应的变号条件与非负系数条件都有可判定的布尔检验。

系数长度的估计来自 Lagrange 插值，记 $norm(p)_1 = sum_k norm(a_k)$。

#theorem[Sherstov 一致网格系数长度界][设 $n >= 1$，$p$ 的次数不超过 $n$，且在 $n + 1$ 个等距节点 $j / n$（$0 <= j <= n$）上有 $norm(p(j / n)) <= M$，则 $norm(p)_1 <= (4 e)^n M$，且每个系数满足 $norm(a_k) <= (4 e)^n M$。]

#proof[节点分离积等于 $j! (n - j)! / n^n$，由此估计各 Lagrange 基多项式的系数长度并求和；更精细的估计可再省去因子 $2$。]

在整段 $[0, 1]$ 上有界的多项式满足同样形状的界，经仿射拉回 $X mapsto a + (b - a) X$ 即得任意紧区间 $[a, b]$ 上的版本。

另一类节点是移位的 $n$ 次单位根 $Omega_(n, epsilon) = lr(\{ omega in bb(C) | omega^n = epsilon \})$。当 $epsilon != 0$ 时它恰有 $n$ 个元素，并满足正交关系：$sum_(omega^n = epsilon) omega^m$ 在 $n divides m$ 时等于 $n epsilon^(m / n)$，否则为 $0$。根积恒等式 $product_(xi != omega) (omega - xi) = n epsilon / omega$ 则给出 Lagrange 基多项式的显式分解 $(X - omega) L_omega(X) = frac(omega, n epsilon) (X^n - epsilon)$。当 $norm(epsilon) = norm(z) = 1$ 时，Newman 恒等式给出 $sum_omega norm(L_omega(z))^2$ 的精确值；该恒等式对单位根的一般子集不成立，$lr(\{1, i\})$ 便是反例。作为推论，由这些节点上的点值表示的线性泛函，其单位圆对偶范数有精确上界，并在次数 $d >= 2 n - 1$ 时可达。

零点分布用计数测度描述。对 $N$ 次复多项式 $P$，令 $nu_P = frac(1, N) sum_zeta delta_zeta$，其中 $zeta$ 遍历 $P$ 的根并按重数计；再令 $L(P) = norm(P)_1 / sqrt(norm(a_0) norm(a_N))$，当 $a_0 != 0$ 且 $N >= 1$ 时有 $L(P) >= 2$。

#theorem[Rosenbloom–Jensen 径向界][设 $P(0) != 0$，$N >= 1$，$0 < rho <= 1$，并记 $R(1, rho) = lr(\{ z | 1 - rho < norm(z) < 1 + rho \})$。则 $1 - nu_P(R(1, rho)) <= frac(2 "log" L(P), "log"(1 + rho) N)$；把分母换成 $rho N$ 时，常数 $3$ 仍然成立。]

#proof[由 Jensen 公式把圆环内的零点数与 "log" L(P) 联系起来，再对圆环的内外半径分别估计。]

分母中常数 $1$ 的非正式说法不成立，$P = X - 2$、$rho = 1$ 即为反例。角方向上，若 $P$ 的根在每个扇形中的比例与均匀分布之差由 $C sqrt("log" L(P) / N)$ 控制，则对任意有界 Lipschitz 函数，积分 $integral f dif nu_P$ 与单位圆均匀测度下的积分之差也受同型估计控制。分圆序列 $X^(m+1) - 1$ 在单位圆附近均匀聚集，而 $X - 2$ 不是。

自反演多项式的情形由系数对称性控制。设 $p$ 非零，其共轭倒置多项式等于 $omega p$，其中 $norm(omega) = 1$，并记 $cal(S)_p(c, d) = sum_(j=0)^n norm(c a_j - d^(n - j) a_n)$。

#theorem[Schinzel–Lakatos 单位圆判据][若存在 $norm(d) = 1$ 使 $cal(S)_p(c, d) <= norm(a_n)$，则 $p$ 的全部复根都在单位圆上；若不等式严格，则这些根都是单根。对实系数自倒数多项式，条件 $sum_(i=0)^n norm(a_i - a_n) <= norm(a_n)$ 给出同样结论。]

#proof[把 $p$ 与其共轭倒置多项式的适当倍数相减，用 $cal(S)_p$ 控制差值在单位圆上的模，再由根关于 $z mapsto 1 / overline(z)$ 的对称性排除圆内与圆外的根；严格不等式使判别式不退化。]

对称系数列若全变差 $sum_(j=1)^m norm(a_j - a_(j-1)) < 2 a_0$，则相应多项式的单位圆根都是单根；$(X + 1)^2$ 说明 Lakatos 条件中的严格不等号不可减弱。

最后考虑多项式递推。设 $P_n$ 是 $k$ 阶多项式递推给出的复系数多项式序列，$k >= 2$。Beraha–Kahane–Weiss 定理断言，在特征多项式的占优性条件下，$P_n$ 的零点集随 $n$ 趋于无穷收敛到由特征值模的比较所确定的极限集；证明先在无零圆盘上建立 Montel 型包络，再作全局化。实系数方面，首一实多项式的 Schur–Cohn Hermite 矩阵正定当且仅当它的全部根位于开单位圆盘内，同一矩阵还满足与伴随矩阵的 Stein–Lyapunov 恒等式及 Bezoutian 恒等式。

== 临界值、三次根、对偶 Bernstein 基与乘子不等式

设 $f$ 是拓扑空间上的实值函数。称 $a$ 是 $f$ 的严格局部极小点，若在 $a$ 的某个去心邻域上恒有 $f(a) < f(x)$；严格局部极大点类似。记 $cal(A) q$ 为实多项式 $q$ 锚定在原点的形式原函数，即 $cal(A)(sum a_n X^n) = sum frac(a_n, n+1) X^(n+1)$。它满足微积分基本定理，并且当 $q != 0$ 时其次数为 $op("deg") q + 1$。

#definition[结点导数多项式与临界增量][
给定结点组 $y = (y_0, ..., y_(M-1)) in bb(R)^M$，令
$ D_y (X) = (M+1) product_(k=0)^(M-1) (X - y_k), quad L_(y,j)(X) = (M+1) product_(k != j) (X - y_k), quad P_y = cal(A)(D_y). $
当结点互异时，$L_(y,j)$ 张成次数不超过 $M-1$ 的实多项式空间，且 $D_y = sum_j L_(y,j)$。记 $cal(C)_m$ 为由各分量严格为正且严格递增的 $u in bb(R)^m$ 构成的开集；在 $u$ 之前添上 $0$ 得结点组 $tilde(u)$，临界增量映射 $Phi_m$ 的第 $i$ 个分量为
$ (-1)^(m-i) (P_(tilde(u))(tilde(u)_(i+1)) - P_(tilde(u))(tilde(u)_(i))). $
]

#theorem[结点多项式的极值与临界增量映射][
以 $(y,x)$ 为变量的函数 $P_y(x)$ 在 $bb(R)^M times bb(R)$ 上光滑，其沿 $(v, upright("d")x)$ 的方向导数为
$ D_y(x) upright("d")x - sum_j v_j cal(A)(L_(y,j))(x). $
若 $y$ 严格递增，则 $D_y$ 在每个 $(y_i, y_(i+1))$ 上符号严格交错，每个结点都是 $P_y$ 的严格局部极值点，函数 $(-1)^(m-i) P_y$ 在 $[y_i, y_(i+1)]$ 上严格单调，且 $P_y(t) -> +infinity$ 当 $t -> +infinity$。此外 $Phi_m$ 光滑，且在 $cal(C)_m$ 上各分量严格为正。
]
#proof[符号交错性来自 $D_y$ 在相邻结点之间恰有一个单根，结点两侧的变号给出严格局部极值与逐段单调性。方向导数由对各 $y_j$ 求导并应用乘积法则得到，光滑性则由多项式函数的光滑复合推出。]

实三次多项式 $P(X) = a X^3 + b X^2 + c X + d$ 的两个协变式为
$ Delta_0 = b^2 - 3 a c, quad Delta_1 = 2 b^3 - 9 a b c + 27 a^2 d, $
它们满足恒等式 $27 a^2 op("disc")(P) = 4 Delta_0^3 - Delta_1^2$；当 $a != 0$ 且判别式为正时 $Delta_0 > 0$。令
$ rho = frac(-Delta_1, 2 (sqrt(Delta_0))^3), quad theta = frac(op("arccos") rho, 3) in [0, pi/3], $
并定义
$ w_1 = frac(-b + 2 sqrt(Delta_0) cos(theta + 2 pi / 3), 3 a), quad w_2 = frac(-b + 2 sqrt(Delta_0) cos(theta + 4 pi / 3), 3 a), quad w_3 = frac(-b + 2 sqrt(Delta_0) cos theta, 3 a). $

#theorem[三次多项式的有序实根][
设 $a > 0$，$op("disc")(P) >= 0$ 且 $Delta_0 > 0$。则 $rho in [-1,1]$，$w_1 <= w_2 <= w_3$，并且
$ P(X) = a (X - w_1)(X - w_2)(X - w_3). $
三根两两不同当且仅当判别式为正；判别式为零时恰有一对重根，当 $Delta_1 > 0$ 时为 $w_2 = w_3$，其余情形由对称性得到。若判别式为正，则 $P(z) < 0$ 当且仅当 $z < w_1$ 或 $z in (w_2, w_3)$，而 $P(z) > 0$ 当且仅当 $z in (w_1, w_2)$ 或 $z > w_3$。此外，$w_1$ 在系数连续且 $a > 0$、$Delta_0 > 0$ 的任意子集上连续。
]

根的次序来自 $theta in [0, pi/3]$ 时三个余弦值的次序，分解式则由和为零、两两乘积之和为 $-3/4$、积为 $frac(1,4) cos(3 theta)$ 这三条三角恒等式给出。

在 $[0,1]$ 上，$L$ 次 Bernstein 多项式 $B_(L,i)(X) = binom(L,i) X^i (1-X)^(L-i)$ 的 Gram 矩阵是 Hilbert 矩阵在 Bernstein 基下的像，而单项式 Gram 矩阵的 $(a,b)$ 元为 $integral_0^1 x^(a+b) dif x = frac(1, a+b+1)$；以各 $B_(L,i)$ 的单项式系数为行的上三角换基矩阵可逆。Jüttler 的正交原子为
$ p_(L,k)(X) = sum_(j=k)^L (-1)^j binom(L+k+1, L-j) binom(L-k, L-j) X^j (1-X)^(L-j), $
它等于 $(-1)^L X^k$ 乘以参数为 $(2k+2, 1, L-k)$ 的平移 Jacobi 多项式。反复分部积分给出原子两两正交且 $norm(p_(L,k))_2^2 = frac(1, 2k+1)$；以 $A$ 记把 Bernstein 基变为原子的矩阵、$G$ 记其 Gram 矩阵，则 $A G A^"T" = op("diag")(frac(1, 2k+1))_k$。存在显式系数 $C_(L,ell,j)$，使 $D_(L,j) = sum_(ell=0)^L C_(L,ell,j) B_(L,ell)$ 与 Bernstein 基在 $L^2([0,1])$ 上严格双正交，且这样的 $D_(L,j)$ 在次数不超过 $L$ 的多项式中唯一；此外 $integral_0^1 D_(L,j)(x) dif x = 1$，$sum_(j=0)^L D_(L,j) = L + 1$，跨次数配对也有显式闭式。

若 $p = sum_(k=0)^n p_k X^k in bb(C)[X]$ 满足 $abs(p_k) = 1$，称 $p$ 为 $n$ 次 Kahane 多项式，其全体记为 $cal(K)_n$；系数取 $plus.minus 1$ 的实多项式构成 $cal(L)_n subset cal(K)_n$。Parseval 恒等式给出 $frac(1, 2 pi) integral_0^(2 pi) abs(p(e^(i t)))^2 dif t = n + 1$，从而 $sqrt(n+1) <= op("max")_(abs(z)=1) abs(p(z))$，且单位圆上的最小模不超过 $sqrt(n+1)$；当 $n >= 1$ 时，不存在在单位圆上恒取模 $sqrt(n+1)$ 的 Kahane 多项式。Euler 导数 $D = X frac(upright("d"), upright("d") X)$ 满足 $(D^m p)_k = k^m p_k$，故 $norm(D^m p)_2^2 = sum_(k=0)^n k^(2m)$，而离散 Riemann 和 $frac(1, n^r (n+1)) sum_(k=0)^n k^r$ 趋于 $frac(1, r+1)$。若 $(P_n)$ 是 $cal(K)_n$ 中的超平坦序列，即 $abs(P_n(z))$ 在单位圆上一致趋于其最大模，则 Erdélyi 的 Bernstein 因子渐近给出 $lim_(n -> infinity) frac(norm(P_n')_(bb(T)), n norm(P_n)_(bb(T))) = 1$，对每个 $q > 0$ 的单位圆 $L^q$ 范数以及各阶导数的相应比值同样如此。系数单模性不可省：$R_n = 1 + sqrt(n+1) X^(floor(n/2)) + X^n$ 仍超平坦，而 $D_n = sum_(k=0)^n X^k$ 不超平坦，且 $frac(norm(D_n')_(bb(T)), n norm(D_n)_(bb(T))) = frac(1,2)$。与之相关，若整函数 $g$ 满足 $g(0) = 1$、在实轴上模为 $1$、在上半平面模不超过 $1$ 且为指数型，则 $g(z) = op("exp")(i c z)$，其中 $c in [0,1]$ 唯一。

对 $p in bb(C)[X]$ 与 $0 <= q < infinity$，单位圆 Hardy 平均范数在 $q > 0$ 时为 $norm(p)_(H^q(bb(T))) = (frac(1, 2 pi) integral_0^(2 pi) abs(p(e^(i theta)))^q dif theta)^(1/q)$，在 $q = 0$ 时取 Mahler 测度 $M(p)$；它非负，$M(p) <= norm(p)_(H^q(bb(T)))$，随 $q$ 单调不减，在 $q = 0$ 处右连续，且为零当且仅当 $p = 0$。Arestov 的 $n$ 次乘子算子为 $M_gamma (sum a_k X^k) = sum_(k=0)^n gamma_k a_k X^k$，其边界范数常数为 $norm(gamma)_n = op("max")(abs(gamma_0), abs(gamma_n))$。称 $gamma$ 是容许的，若它恒为零，或 $M_gamma$ 保持根落在闭单位圆内，或保持根落在闭单位圆外；这一性质在共轭倒数反射下不变。

#theorem[Arestov 不等式][
设 $gamma$ 为容许的 $n$ 次乘子，$p$ 为次数不超过 $n$ 的复多项式。则
$ M(M_gamma p) <= norm(gamma)_n M(p), $
并且对每个 $q > 0$ 有 $norm(M_gamma p)_(L^q(bb(T))) <= norm(gamma)_n norm(p)_(L^q(bb(T)))$；结合 $q -> 0^+$ 时的右连续性，同一估计对整个 Hardy 尺度 $0 <= q < infinity$ 成立。
]
#proof[对任意凸的非减函数 $psi$，先用 Jensen–Fubini 截断恒等式把 $op("log") abs(M_gamma p)$ 的积分化为平移多项式的 Mahler 测度，再用二进分段线性凸函数逼近 $psi$ 并由单调收敛取极限，即得一般的凸单调积分不等式。取 $psi(t) = op("exp")(q t)$ 得 $L^q$ 情形，令 $q -> 0^+$ 得 $q = 0$ 的情形。]

取 $gamma_k = k$：由 Gauss–Lucas 定理它是容许的，且在次数不超过 $n$ 的多项式上 $M_gamma p = X p'$，故对一切 $q >= 0$ 有 $norm(p')_(H^q(bb(T))) <= n norm(p)_(H^q(bb(T)))$。更一般地，Rahman 算子的单项式乘子 $mu_k = c_0 + frac(c_1 n, 2) k + frac(c_2 (n/2)^2, 2) k(k-1)$ 也是容许的，其边界常数等于特征多项式在 $n/2$ 处的模，因而同样满足上述收缩估计。反之，非容许的乘子可以使该估计严格失效。

== 零点受限多项式类的极值不等式、矩增长与稳定性

#definition[零点受限类与区间矩增长][
设 $K subset.eq bb(C)$。记 $Pi_n(K)$ 为次数恰为 $n$、全部复根落在 $K$ 中的复多项式之集；取 $K = [-1, 1]$ 时记作 $Pi_n$，取闭单位上半圆盘 $D^+ = lr(\{ z in bb(C) | abs(z) <= 1 and "Im" z >= 0 \})$ 时记作 $Pi_n(D^+)$。对 $[a, b]$ 上的复值函数 $f$ 与自然数 $p$，令
$ M_p(f; a, b) = integral_a^b f(x)^p dif x, quad Gamma(f; a, b) = op("limsup")_(p -> infinity) abs(M_p(f; a, b))^(1/p). $
]

这些类关于根约束集单调；若 $K$ 是实凸集，则由 Gauss–Lucas 定理，求导把 $Pi_n(K)$ 映入 $Pi_(n-1)(K)$，特别地 $Pi_n subset.eq Pi_n(D^+)$。紧区间上的连续函数属于每个 $L^p$，且非零多项式的 $L^p$ 范数严格为正。

实指数多项式 $f(t) = sum_i c_i e^(lambda_i t)$ 提供了另一类工具。它们光滑，求导使零点重数减一，乘以 $e^(mu t)$ 不改变重数；带重数的 Rolle 定理于是给出 Laguerre 变号规则：当 $lambda_0 < dots < lambda_(m-1)$ 严格递增时，$f$ 在任意有限实零点集上的重数之和不超过系数列的变号数，从而不超过 $m - 1$（Pólya–Szegő 界）。此外，若 $x_0 < dots < x_(n-1)$ 与 $y_0 < dots < y_(n-1)$ 严格递增，则矩阵 $(e^(x_i y_j))$ 的行列式严格为正。

角分布的估计依赖一个盒核的 Parseval 恒等式：对 $0 < delta <= 2 pi$，
$ sum_(k=1)^infinity lr((frac(sin(k delta / 2), k delta / 2)))^2 = frac(pi, delta) - frac(1, 2). $
帐篷核 $K_delta(t) = max(frac(1, delta) - frac(abs(t), delta^2), 0)$ 支在 $[-delta, delta]$ 上且积分为 $1$；其 $2 pi$-周期化在 $[-pi, pi]$ 上与之一致，非零 Fourier 系数为 $frac(1, 2 pi) lr((frac(sin(n delta / 2), n delta / 2)))^2$，且绝对可和。卷积 $W(a, b, delta, theta) = integral_a^b K_delta(theta - u) dif u$ 非负、$2 pi$-周期，并在 $[a + delta, b - delta]$ 上不小于 $1$。

#theorem[加权 Turán 不等式][
对任意 $n >= 1$ 与 $P in Pi_n$，
$ norm(P'(x) sqrt(1 - x^2))_(L^infinity([-1, 1])) >= A_infinity(n) norm(P)_(L^infinity([-1, 1])), $
其中 $A_infinity(n) = frac(sqrt(n), sqrt(2)) lr((1 - frac(1, 2 n)))^(n - 1/2)$ 满足 $frac(sqrt(n), sqrt(2 e)) < A_infinity(n) <= frac(sqrt(n), sqrt(2))$。对 $1 <= p < infinity$，
$ norm(P'(x) (1 - x^2)^((p - 1)/(2 p)))_(L^p([-1, 1])) >= A_p(n) norm(P)_(L^infinity([-1, 1])), $
其中 $A_p(n) = n "B"lr((frac((2 n - 1) p + 1, 2), frac(p + 1, 2)))^(1/p)$，$A_1(n) = 1$，$A_p(n) -> A_infinity(n)$（$p -> infinity$），且 $A_p(n) = Theta(n^((1 - 1/p)/2))$。两式在 $P(X) = (X + 1)^n$ 处取等。
]
#proof[
极值核 $g_n(theta) = n cos^(2 n - 1)(theta / 2) sin(theta / 2)$ 在 $[0, pi]$ 上非负，其 $L^p$ 范数恰为 $A_p(n)$，并在 $[0, pi]$ 上取到 $A_infinity(n)$；对实零点三角多项式在全局最大点附近作逐点斜率估计即可得到所需下界。
]

下水平集的测度由有理函数的精确测度恒等式控制。Borwein 与 Boole 的恒等式给出带简单实极点与正留数的有理函数的下水平集与上水平集的 Lebesgue 测度；配合把单位圆盘映到下半平面的 Cayley 变换以及实部为正的解析函数的调和弱型 $(1, 1)$ 界，可以得到如下结果。

#theorem[对数导数的下水平集测度][
设 $n >= 1$。若 $P in Pi_n$，则对任意 $alpha > 0$，
$ m lr(\{ x in [-1, 1] | (1 - x^2) abs(P'(x) / (n P(x))) <= alpha \}) <= 2 alpha, $
且常数 $2$ 最佳：对 $P(X) = X^2 - 1$ 与 $0 < alpha <= 1$，该集合的测度恰为 $2 alpha$。若 $P in Pi_n(D^+)$，则
$ m lr(\{ x in [-1, 1] | abs(P'(x) / (n P(x))) <= alpha \}) < 15 pi alpha, $
并且 $norm(P')_(L^infinity([-1, 1])) > sqrt(frac(2, 135 pi)) sqrt(n) norm(P)_(L^infinity([-1, 1]))$。
]

#theorem[Erdős–Turán 角分布不等式][
设 $P in bb(C)[X]$ 的次数 $n >= 1$ 且 $P(0) != 0$，以 $N_P(alpha, beta)$ 记 $P$ 的根（计重数）中辐角落在闭弧 $[alpha, beta] subset [0, 2 pi]$ 内的个数。则偏差 $abs(N_P(alpha, beta) - frac(beta - alpha, 2 pi) n)$ 被一个由 $n$、$P$ 在单位圆周上的确界高度与 $abs(P(0))$ 构成的量控制，常数可取为 $C = 4 / sqrt(pi)$，较弱的形式为 $C = 8 / pi$ 与经典的 $C = 16$。对极值余弦三角多项式 $T(theta) = plus.minus 2 cos(m theta) + sum_(j = -m + 1)^(m - 1) a_j e^(i j theta)$ 的零点，同样的不等式成立。
]
#proof[
用帐篷核的周期化及其 Fourier 系数展开构造主控函数，由 Parseval 恒等式与分部求和估计高度，再对弧的指示函数作 Fourier 逼近。
]

矩增长的严格正性依赖复平面上的全纯延拓。取 $r_0 > 0$ 小于临界值与端点值的一切非零模数，则闭下水平集紧，且在其上导数有按根重数的下界；对数裂缝走廊 $lr(\{ u in bb(C) | "Re" u < log r_0 or abs("Im" u) < epsilon_0 \})$ 关于实基点 $log(r_0 / 2)$ 星凸且单连通，因而可以在其上全纯地提升根与对数的分支。

#theorem[Müger–Tuset 矩增长定理][
设 $a < b$。若 $f$ 在 $[a, b]$ 上连续且取实值，则 $Gamma(f; a, b) = sup_(x in [a, b]) abs(f(x))$。若 $P$ 是非零复多项式，则 $0 < Gamma(P; a, b) <= norm(P)_(L^infinity([a, b]))$；当 $P$ 的系数全为实数，或 $op("deg") P <= 1$ 时等号成立。
]
#proof[
上界由积分的指数型估计得到；严格正性则把单位区间上的 Cauchy 变换作部分分式分解，并在上述走廊上延拓其对数增长。
]

#theorem[Aissen–Schoenberg–Whitney 定理][
实序列 $a_0, a_1, dots$ 称为 Pólya 频率序列，若其上三角 Toeplitz 矩阵 $(a_(j - i))$ 的一切有限子式非负。非零实多项式 $p$ 的系数序列是 Pólya 频率序列，当且仅当 $p$ 的根全为非正实数；有限序列的情形对其生成多项式同样成立。
]

Pólya 频率序列的各项非负且对数凹。与之相邻的是 Hurwitz 稳定性：非零实多项式称为 Hurwitz 稳定的，若其一切复根的实部严格为负。首项系数为正的实多项式 $p$ 是 Hurwitz 稳定的，当且仅当其 Hurwitz 矩阵的顺序主子式 $Delta_1, dots, Delta_k$ 全为正；等价地，其 Hermite–Biehler 偶部与奇部互素、实根交错，亦即 Cauchy 指标达到 $k$，而 Routh 约化保持该判据。由此，若实方阵特征多项式的 Hurwitz 主子式全为正，则线性方程组 $y' = A y$ 的解指数衰减并趋于零。

== Rudin–Shapiro 多项式的刚性、矩与均匀分布

设 $P_0 = Q_0 = 1$，并由耦合递推 $P_(k+1) = P_k + X^(2^k) Q_k$、$Q_(k+1) = P_k - X^(2^k) Q_k$ 归纳定义两列复系数多项式。称 $p$ 为参数 $n$ 的酉模多项式，若 $"deg" p <= n$ 且 $abs(p_j) = 1$（$0 <= j <= n$）；此时 $p$ 恰为 $n$ 次，其系数向量的 $ell^2$ 范数等于 $sqrt(n + 1)$。$P_k$ 是参数 $2^k - 1$ 的酉模多项式，故 $X P_k$ 是 $2^k$ 次 Littlewood 多项式。

#theorem[单位圆上的范数恒等式][对任意 $abs(z) = 1$，有 $abs(P_k(z))^2 + abs(Q_k(z))^2 = 2^(k+1)$；等价地，对一切实数 $t$ 有 $abs(P_k(e^(i t)))^2 + abs(Q_k(e^(i t)))^2 = 2^(k+1)$。]

#proof[对 $k$ 归纳：递推式在单位圆上给出 $abs(P_(k+1)(z))^2 + abs(Q_(k+1)(z))^2 = 2 (abs(P_k(z))^2 + abs(Q_k(z))^2)$，而初值为 $2$。]

由反演关系 $Q_k(-z) = (-1)^(k-1) z^(2^k - 1) P_k(z^(-1))$（$k >= 1$）得 $abs(Q_k(-z)) = abs(P_k(z))$，因而 $P_k$ 与 $Q_k$ 的 $L^q$ 范数相等，Mahler 测度也相等。令 $u_k(t) = P_k(e^(i t)) / sqrt(2^(k+1))$，$v_k(t) = Q_k(e^(i t)) / sqrt(2^(k+1))$，则 $(u_k(t), v_k(t))$ 恒在单位球面上，$u_k$ 连续且以 $2 pi$ 为周期。二进谱由如下消失现象刻画：双次数为 $(a, b)$ 的单项式 $u^i v^(a - i) overline(u)^j overline(v)^(b - j)$ 与 $e^(- i ell 2^k t)$ 之积的积分，在 $ell$ 落在 $lr([-b, a])$ 之外时为零。实系数多项式的模平方水平集总是有限的：若 $p(0) != 0$ 且 $"deg" p >= 1$，则 $abs(p(e^(i t)))^2 = c$ 在 $lr([0, 2 pi))$ 内的解不超过 $2 "deg" p$ 个；特别地，$abs(P_k(e^(i t)))^2 = c$ 在一个周期内至多有 $2^(k+1) - 2$ 个解。

双齐次形式 $F(u, v, u', v') = sum_(i, j) c_(i j) u^i v^(a - i) u'^j v'^(b - j)$ 的系数表按 Bombieri 权 $sqrt(binom(a, i) binom(b, j))$ 正交化。

#definition[Bombieri 空间与 Walsh 替换][双次数 $(a, b)$ 的双齐次形式空间在内积 $lr((F, G)) = sum_(i, j) overline(c_(i j)) d_(i j) / (binom(a, i) binom(b, j))$ 下是有限维复 Hilbert 空间，记作 $cal(B)_(a, b)$。把 $(u, v, u', v')$ 换成 $((u + v) / sqrt 2, (u - v) / sqrt 2, (u' + v') / sqrt 2, (u' - v') / sqrt 2)$ 所诱导的代入算子 $U_(a, b)$ 保持该内积，因而是酉算子。]

#theorem[函数方程的刚性][设 $d >= 1$ 且 $abs(mu) = 1$。若有限支撑的 Laurent 族 $F_ell$（$ell in s$）由 $d$ 次齐次形式组成，且 $sum_(ell in s) mu^ell F_ell(x, y)$ 满足齐次 Rudin–Shapiro 函数方程，则 $F_ell = 0$ 对一切 $ell in s$ 成立；$d = 0$ 时非零常数已给出反例。设 $abs(zeta) = 1$，若双次数为 $(a, b)$ 的 Laurent 族 $Psi_ell$ 满足双齐次函数方程，则当 $a != b$ 时 $Psi_ell = 0$ 对一切 $ell$ 成立；当 $a = b$ 时该族仅在 $ell = 0$ 处非零，且 $Psi_0 = c (u u' + v v')^a$。]

#proof[齐次情形由 $d + 1$ 个形式 $(x + y)^(d - r) (x - y)^r$ 的线性无关性及齐次多项式系数的唯一性推出。双齐次情形先注意：沿斜对角线 $(x, y, -y, x)$ 消失的双次数 $(a + 1, b + 1)$ 形式必以 $u u' + v v'$ 为因子，比较系数即得非对角结论；对角情形唯一的不变形式是 $(u u' + v v')^a$。]

把各频率层拼成 $cal(W)_(a, b) = plus.o.big_(ell = -b)^a cal(B)_(a, b)$，并以 $Pi_r$ 记权为 $(a - i) - (b - j) = r$ 的单项式所张成子空间上的正交投影。定义转移算子 $(T_(a, b) x)_ell = U_(a, b) (sum_(r = -b)^a Pi_r x_(2 ell - r))$。

#lemma[Bombieri 转移算子][算子 $T_(a, b)$ 是收缩：$norm(x)^2 - norm(T_(a, b) x)^2$ 等于所有满足 $2 divides.not (m + r)$ 的分量 $Pi_r x_m$ 的范数平方之和。因此 $T_(a, b)$ 的酉模特征向量恰对应函数方程的解：$a != b$ 时不存在非零者；$a = b$ 时它们都是零频率上的向量 $E_a$（对应 $(u u' + v v')^a$）的倍数，特征值为 $1$。]

记 $Phi_k$ 为第 $k$ 个二进傅里叶矩向量，其第 $ell$ 层的系数为 Bombieri 权乘以 $u_k^i v_k^(a - i) overline(u_k)^j overline(v_k)^(b - j)$ 与 $e^(- i ell 2^k t)$ 之积的积分平均。递推关系 $Phi_(k+1) = T_(a, b) Phi_k$ 给出 $Phi_k = T_(a, b)^k Phi_0$。有限维空间上的收缩算子若没有模为 $1$ 的特征值，则其迭代趋于零；结合上述分类，并注意 $lr((E_a, Phi_0)) = 1$ 与 $norm(E_a)^2 = a + 1$，即得如下定理。

#theorem[Rodgers 混合矩定理][当 $k -> infinity$ 时，
$ 1 / (2 pi) integral_0^(2 pi) u_k(t)^a overline(u_k(t))^b dif t -> delta_(a, b) / (a + 1). $]

#corollary[闭圆盘上的连续均匀分布与 Saffari 渐近][设 $overline(D)$ 为闭单位圆盘。对任意连续函数 $f : overline(D) -> CC$，有
$ 1 / (2 pi) integral_0^(2 pi) f(u_k(t)) dif t -> 1 / pi integral_(overline(D)) f(z) dif A(z). $
特别地，对任意 $q > 0$ 有 $M_q(P_k) / sqrt(2^(k+1)) -> (q / 2 + 1)^(-1 / q)$。]

#proof[圆盘上的单项式积分满足 $1 / pi integral_(overline(D)) z^a overline(z)^b dif A(z) = delta_(a, b) / (a + 1)$，故混合矩定理经多项式逼近推广到连续函数；取 $f(z) = abs(z)^q$ 并作径向代换即得 $L^q$ 渐近。]

连续性假设还可以减弱。若 $E$ 是开单位圆盘内的 Jordan 可测集（边界面积为零），则 $u_k(t) in E$ 的时刻集合的测度趋于 $2 m_2(E)$，这就是 Montgomery 均匀分布定理；其平方模形式断言，对 $0 <= alpha <= beta <= 1$，$abs(u_k(t))^2 in lr([alpha, beta])$ 的时刻测度趋于 $2 pi (beta - alpha)$，从而 $abs(P_k(e^(i t)))^2$ 最终集中在 $2^k$ 附近。Jordan 可测性不可去掉：存在测度为零的 Borel 集 $E$，使 $u_k$ 与 $v_k$ 落入其中的时刻集合的测度都不趋于零。

== 退化抛物方程的预解式方法与多孔介质方程

设 $X$ 为实赋范空间。增生预解式族是构造非线性压缩半群的基本工具，它把椭圆型预解式与抛物型演化联系起来。

#definition[增生预解式族与广义定义域][
对每个 $lambda > 0$ 给定映射 $J_lambda : X -> X$。称 $(J_lambda)$ 为增生预解式族，若每个 $J_lambda$ 是 $1$-Lipschitz 的，且对任意 $lambda, mu > 0$ 成立预解恒等式
$ J_mu x = J_lambda lr(( frac(lambda, mu) x + lr((1 - frac(lambda, mu))) J_mu x )) $。
称点 $x$ 属于广义定义域 $hat(D)(J)$，若存在常数 $L$ 使 $norm(J_lambda x - x) <= lambda L$ 对一切 $lambda > 0$ 成立。
]

#lemma[Kobayashi–Crandall–Liggett 离散格点比较][
设 $(J_lambda)$ 为增生预解式族，$x in hat(D)(J)$ 且相应常数为 $L$。则对任意 $lambda, mu > 0$ 与 $m, n in bb(N)$，
$ norm(J_lambda^m x - J_mu^n y) <= norm(x - y) + L sqrt((m lambda - n mu)^2 + m lambda^2 + n mu^2) $，
其中 $J_lambda^m$ 表示 $m$ 次迭代。特别地，预解式值域中的点自动属于广义定义域。
]

#proof[
对两个格点上的迭代逐步应用预解恒等式与压缩性，并把每一步的误差用 $L$ 控制；所得误差的平方和给出右端的平方根。
]

#theorem[Crandall–Liggett 指数公式][
设 $X$ 为实 Banach 空间，$(J_lambda)$ 为增生预解式族。对 $t > 0$ 令
$ S(t)x = lim_(n -> infinity) J_(t\/n)^n x $，并令 $S(0)x = x$。若 $x in overline(hat(D)(J))$，则极限存在；$S(t)$ 在 $overline(hat(D)(J))$ 上是压缩映射，并满足半群律 $S(s + t)x = S(s)(S(t)x)$。对 $x in hat(D)(J)$，映射 $t |-> S(t)x$ 以 $L$ 为 Lipschitz 常数；对 $x in overline(hat(D)(J))$，它在 $[0, infinity)$ 上强连续。进一步，若一列增生预解式族逐点收敛，则相应的半群随之稳定。
]

#proof[
离散格点比较给出隐式 Euler 逼近的柯西性；压缩性、半群律与时间连续性由同一比较估计取极限得到。
]

最简单的例子是 $J_lambda x = (1 + lambda)^(-1) x$，它生成指数衰减半群 $S(t)x = exp(-t)x$；而实直线上的倍增映射 $x |-> 2x$ 不是增生预解式。预解式方法也给出 $L^1$ 框架下的压缩性判据。

#lemma[Crandall–Tartar 引理][
设 $(Omega, mu)$ 为测度空间，$D$ 为可积函数中关于上确界 $u or v$ 封闭的集合，$T : D -> D$ 保持积分。若 $T$ 保持序，即由 $u <= v$ 可得 $T u <= T v$，则
$ integral abs(T u - T v) dif mu <= integral abs(u - v) dif mu $。
反之，对保积分的 $T$，序保持、正部压缩与 $L^1$ 压缩三者互相等价。
]

#proof[
把 $|T u - T v|$ 写成正部与负部之和，并利用 $T$ 对 $u or v$ 的序关系以及积分守恒逐项比较。
]

该引理适用于空间平移等保持序与积分的算子。与之配套的是 $L^1$ 空间中的相对紧性判据。

#theorem[Kolmogorov–Riesz 预紧性][
设 $(f_n)$ 是 $L^1(bb(R))$ 中的序列。若它一致有界，平移等度连续，即
$ sup_n integral abs(f_n (x + h) - f_n (x)) dif x -> 0 quad (h -> 0) $，
并且在无穷远处一致紧，则 $(f_n)$ 在 $L^1(bb(R))$ 中有收敛子列。
]

两个条件都不可去掉：平移的示性函数 $1_([n, n + 1])$ 满足其余两条却无收敛子列，而 $sin(2 pi (n + 1) x) 1_([0, 1])$ 满足其余两条亦然。

一维 Helmholtz 算子 $1 - alpha partial_(x x)$ 的预解式可由指数核显式表示。设 $alpha > 0$，令
$ G_alpha (x) = frac(1, 2 sqrt(alpha)) exp(- abs(x) / sqrt(alpha)) $。
则 $G_alpha$ 非负、连续、可积，总质量为 $1$，且逐点不超过 $(2 sqrt(alpha))^(-1)$。对 $g in L^1(bb(R))$，卷积
$ T_alpha g (x) = integral_(-infinity)^infinity G_alpha (x - y) g(y) dif y $
保持序与总积分，并满足 Young 型压缩 $integral abs(T_alpha g) dif x <= integral abs(g) dif x$。其预解式意义由恒等式
$ integral_(-infinity)^infinity G_alpha (x - y) lr(( phi(x) - alpha phi''(x) )) dif x = phi(y) $
给出，其中 $phi in C_c^infinity(bb(R))$；从而在分布意义下 $(1 - alpha partial_(x x))(T_alpha g) = g$。

在带 Fisher–KPP 反应的多孔介质方程 $u_t = Delta(u^m) + u(1 - u)$（$m > 1$）中，压力变量
$ v = frac(m, m - 1) u^(m - 1) $ 与密度互为反函数 $u = lr((frac(m - 1, m) v))^(1 / (m - 1))$，单位密度对应平衡压力 $v_* = frac(m, m - 1)$，反应项化为
$ f(v) = (m - 1) v lr((1 - lr((frac(m - 1, m) v))^(1 / (m - 1)))) $。
Darcy 通量的演算、反应项的 PQV 型界与 Riccati 障碍函数，以及 $bb(R)^N$ 上的弱解概念，均在这一坐标下展开。

一维 Dirichlet 正弦基
$ e_k (x) = frac(1, sqrt(L)) sin(frac((k + 1) pi (x + L), 2 L)) $，$x in [- L, L]$，
给出 Parseval 恒等式与 $N$ 模投影。光滑截断 $chi_R$ 支于 $[- 2 R, 2 R]$ 且在 $[- R, R]$ 上等于 $1$；正则化扩散系数 $min(q / w, 1 / epsilon) + epsilon$ 与区间积分的 Cauchy–Schwarz 估计是椭圆与抛物唯一性证明的辅助工具。

最后考虑一维多孔介质方程 $u_t = frac(1, 2) (u^(m + 1))_(x x)$，其中 $m > 0$。记
$ rho(m) = frac(m, 2 (m + 2)) $，$ D(m) = rho(m)^(-1/2) cal(B) lr((frac(1, 2), frac(m + 1, m))) $，
自由边界半径为
$ Pi^theta (t) = frac(theta^(m / (m + 2)) (m + 1)^(1 / (m + 2)), 2^(1 / (m + 2)) rho(m)^(1/2) D(m)^(m / (m + 2))) t^(1 / (m + 2)) $。
源型自相似解定义为
$ hat(U)(x, t; theta) = t^(-1 / (m + 2)) lr(( max(0, lr((frac(sqrt(2) theta, D(m) sqrt(m + 1))))^(2 m / (m + 2)) - frac(2 rho(m) x^2, (m + 1) t^(2 / (m + 2)))) ))^(1 / m) $
（$t > 0$），并在 $t <= 0$ 时取 $0$。

#theorem[一维 ZKB 源解的性质][
设 $m > 0$，$theta > 0$。则对一切 $t > 0$ 有质量守恒 $integral_(-infinity)^infinity hat(U)(x, t; theta) dif x = theta$；在开集 $lr(\{ (x, t) | t > 0 and abs(x) < Pi^theta (t) \})$ 上逐点成立
$ partial_t hat(U) = frac(1, 2) partial_(x x) lr((hat(U)^(m + 1))) $。
对任意 $epsilon > 0$、$T > 0$ 及满足 $phi(dot, T) = 0$ 的 $C^2$ 检验函数 $phi$，时间平移后的解在 $bb(R) times [0, T]$ 上满足该方程的弱恒等式，即把 $hat(U)(x, t + epsilon; theta)$ 与通量 $frac(1, 2) hat(U)(x, t + epsilon; theta)^(m + 1)$ 分别与 $partial_t phi$、$partial_(x x) phi$ 配对所得的积分为零；并且 $t |-> hat(U)(dot, t + epsilon; theta)$ 在 $L^1(bb(R))$ 中连续。在 $t = 1$、$theta = 1$ 时，其分布函数是 Beta 分布 $cal(B) lr((frac(m + 1, m), frac(m + 1, m)))$ 经仿射变换 $b |-> 2 Pi (b - frac(1, 2))$ 后的分布函数，其中 $Pi$ 为此时的支集半径。
]

#proof[
支集内部的情形由直接微分验证；自由边界上的边界项因解在该处消失而消失，弱恒等式随之成立。质量守恒由自相似缩放与 Beta 积分给出，分布函数的识别是同一积分的仿射换元。
]

其空间原函数 $v_epsilon (x, t; theta) = integral_(-infinity)^x hat(U)(y, t + epsilon; theta) dif y$ 则用于熵型论证。

== 正定核与再生核希尔伯特空间

设 $X$ 为集合，$K : X times X -> bb(C)$ 为函数。若对任意 $x_1, dots, x_n in X$ 与 $c_1, dots, c_n in bb(C)$ 都有 $sum_(i, j) c_i overline(c_j) K(x_i, x_j) >= 0$，则称 $K$ 为半正定核；若点两两不同且系数不全为零时该式严格为正，则称 $K$ 严格正定。设 $G$ 为交换群，称 $F : G -> bb(C)$ 差正定，如果 $(x, y) mapsto F(x - y)$ 半正定。半正定性有等价的实现刻画：$K$ 半正定，当且仅当存在内积空间 $H$ 与特征映射 $Phi : X -> H$ 使 $K(x, y) = chevron.l Phi(x), Phi(y) chevron.r$，也当且仅当 $K$ 是某个再生核希尔伯特空间的再生核。逐项取共轭、取实部以及沿非平凡滤子的逐点极限都保持半正定性。

#theorem[解析闭包][设 $K$ 半正定，$a_n >= 0$，且级数在每一点收敛，则 $S(x, y) = sum_(n >= 0) a_n K(x, y)^n$ 半正定。特别地，逐项取指数所得的核、$op("Re") K(x, x) < 1$ 时的预解核 $(1 - K(x, y))^(-1)$，以及差正定函数 $F$ 给出的 $x mapsto e^(t (F(x) - F(0)))$（$t >= 0$），均保持相应的正定性。]
#proof[对每个有限构型，$K$ 的逐项幂由 Hadamard 积的半正定性得到，非负系数的和与逐点极限亦保持半正定。]

在内积空间 $E$ 的单位球上，Drury--Arveson 核 $(x, y) mapsto (1 - chevron.l x, y chevron.r)^(-1)$ 半正定。系数非负这一条件不可削弱：$bb(R)$ 上的核 $(x, y) mapsto cos(x y)$ 不是半正定的。

#theorem[Aronszajn 成员与包含定理][设 $H$ 为再生核希尔伯特空间，再生核为 $K$。对 $c >= 0$ 与函数 $g : X -> bb(C)$，存在 $f in H$ 表示 $g$ 且 $norm(f) <= c$，当且仅当核 $c^2 K - G$ 半正定，其中 $G(x, y) = g(x) overline(g(y))$。对同一集合上的两个再生核希尔伯特空间，存在保持逐点取值且 $norm(T) <= c$ 的连续线性映射 $T : H_1 -> H_2$，当且仅当 $c^2 K_2 - K_1$ 半正定。]
#proof[取核向量 $k_x$ 并把 $g(x)$ 写成 $f$ 与 $k_x$ 的内积，判别即化为差核的半正定性；包含情形把 $H_1$ 嵌入由 $K_2$ 生成的商空间，再定出算子范数。]

由成员判别可得范数的变分公式：$norm(f)$ 是使 $c^2 K - G_f$ 半正定的最小 $c$。沿映射 $phi : Y -> X$ 的拉回空间是 $H$ 模去沿 $phi$ 消失的函数所成闭子空间，其再生核为 $K(phi(y_1), phi(y_2))$，限制空间是其特例，二者的范数都是延拓范数的下确界。若惩罚项 $Omega$ 在 $[0, infinity)$ 上单调不减，把 $f$ 正交投影到样本核向量张成的子空间不会增大 $L((f(x_i))) + Omega(norm(f))$；若 $Omega$ 严格递增，则每个全局极小点都落在该有限维子空间内，加性模型有逐坐标的版本。

再生核希尔伯特空间对和、乘子与张量积封闭：乘子空间的再生核是 $alpha(x) overline(alpha(y)) K(x, y)$，张量积空间的再生核是 $K_1(x_1, y_1) K_2(x_2, y_2)$，谱幂空间的再生核是 $sum_i mu_i^beta e_i(x) e_i(y)$，其范数都有相应的变分公式。Hadamard 积关于 Loewner 序单调，因此非负权的核叠加保持半正定，且逐项的 Loewner 比较可传递到叠加核上。

#theorem[Mercer 展开][设 $X$ 为紧度量空间，$mu$ 为有限的开正 Borel 测度，$K in C(X times X, bb(R))$ 为连续半正定核。则存在非负、递减、可和的序列 $(lambda_k)$ 与 $L^2(mu)$ 中的标准正交连续函数列 $(e_k)$，使 $K(x, y) = sum_(k >= 0) lambda_k e_k(x) e_k(y)$ 在 $X times X$ 上一致收敛，且 $sum_k lambda_k = integral_X K(x, x) dif mu(x)$。]
#proof[积分算子 $T_K$ 是正的迹类算子，取其正特征值与相应的连续特征函数；有限部分和的余核仍半正定，由此得到逐点 Bessel 界，再由 Dini 定理得一致收敛，迹恒等式来自对角线的积分。]

若把 $(lambda_k)$ 换成任意使迹饱和的连续正交特征族，则它与标准展开在重数意义下重合。在紧交换群上，实特征函数（自共轭特征以及共轭对的实部与虚部）给出 $L^2$ 的实标准正交基，平移不变核在这组基下对角化；紧区间与欧氏长方体是上述定理的特例。

#theorem[Schoenberg 定理][函数 $psi : G -> bb(C)$ 负定，当且仅当 $psi(0) >= 0$ 且对一切 $t >= 0$ 函数 $x mapsto e^(- t psi(x))$ 差正定。]
#proof[正向由核 $e^(- t psi(x - y))$ 的半正定性取 $t -> 0$ 的差商得到，反向则对 $t$ 作非负叠加。]

负定函数诱导半正定核 $(x, y) mapsto psi(x) + overline(psi(y)) - psi(x - y)$，并满足 Schilling 不等式 $norm(psi(x) + psi(y) - psi(x + y)) <= 2 sqrt(op("Re") psi(x)) sqrt(op("Re") psi(y))$。在单位球面上，$f(chevron.l xi, eta chevron.r)$ 半正定当且仅当 $f$ 的 Fourier--Gegenbauer 系数全非负，严格正定的情形由正系数无穷多及奇偶性条件刻画。平方距离指数核 $e^(- c norm(x - y)^2)$（$c > 0$）在任意实内积空间上严格正定，故任意有限个两两不同节点上的插值问题有唯一解。

应用方面，核均值嵌入给出最大均值偏差 $op("MMD")(P, Q) = norm(mu_P - mu_Q)$，并有 $abs(integral f dif P - integral f dif Q) <= norm(f) op("MMD")(P, Q)$；核称为特征的，如果它把零质量的有限符号测度映为非零元，在有限维平移不变情形这等价于谱测度有满支撑。正则化算子 $(T + lambda I)^(-1)$ 关于 $T$ 反向单调，核岭回归的解对样本扰动稳定；有效维数在有限维时等于 $op("tr")(T (T + lambda I)^(-1))$。核的 $L^2$ 包含算子及其伴随给出正的 Hilbert--Schmidt 紧积分算子；若再生核连续、对角一致有界且核截面在无穷远处消失，则再生核希尔伯特空间连续嵌入 $C_0(X)$。一维交核 $xi - abs(f(x) - f(y))$ 在 $xi$ 不小于 $f$ 值域半宽时半正定，其阈值是精确的。

== 稳定序列核与广义表示定理

设 $K : bb(N) times bb(N) -> bb(R)$ 为实序列核。称 $K$ 为 Mercer 序列核，如果它不恒为零，且矩阵 $(K(s,t))_(s,t in bb(N))$ 半正定。此时核自动对称，对角元非负，满足 Cauchy–Schwarz 不等式 $(K(s,t))^2 <= K(s,s) K(t,t)$，并且至少有一个对角元严格为正。对 $t in bb(N)$，记核截面为 $k_t (s) = K(t,s)$。

#definition[序列再生核 Hilbert 空间][设 $H$ 是由 $bb(N) -> bb(R)$ 上函数构成的实 Hilbert 空间。若对每个 $t in bb(N)$ 存在 $k_t in H$，使 $lr(chevron.l g, k_t chevron.r) = g(t)$ 对所有 $g in H$ 成立，并且 $lr(chevron.l k_s, k_t chevron.r) = K(s,t)$，则称 $H$ 是 $K$ 的序列再生核 Hilbert 空间。]

这样的空间在等距意义下唯一：每个半正定序列核都由其算子值核生成一个典范空间，任一以 $K$ 为再生核的 $H$ 都与它线性等距同构，且该同构保持逐点取值。核截面的线性张成在 $H$ 中稠密，逐点取值满足 $abs(g(t)) <= norm(g) sqrt(K(t,t))$。

#definition[稳定核][称 $K$ 是稳定的，如果对每个有界序列 $u$，各行级数 $sum_s u(s) K(t,s)$ 绝对收敛，并且 $t |-> abs(sum_s u(s) K(t,s))$ 可和；换言之，与 $K$ 相关的级数算子把 $ell^infinity$ 映入 $ell^1$。]

一个常用的充分条件是 Schur 型行和条件：若每个核截面绝对可和，且行范数 $t |-> sum_s abs(K(t,s))$ 可和，则 $K$ 稳定。

#theorem[Chen 稳定性刻画][设 $K$ 是 Mercer 序列核，$H$ 是 $K$ 的任一序列再生核 Hilbert 空间。则 $H$ 中每个函数都属于 $ell^1(bb(N), bb(R))$，当且仅当 $K$ 稳定。]

#proof[稳定时，级数算子给出 $H$ 到 $ell^1$ 的连续线性嵌入，其坐标取值与逐点取值一致，故 $H$ 中函数均可和；反之，若 $H$ 中函数均可和，则以有界序列与核截面构造检验函数，再生性质迫使各行级数绝对可和。]

现转向正则化优化问题。设 $H$ 为实内积空间，$w_1, dots, w_n in H$，$e$ 为 $bb(R)^n$ 上的扩展实值经验损失，$kappa$ 为扩展实值正则项，$C subset.eq bb(R)^n$。考虑目标函数 $J(u) = e(lr(chevron.l u, w_1 chevron.r), dots, lr(chevron.l u, w_n chevron.r)) + kappa(norm(u))$ 在可行集 $lr(\{ u in H | (lr(chevron.l u, w_i chevron.r))_(i=1)^n in C \})$ 上的极小化，并记 $W = op("span")_bb(R) lr(\{ w_1, dots, w_n \})$。

#theorem[广义表示定理][设 $kappa$ 在 $[0, infinity)$ 上单调不减，$u_0$ 是 $J$ 在上述可行集上的全局极小点。则 $u_0$ 在 $W$ 上的正交投影仍属于可行集，且仍是全局极小点。特别地，若 $kappa$ 在 $[0, infinity)$ 上严格递增，且 $e$ 在 $u_0$ 处取有限值，则 $u_0 in W$。]

#proof[正交投影保持各内积 $lr(chevron.l u_0, w_i chevron.r)$，故可行性与经验损失不变，而范数不增，由 $kappa$ 的单调性得 $J(P u_0) <= J(u_0)$。若 $u_0 in.not W$，则范数严格下降，严格单调性与 $e$ 在 $u_0$ 处的有限性给出 $J(P u_0) < J(u_0)$，与极小性矛盾。]

若 $e$ 与 $kappa$ 只取实值，则同一论证给出相应结论：$kappa$ 单调不减时极小点可取在 $W$ 中，严格递增时每个极小点都在 $W$ 中。把值域换成 $bb(R) union lr(\{ infinity \})$ 时，只需排除在 $u_0$ 处取 $+ infinity$ 的情形。

#example[平面上的例子][在 $bb(R)^2$ 中取 $w_1 = (1, 0)$，$e(x) = (x_1 - 3)^2$，$kappa(r) = r^2$，则唯一全局极小点为 $(3/2, 0)$，它落在 $w_1$ 张成的直线上。若改取 $kappa(r) = (r-1)^2$，它在 $[0, infinity)$ 上不再单调，此时 $(0,1)$ 使目标值为 $0$，是全局极小点，却不在该直线上；这说明单调性不可省去。另一方面，对严格递增的 $kappa(r) = r$ 与恒取底元的 $e$，$(0,1)$ 仍是全局极小点而不在该直线上，可见损失的有限性同样必要。]

最后给出线性系统辨识中常用的三类指数衰减核。对 $0 <= beta <= 1$ 与 $gamma in bb(R)$，令 $K_"TC"(s,t) = beta^(max(s,t))$，$K_"DC"(s,t) = beta^((s+t)/2) gamma^(abs(s-t))$，$K_"SS"(s,t) = frac(beta^(s+t+max(s,t)), 2) - frac(beta^(3 max(s,t)), 6)$。TC 核在 $0 <= beta <= 1$ 时是 Mercer 序列核，在 $beta < 1$ 时稳定；DC 核在 $0 <= beta < 1$ 且 $abs(gamma) <= 1$ 时稳定；SS 核对称并满足同类的逐项几何界。这些条件是精确的：$beta = 1$ 时 TC 核不稳定，有界常值序列即可见证；$beta = 1/2$、$gamma = 2$ 时 DC 核在 $(0,1)$ 处违反 $2 times 2$ Cauchy–Schwarz 不等式，故 $abs(gamma) <= 1$ 不可放宽。作为对照，恒等核 $K(s,t) = delta_(s t)$ 是 Mercer 序列核，却不是稳定核。

== 正型算子的分数幂与正算子不等式

设 $E$ 为实 Banach 空间，$G in cal(L)(E)$ 为有界线性算子。

#definition[正型算子][若存在 $kappa > 0$，使每个 $s > 0$ 都使 $G + s I$ 有界可逆，且
$ norm((G + s I)^(-1)) <= kappa / s, $
则称 $G$ 为正型的，常数记为 $kappa$。]

记 $Q_s = (G + s I)^(-1)$。正型常数必为正，且该性质对常数单调；$Q_s$ 与 $G$ 及任意 $Q_t$ 交换，凡与 $G$ 交换的算子也与每个 $Q_s$ 交换。

#lemma[预解式恒等式][对 $s, t > 0$，
$ Q_s - Q_t = (t - s) Q_s Q_t. $
此外 $Q_s$ 关于 $s$ 在 $(0, infinity)$ 上依算子范数连续，$norm(Q_s G) <= min(kappa + 1, kappa norm(G) / s)$，且对 $u in overline(op("ran") G)$ 有 $s Q_s u -> 0$（$s -> 0^+$）。]

#proof[将 $Q_s$ 与 $Q_t$ 的定义式相减即得恒等式；其余估计由 $Q_s G = I - s Q_s$ 及正型条件推出。]

#definition[Balakrishnan 分数幂][对 $0 < p < 1$ 令
$ G^p = frac(op("sin")(pi p), pi) integral_0^infinity s^(p - 1) Q_s G dif s; $
一般地，写 $p = n + r$（$n in bb(N)$，$0 <= r < 1$）时令 $G^p = G^r G^n$，而 $p < 0$ 时令 $G^p = 0$。]

对 $0 < p < 1$ 有矩插值不等式 $norm(G^p u) <= 2(kappa + 1) norm(G u)^p norm(u)^(1 - p)$，特别地 $norm(G^p) <= 2(kappa + 1) norm(G)^p$。每个 $G^p$ 把 $E$ 映入 $overline(op("ran") G)$，并与一切和 $G$ 交换的算子交换。

#theorem[半群律与增长界][设 $G$ 为正型算子，常数 $kappa$。对任意 $p, q >= 0$ 有
$ G^p G^q = G^(p + q), $
且 $norm(G^p) <= 2(kappa + 1) op("exp")(p op("max")(0, op("log") norm(G)))$。分数幂关于指数在 $(0, 1]$ 上依算子范数连续，且指数趋于 $1$ 时依算子范数趋于 $G$。]

#proof[在 $(0, 1)$ 上将两个积分表示相乘，利用预解式恒等式与卷积公式化为单个积分；整数部分由归纳法并借助指数趋于 $1$ 时的连续性粘合。增长界是矩不等式的直接推论。]

更一般地，对 $0 < p < q$ 存在与 $u$ 无关的 $c > 0$ 使
$ norm(G^p u) <= c norm(G^q u)^(p / q) norm(u)^(1 - p / q). $
分数幂保持核，即 $op("ker") G^p = op("ker") G$（$p > 0$），且 $tau_1 <= tau_2$ 时 $op("ran") G^(tau_2) subset op("ran") G^(tau_1)$。强收敛 $G^p u -> u$（$p -> 0^+$）成立当且仅当 $u in overline(op("ran") G)$；故限制在 $overline(op("ran") G)$ 上，$(G^p)_(p >= 0)$ 构成 $C_0$-半群，其类型为 $op("max")(0, op("log") norm(G))$，界为 $2(kappa + 1)$。

算子对数定义在使差商 $p^(-1)(G^p u - u)$ 于 $p -> 0^+$ 时收敛的向量上，其极限记为 $(op("log") G) u$；它与上述限制半群的无穷小生成元一致，且定义域含于 $overline(op("ran") G)$。对 $p > 0$ 及 $u in op("ran") G^p$ 有 Nollau 表示
$ (op("log") G) u = integral_0^infinity frac(1, 1 + s) Q_s (G - I) u dif s. $

当 $G$ 单射时，$X^tau(G) = op("ran") G^tau$（$tau > 0$）配以范数 $norm(u)_(X^tau) = norm(w)$（其中 $u = G^tau w$）成为 Banach 空间，$tau = 0$ 时即为 $E$。对 $tau_1 <= tau_2$ 有连续嵌入 $X^(tau_2) arrow.r.hook X^(tau_1)$，其范数不超过 $norm(G^(tau_2 - tau_1))$，并有相应的尺度矩插值不等式。

若 $(R_beta)_(beta > 0)$ 是 $G$ 的线性正则化族，资格为 $p_0 > 0$，则残差 $S_beta = I - R_beta G$ 一致有界，在 $overline(op("ran") G)$ 上强收敛于 $0$，且对 $0 < p <= 1$ 有 $norm(R_beta G^p) <= C beta^(p - 1)$，在 $D(op("log") G)$ 上还有对数型改进。$m$ 步迭代 Lavrentiev 正则化 $R_beta^((m)) = beta^(-1) sum_(j = 1)^m beta^j (G + beta I)^(-j)$ 的残差恰为 $beta^m (G + beta I)^(-m)$，并满足 $norm(S_beta^((m)) G^p) <= 2(kappa + 1)^(m + 1) beta^p$（$0 <= p <= m$）。

#example[Volterra 积分算子][在 $E = L^infinity(0, 1)$ 上，
$ (G u)(x) = integral_0^x u(xi) dif xi $
是单射紧算子，正型常数为 $2$；其值域的闭包恰为 $C_0[0, 1]$，故值域不稠密。这说明上述理论无需值域稠密的假设。]

以下设 $cal(A)$ 为含单位元的 $C^*$-代数，$H$ 为 Hilbert 空间，以 $a >= 0$ 表示正元。正平方根保持序：$0 <= A <= B$ 蕴含 $A^(1/2) <= B^(1/2)$，并沿单调网强收敛；与 $T$ 交换的算子也与 $T^(1/2)$ 交换。若 $0 <= A <= B$，则 $op("ran") A^(1/2) subset op("ran") B^(1/2)$，支集投影亦随之有序。对 $0 <= R <= R_0$，存在唯一的 $0 <= T <= I$（定义在 $overline(op("ran") R_0^(1/2))$ 上）使 $R_0^(1/2) T R_0^(1/2) = R$。

$R_0$ 对闭子空间 $K$ 的短算子 $op("short")(R_0, K)$ 是满足 $0 <= R <= R_0$ 且 $op("ran") R subset K$ 的最大者，并有变分公式
$ chevron.l op("short")(R_0, K) x, x chevron.r = op("inf")_(y in K^perp) chevron.l R_0 (x + y), x + y chevron.r; $
若 $R_0$ 与 $K$ 上的正交投影 $P_K$ 交换，则 $op("short")(R_0, K) = R_0 P_K$。

#theorem[Cordes 不等式][设 $a, b$ 为 $cal(A)$ 的正元。若 $0 <= p <= 1$，则
$ norm(a^p b^p) <= norm(a b)^p. $
更一般地，$0 <= r <= s$ 且 $s > 0$ 时 $norm(a^r b^r) <= norm(a^s b^s)^(r / s)$。Hilbert 空间上的正算子同样适用。]

#proof[先证平方根情形，再用函数演算的算子单调性与范数的凸性推广到一般指数。]

二维空间上存在正算子 $A, B$ 使 $norm(A B)^2 < norm(A^2 B^2)$，故指数不可加大。Kittaneh 的差和不等式断言正元满足 $norm(S - T) <= norm(S + T)$，且
$ norm(A + B) <= frac(1, 2) lr(( norm(A) + norm(B) + sqrt((norm(A) - norm(B))^2 + 4 norm(A^(1/2) B^(1/2))^2) )). $

幂函数 $a^p$ 在正元锥上算子凸当 $1 <= p <= 2$，而 $p = 3$ 时不再是；对非负单调递增凸函数 $f$ 有 Aujla–Silva 不等式 $norm(f((1 - t) a + t b)) <= norm((1 - t) f(a) + t f(b))$。对共轭指数 $p, q$，
$ norm(a b) <= norm(frac(1, p) (a^* a)^(p / 2) + frac(1, q) (b b^*)^(q / 2)), $
其 $p = q = 2$ 的情形即 $norm(a b) <= frac(1, 2) norm(a^* a + b b^*)$。

Kubo–Ando 加权几何平均满足算子 Young 不等式
$ a^(1/2) (a^(-1/2) b a^(-1/2))^nu a^(1/2) <= (1 - nu) a + nu b quad (0 <= nu <= 1), $
当两算子的谱被正数分离时有 Furuichi 的 Kantorovich 型指数精细化及其变体。

若 $P$ 自伴、实谱含于凸集 $I$，$f$ 在 $I$ 上凸且在 $P$ 的谱上连续，则对单位向量 $x$ 有 $f(chevron.l P x, x chevron.r) <= chevron.l f(P) x, x chevron.r$；负指数的 Hölder–McCarthy 不等式为其特例。若 $psi$ 是 $[0, infinity)$ 上的非负超二次函数，对单位向量 $x$ 记 $c = chevron.l P x, x chevron.r$，则有带离差项的改进
$ psi(c) + chevron.l psi(abs(P - c)) x, x chevron.r <= chevron.l psi(P) x, x chevron.r, $
并由此得到数值半径的相应范数界；$t^r$（$r >= 2$）超二次，而平方根函数不是。

== 扫掠空间、相互作用势与预星形函数

设 $X$ 为拓扑空间，$W$ 为 $X$ 上取值于 $[0, infinity]$ 的下半连续函数构成的凸锥。函数 $f$ 的下半连续正则化 $hat(f)(x) = lim inf_(z -> x) f(z)$ 不超过 $f$、下半连续，并保持下半连续函数及其逐点最小值。相对于 $W$，$f$ 在 $A subset X$ 上的约化为
$ R_f^A(x) = inf \{ v(x) | v in W, v "在" A "上不小于" f \} $，
其下半连续正则化 $hat(R)_f^A$ 称为 $f$ 在 $A$ 上的扫掠。对 $u in W$ 有 $R_u^A <= u$，且在 $A$ 上取等号。

#definition[扫掠空间][设 $X$ 为拓扑空间，$W$ 为 $X$ 上非负扩充实值下半连续函数的凸锥。若 $W$ 满足扫掠公理，特别是对任意 $u in W$ 与 $A subset X$ 均有 $hat(R)_u^A in W$，并满足相应的分离与连续性条件，则称 $(X, W)$ 为扫掠空间。]

在扫掠空间中，$W$ 对单调有向族的上确界和逐点最小值封闭，约化次可加并对非负数乘齐次。$W$ 中处处有限且连续的势在无穷远处被某个处处严格正的连续势控制；这类势对加法、数乘与逐点最小值封闭，并且在 $A$ 上有限的锥元素上约化精确可加。

#theorem[扫掠测度][设 $(X, W)$ 为局部紧 Hausdorff 扫掠空间。对任意 $A subset X$ 与 $x in X$，存在正则 Borel 测度 $mu_x^A$，使得对每个连续实值势 $p$ 有 $ integral p dif mu_x^A = R_p^A(x) $，且这样的正则 Borel 测度唯一。此外，对 $u in W$ 有 $ integral u dif mu_x^A <= R_u^A(x) $，对开集 $V$ 有 $mu_x^(V^c)(V) = 0$。]

#proof[在每个紧集上连续实值势之差在连续函数中稠密，故相应泛函可延拓到连续函数空间，再由 Riesz 表示定理得到测度；唯一性由稠密性推出。]

借助扫掠测度，函数 $h$ 称为在开集 $U$ 上调和，如果它在 $U$ 上连续、有限，且对每个满足 $overline(V) subset U$ 的相对紧开集 $V$ 及 $x in V$ 有 $h(x) = integral h dif mu_x^(V^c)$；把等号换成不等号即得次调和。两类函数对加法与非负数乘封闭，可测调和函数之差的绝对值次调和。控制原理断言：若 $L$ 紧，$u in W$，$f$ 在 $L^c$ 上连续、次调和，在 $L$ 上不超过 $u$ 且在无穷远处消失，则 $f <= u$ 处处成立；核势在电荷支集之外调和，加权势核算子是紧算子。

对 $bb(R)^d$ 中的有限点集 $X$ 与径向函数 $V$，成对簇能量为
$ E_V(X) = frac(1, 2) sum_(x in X) sum_(y in X without \{x\}) V(norm(x - y)) $。
它按点集的不交分解拆成簇内能量与簇间相互作用，并在等距变换下不变。平衡归一化的 Lennard–Jones 势 $V_"LJ"(r) = r^(-12) - 2 r^(-6)$、Morse 势 $V_a(r) = e^(-2 a (r - 1)) - 2 e^(-a (r - 1))$ 与 Mie 势 $V_(p, q)(r) = frac(q, p - q) r^(-p) - frac(p, p - q) r^(-q)$ 都以 $-1$ 为下界，并在短距离处具有排斥核。若存在 $B >= 0$ 使 $-B abs(X) <= E_V(X)$ 对一切有限点集成立，则称 $V$ 是 Ruelle 稳定的。

#theorem[Fisher–Ruelle 稳定性与基态极限][设 $V$ 在 $(0, r_0]$ 上有排斥核 $c_1 r^(-p)$，有整体下界 $-M_0$，且在远处满足 $V(r) >= -c_2 r^(-q)$，其中 $0 < q < p$ 且 $d < q$，则 $V$ 在 $bb(R)^d$ 上 Ruelle 稳定。特别地，$0 < q < p$ 且 $d < q$ 时单位归一化的 Mie 势稳定，Lennard–Jones 势在 $d <= 5$ 时稳定。]

#proof[把空间分成边长适当的立方格，格内能量由整体下界控制，格间能量按 $r^(-q)$ 的可积性求和。]

记 $N$ 粒子基态能量为 $E^*(N) = inf \{ E_V(X) | abs(X) = N \}$。对在某个截断半径之外非正的稳定势，基态能量次可加，于是 Fekete 引理给出极限 $lim_(N -> infinity) frac(-E^*(N), N) = sup_(N >= 1) frac(-E^*(N), N)$。负的常数势与软核 Morse 势在正维数下都不稳定。

对有限个点源 $S_i$（位于实内积空间 $E$ 中）与实权 $w_i$，平方反比点源势
$ U(x) = sum_i frac(w_i, norm(x - S_i)^2) $
在源点之外光滑。

#theorem[点源势的调和性与极值原理][若 $op("dim") E = 4$，则 $U$ 在源点之外调和；若 $op("dim") E <= 4$ 且所有权非负，则 $U$ 在与源点不相交的集合上次调和；若 $op("dim") E >= 4$ 且所有权严格为正，则 $U$ 在源点之外没有局部极小点。]

#proof[逐项计算得 $Delta norm(x - S_i)^(-2) = (8 - 2 op("dim") E) norm(x - S_i)^(-4)$，再求和；极值结论由 $U$ 在任何非空开集上非常值以及次调和与超调和函数的极值原理得到。]

在 $bb(R)^3$ 中，牛顿球势可精确求出：
$ integral_(B_R(0)) frac(dif x, norm(x - y)) = cases(2 pi (R^2 - frac(1, 3) norm(y)^2) & "若" norm(y) <= R, frac(4 pi R^3, 3 norm(y)) & "若" norm(y) > R) $，
由此得到球壳控制 $ integral_(B_(2 R)(0) without B_R(0)) frac(dif x, norm(x - y)) <= 6 pi R^2 $。对径向相干态窗 $g_ell$，卷积势 $integral frac(g_ell(x)^2, norm(x - y)) dif x$ 在 $norm(y) >= ell$ 时等于 $1 / norm(y)$，一般情形不超过它；库仑能在与概率密度的卷积下单调。

电阻形式从离散 Laplace 矩阵出发：非对角元非负、核恰为常数向量的对称矩阵 $D$ 给出零层能量 $E_0[u] = frac(1, 2) sum_(p, q) D_(p q) (u(p) - u(q))^2$。配合压缩映射族与重整化权，逐层极小化给出调和结构，其极限满足自相似恒等式并给出 Kigami 意义下的电阻形式。谱指数是方程 $sum_i (sqrt(r_i mu_i))^(d_S) = 1$ 的唯一正根，区间 $[0, 1]$ 上的 $H^1$ 配以能量 $cal(E)(u, v) = integral_0^1 u'(t) v'(t) dif t$ 在二进迭代函数系与权 $r = (1 / 2, 1 / 2)$ 下给出谱指数为 $1$ 的强回归自相似电阻形式。

#definition[星形函数与预星形函数][设 $f$ 在单位圆盘上全纯且 $f(0) = 0$、$f'(0) = 1$。若对圆盘内所有 $z$ 有 $alpha < op("Re")(1 + z f''(z) / f'(z))$，则称 $f$ 为 $alpha$ 阶星形函数，记作 $f in cal(S)_alpha$。记 Hadamard 系数乘积为 $dot.o$，若 $Delta^(2(1 - alpha)) f in cal(S)_alpha$，其中 $Delta^a f = (z (1 - z)^(-a)) dot.o f$，则称 $f$ 为 $alpha$ 阶预星形的，记作 $f in cal(R)_alpha$。]

在裂缝平面 $Lambda = bb(C) without [1, infinity)$ 上，若对所有 $t in [0, 1]$ 与满足 $norm(gamma + t) <= 1$ 的 $gamma != 0$，函数 $z |-> gamma^(-1) f(frac(gamma z, 1 - t z))$ 都是 $alpha$ 阶预星形的，则称 $f$ 泛预星形。同一平面上的 Stieltjes 类 $cal(T)$ 由 $g(z) = integral_0^1 frac(dif rho(t), 1 - z t)$ 给出，其中 $rho$ 为 $[0, 1]$ 上的概率测度；它恰好由在 $Lambda$ 上全纯、$g(0) = 1$ 且 Taylor 系数完全单调的函数组成，其元素在单位圆盘上满足 $op("Re") g(z) > 1 / 2$。

#theorem[Ruscheweyh 卷积乘子定理][设 $f in cal(R)_alpha$，$g in cal(S)_alpha$，$h$ 在单位圆盘上全纯且实部为正。则 $(f dot.o g)(z) / z != 0$，且 $ 0 < op("Re") frac((f dot.o (g h))(z), (f dot.o g)(z)) $ 对圆盘内所有 $z$ 成立。]

#proof[对 $g$ 作 Herglotz 指数表示，用圆周上有限支撑的测度逼近，再由两极点合并引理与 Jack 引理逐次合并单极点核。]

作为推论，$cal(R)_alpha dot.o cal(S)_alpha subset cal(S)_alpha$，$cal(R)_alpha$ 对 Hadamard 积封闭，且当 $alpha <= alpha' < 1$ 时 $cal(R)_alpha subset cal(R)_(alpha')$。

== 柱状薄片上的原始方程、乘积方差分解与伪抛物方程

把 $bb(R)^3$ 分解为水平与竖直两部分 $bb(R)^2 times bb(R)$，这一分解是线性同胚，并保持拓扑与 Lebesgue 测度。因此柱状薄片上的集合积分可按 Fubini 定理分解，体积满足乘积公式。周期问题取基本周期盒，并要求场沿三个方向分别以 $L_1$、$L_2$、$2h$ 为周期；竖直反射保持测度，故竖直奇函数在周期盒上的积分为零。时间导数按弱意义理解：对每个检验函数 $phi in L^2(Omega)$，映射 $s mapsto integral_Omega partial_t u(s) phi$ 可积并给出 $t mapsto integral_Omega u(t) phi$ 的原函数，这一框架下的解唯一。

#definition[柱状薄片与周期盒][
设 $Gamma subset bb(R)^2$ 且 $a<b$。柱状薄片指 $Gamma times (a,b)$，其上边界为 $Gamma times lr(\{b\})$，侧壁为 $partial Gamma times [a,b]$；基本周期盒为 $Q = (0, L_1) times (0, L_2) times (-h, h)$，场在 $Q$ 上按上述三个周期延拓。
]

设 $E$ 为实赋范空间。剖面 $f$ 在 $[a,b]$ 上的正压平均为 $overline(f) = frac(1, b-a) integral_a^b f(z) dif z$，斜压涨落为 $tilde(f)(z) = f(z) - overline(f)$；平均为零者称为纯斜压，逐点等于平均者称为纯正压。对水平–竖直场，这两个投影逐纤维地定义，记作 $cal(P)_"bt" u$ 与 $cal(P)_"bc" u$。

#lemma[竖直分解与 Poincaré–Wirtinger 强制性][
设 $a<b$，$E$ 为实 Banach 空间，$f in C^1([a,b]; E)$。则
$ integral_a^b norm(f(z))^2 dif z = (b-a) norm(overline(f))^2 + integral_a^b norm(tilde(f)(z))^2 dif z, $
并且
$ integral_a^b norm(tilde(f)(z))^2 dif z <= (b-a)^2 integral_a^b norm(f'(z))^2 dif z. $
]

#proof[由 $integral_a^b tilde(f)(z) dif z = 0$ 展开平方即得正交分解；逐点估计 $norm(f(z)-f(zeta))^2 <= (b-a) integral_a^b norm(f'(r))^2 dif r$ 后再对 $z$ 积分。]

竖直分解对连续双线性型有相应的 Reynolds 应力恒等式，并给出第一个斜压余弦模态 $psi_1(z) = cos(pi (z-a)/(b-a)) e_0$。流体的运动学由诊断关系确定：水平平流为 $(u dot nabla_h) phi(x) = D phi(x)(u(x))$，诊断竖直速度自下而上积分，静力压强自上而下积分。

#proposition[诊断竖直速度与静力压强][
设 $v$ 为水平速度场，$p_s$ 为表面压强，$rho$ 为浮力。定义
$ W_a[v](x,z) = -integral_a^z op("div")_h (v(dot.c, zeta))(x) dif zeta, quad P_b[p_s, rho](x,z) = p_s(x) + integral_z^b rho(x, zeta) dif zeta. $
若相应被积函数连续，则 $partial_z W_a[v] = -op("div")_h v$，$partial_z P_b[p_s, rho] = -rho$，且 $W_a[v](x,a)=0$、$P_b[p_s, rho](x,b)=p_s(x)$。若 $a<b$ 且 $v$ 在薄片上为 $C^1$，则
$ op("div")_h (cal(P)_"bt" v)(x) = -frac(W_a[v](x,b), b-a), $
故刚盖条件 $W_a[v](x,b)=0$ 等价于正压部分水平无散，此时 $W_a[v] = W_a[cal(P)_"bc" v]$。
]

#proof[两个竖直导数由微积分基本定理给出。在 $[a,b]$ 上对 $partial_z W_a[v] = -op("div")_h v$ 积分并交换散度与竖直平均，即得末两式。]

旋转效应通过 Coriolis 算子 $cal(C)_(f_"cor", J)(v)(x,z) = f_"cor"(x) J(v(x,z))$ 进入。若 $J$ 反对称，则 $lr(chevron.l cal(C)(v)(x,z), v(x,z) chevron.r) = 0$，Coriolis 项逐点不做功，对正压平均与斜压涨落亦然。设 $J$ 为复结构且 $f_0 != 0$，地转平衡 $f_0 J(v(x,z)) + nabla_h p(x,z) = 0$ 可解出 $v = f_0^(-1) J(nabla_h p)$。在 $f$-平面上，$q in C^2(bb(R)^2)$ 生成的地转速度场 $f_0^(-1) J(nabla_h q)$ 水平无散，其诊断竖直速度恒为零。

#theorem[Sverdrup 关系与热成风][
在 $beta$-平面 $f_beta(x_0, x_1) = f_0 + beta x_1$ 上，令 $u_beta = f_beta^(-1) J(nabla_h q)$，其中 $q in C^2(bb(R)^2)$。则在 $f_beta(x) != 0$ 处
$ f_beta(x) op("div")_h u_beta(x) + beta (u_beta(x))_1 = 0. $
特别地，当 $f_0 != 0$ 时，对 $q(x_0, x_1) = x_0$ 有 $op("div")_h u_beta(0) = -beta / f_0^2$。此外，若 $p_s$ 与 $rho$ 为 $C^1$ 且 $v$ 关于竖直变量为 $C^1$，则 $(v, P_b[p_s, rho])$ 处于地转平衡当且仅当 $(v, rho)$ 满足热成风关系。
]

#proof[直接对 $f_beta^(-1) J(nabla_h q)$ 求散度并使用 $J$ 的反对称性；后一断言由地转平衡关于竖直变量求导并代入静力关系得到。]

在概率空间 $[0,1]$ 上，$1$ 与 $sqrt(2) cos(k pi x)$ 构成 $L^2$ 的标准正交基，其线性张成在连续函数中按一致范数稠密，Chebyshev 权 $1/(pi sqrt(x-x^2))$ 给出另一组标准正交基。设 $(alpha, mu)$ 为有限测度空间，$(phi_k)$ 为 $L^2(mu)$ 的一组 Hilbert 基。基 Wiener 空间由系数绝对可和的元组成；当基函数连续且一致有界时，其元素有连续代表，其一致范数由 Wiener 范数控制，而基函数的连续性不可省去。再设各坐标空间取定 Hilbert 基，乘积空间取乘积基。

#theorem[乘积空间上的 ANOVA 分解][
对有限子集 $u subset.eq iota$，令 $H_u$ 为由支集恰为 $u$ 的乘积基向量张成的闭子空间，$P_u$ 为到 $H_u$ 的正交投影。则每个 $f in L^2(product_i mu_i)$ 有正交分解 $f = sum_(u subset.eq iota) P_u f$，且 $norm(f)^2 = sum_u norm(P_u f)^2$；分解唯一，$P_u f$ 只依赖于 $u$ 中的坐标，截断误差满足 $norm(f - sum_(u in U) P_u f)^2 = norm(f)^2 - sum_(u in U) norm(P_u f)^2$。若各坐标的零阶基函数几乎处处等于 $1$ 且 $f$ 属于乘积 Wiener 空间，则各 $P_u f$ 仍属于该空间，其 Wiener 范数之和等于 $f$ 的 Wiener 范数，并且 $P_u f$ 有只依赖于 $u$ 的连续代表。
]

#proof[乘积基的坐标公式给出 $P_u$ 在基上的作用，正交性、唯一性与平方和公式随即成立；Wiener 范数的可加性来自绝对可和系数按支集分组。]

一维整轴 Sobolev 空间 $W^{k,2}(bb(R))$ 的范数平方等于各阶弱导数的 $L^2$ 范数平方之和；当 $k >= 1$ 时元素有在无穷远处消失的连续代表，并满足 $abs(u(x))^2 <= norm(u)_(L^2) norm(u')_(L^2)$，更高阶的 Gagliardo–Nirenberg 插值不等式及其变体随之成立。分部积分在 $W^{k,2}$ 上成立，由此得到 $integral u partial_x^3 u = 0$ 等消去恒等式。凸通量 $f in C^2$ 的相对通量势 $Phi(f,u,v) = integral_0^v (f'(u+eta)-f'(u)) dif eta$ 非负并给出精确的非线性恒等式；非负可积且变差受控的能量泛函必在无穷远处趋于零。Nemytskii 算子 $phi mapsto f(phi+U)-f(U)$ 在 $f in C^2$ 且背景 $U$ 及其导数有界时映 $W^{1,2}$ 到自身，并在有界集上局部 Lipschitz，$W^{2,2}$ 的情形类似。

#theorem[伪抛物半群与乘子能量恒等式][
考虑方程 $(1 - alpha partial_x^2) partial_t phi - beta partial_x^2 phi + delta partial_x^3 phi + gamma partial_x^4 phi = G$，其中 $alpha>0$，$beta, gamma >= 0$，$delta in bb(R)$，并记
$ mu(xi) = frac(beta (2 pi xi)^2 + gamma (2 pi xi)^4 - i delta (2 pi xi)^3, 1 + alpha (2 pi xi)^2). $
则 Helmholtz 预解式 $R_alpha = (1 - alpha partial_x^2)^(-1)$ 映 $W^{k,2}$ 到 $W^{k+2,2}$，$R_alpha partial_x$ 映 $W^{k,2}$ 到 $W^{k+1,2}$；以 $e^(-t mu(xi))$ 为符号的 $S(t)$ 构成 $W^{k,2}$ 上的压缩半群。当 $gamma = delta = 0$ 时有 $S(t) u = e^(-(beta/alpha) t) u + K(t) u$，其中 $K(t) u in W^{k+2,2}$；当 $gamma>0$ 时，$S(t)$ 可任意提高 $m$ 阶正则性。用 $phi$ 作乘子得
$ frac(1,2)(norm(phi(t))^2 + alpha norm(partial_x phi(t))^2) + integral_a^t (beta norm(partial_x phi)^2 + gamma norm(partial_x^2 phi)^2) dif s = frac(1,2)(norm(phi(a))^2 + alpha norm(partial_x phi(a))^2) + integral_a^t integral_bb(R) phi G dif x dif s, $
用 $partial_t phi - partial_x^2 phi$ 作乘子则得到含 $norm(partial_t phi)^2$ 与高阶导数耗散的另一恒等式；二者与积分型 Gronwall 不等式结合给出能量–耗散估计。
]

#proof[预解式与半群由 Fourier 乘子构造，符号实部非负保证压缩性。以相应乘子作内积并分部积分，奇数阶导数项成对消去；临界项用对称频率截断 $P_R$ 逼近。]

== 伪微分算子的 Sobolev 演算与双曲系统能量估计

设 $V$、$W$ 为复 Hilbert 空间，$n$ 为空间维数。记 $H^s(bb(R)^n, V)$ 为 $V$ 值 Bessel 位势空间，当 $s >= t$ 时以 $I_(s,t): H^s -> H^t$ 表示典范嵌入。符号称为具有紧空间支集，若其空间变量的支集紧。对这样的 $m$ 阶符号 $a$，Sobolev 量子化给出有界算子 $op("Op")_s(a): H^s -> H^(s-m)$。阶数由 $m$ 提高到 $m' >= m$ 时，量子化与嵌入 $I_(s-m, s-m')$ 交换；对源空间嵌入 $s_0 <= s_1$ 亦有相应的自然性。Schwartz 函数 $chi$ 的乘法算子对应于零阶符号 $(x, xi) |-> chi(x) op("id")_V$。

#theorem[量子化的复合与伴随][设 $a$、$b$ 分别为 $m'$ 阶与 $m$ 阶紧空间支集符号且 $V = W$，则 $op("Op")_(s-m)(a) dot.o op("Op")_s(b) = op("Op")_s(a \# b)$，其中 $a \# b$ 为 Kohn–Nirenberg 复合符号。在 $H^0$ 上，$op("Op")_0(a)$ 的 Hilbert 伴随等于形式伴随符号 $a^*$ 的 Calderón–Vaillancourt 量子化；若 $a^*$ 亦有紧空间支集，则该伴随即 $op("Op")_0(a^*)$。]

#proof[复合公式由象征演算的渐近展开与嵌入的函子性得到。伴随恒等式先在 Schwartz 函数上对 $L^2$ 内积分部，再用 $H^0$ 上 Calderón–Vaillancourt 延拓的唯一性推广到整个空间。]

光滑化符号的量子化具有紧性：若 $r$ 为具有紧空间支集的光滑化符号且 $W$ 有限维，则 $I_(s-m,t) dot.o op("Op")_s(r): H^s -> H^t$ 为紧算子。另一方面，当 $n > 0$ 且 $V$ 非平凡时，不存在同时全局椭圆且具有全局紧空间支集的经典符号，因为紧支集之外椭圆性不可能成立。

椭圆经典符号可以局部化。设 $chi$ 为紧支集 Schwartz 函数，$a_("loc")$ 为具有紧空间支集的 $m$ 阶经典符号，并在 $chi$ 的支集邻域上与椭圆符号 $a$ 一致。

#theorem[局部化椭圆估计][对任意 $t <= s$，存在常数 $C >= 0$，使对一切 $u in H^s$ 有 $norm(chi u)_(H^s) <= C lr(( norm(op("Op")_s(a_("loc")) u)_(H^(s-m)) + norm(I_(s,t) u)_(H^s) ))$。特别地，若 $s_0 <= s_1$，$f in H^(s_1-m)$ 且 $op("Op")_(s_0)(a_("loc")) u = I_(s_1-m, s_0-m) f$，则 $chi u in H^(s_1)$。]

#proof[在 $chi$ 的支集附近构造 $a_("loc")$ 的局部左参数模，它与 $op("Op")(a_("loc"))$ 的复合为光滑化余项；将余项的 $H^t$ 范数并入低阶项即得估计，正则性提升为其直接推论。]

Littlewood–Paley 分解给出温和乘积估计：在 Schwartz 函数类上（$r > 0$），以及在 $dim E < 2 r$ 时的 $H^r$ 上，乘积的 $H^r$ 范数由一个因子的 $H^r$ 范数与另一个因子的 $L^infinity$ 范数之积控制。对一致 Hörmander 符号，局部化形式伴随的振荡积分可写成平移截断切片 $theta |-> hat(phi(z) a(z+c, xi - s theta))(theta)$ 的 Fourier 变换在 $c-x$ 处的值；该切片关于 $theta$ 光滑，其各阶坐标导数关于 $theta$ 一致快速衰减。

#theorem[一致符号的定量估计][设 $a$ 为 $m$ 阶一致符号。则其形式伴随符号与伴随余项的各阶一致半范数由 $a$ 的有限多个一致半范数控制，常数与所需导数阶仅依赖于 $n$、$m$ 与余项阶数。特别地，对零阶一致符号，存在仅依赖于 $n$ 与 $V$ 的常数 $C$ 和导数阶 $K$，使 $op("Op")(a)$ 在 $H^0$ 上的算子范数由 $a$ 的至多 $K$ 阶一致半范数控制。对实值标量一阶一致符号，相应的 $L^2$ 斜自伴能量估计成立。]

#proof[把切片的一致快速衰减估计代入振荡积分，逐项估计一致半范数；算子范数界由 Calderón–Vaillancourt 论证给出，实值情形则对 $L^2$ 内积分部。]

Friedrichs 磨光算子 $J_epsilon$ 的象征 $(epsilon^2 norm((2 pi)^(-1) xi)^2 + 1)^(-1)$ 是空间常数的零阶一致符号，其一致半范数在 $epsilon in [0,1]$ 上一致有界，且与 Bessel 位移可交换。对一阶一致标量符号 $a$，换位子 $lr([ J_epsilon, op("Op")(a) ])$ 是零阶一致符号的量子化，因而在 $H^0$ 上一致有界；若 $a$ 构成连续族且其量子化按算子范数连续，则当 $epsilon -> 0$ 时换位子强收敛于零。更一般地，Bessel 位势共轭 $Lambda^(r_1) op("Op")(a) Lambda^(-r_2)$ 由阶数 $r_1 + m - r_2$ 的一致复合符号表示，由此得到 $H^s -> H^(s-m)$ 的定量算子范数界以及时间依赖符号族的算子范数连续性。

#theorem[Weyl 量子化的精确恒等式][记 $W_(1/2)(u,v)$ 为 Weyl–Wigner 分布，$D_j = (2 pi upright(i))^(-1) partial_(x_j)$。则 $W_(1/2)(D_j u, v)(z) = zeta_j W_(1/2)(u,v)(z) + (4 pi upright(i))^(-1) partial_(x_j) W_(1/2)(u,v)(z)$。若 $M_phi$ 为 Schwartz Fourier 乘子，则 $W_(1/2)(M_phi u, M_phi v)(x, zeta) = integral W_phi(w, zeta) W_(1/2)(u,v)(x-w, zeta) dif w$，其中 $W_phi$ 是与 $phi$ 相关的空间 Wigner 核；相应地，以符号 $a$ 定义的 Weyl 二次型满足 $Q_a(M_phi u, M_phi v) = Q_(a *_phi)(u,v)$，其中 $a *_phi$ 是 $a$ 与 $W_phi$ 的空间卷积。]

#proof[第一条恒等式由 Wigner 分布中关于 $t_j$ 的分部积分得到。卷积公式在频率侧把 $M_phi u$ 的 Fourier 变换代入 Wigner 分布的频率表示并作变量替换；对 $W_phi$ 的积分恒等式给出二次型公式。]

最后考虑 $[0,T] times bb(R)^n$ 上的一阶对角实伪微分双曲组
$ - upright(i) partial_t U_j = op("Op")(a_j(t)) U_j + sum_k op("Op")(b_(j k)(t)) U_k + G_j(t) $，初值 $U(0) = U_0$，其中 $a_j$ 为取值于实值一阶一致符号类的连续族，$b_(j k)$ 为零阶一致符号的连续族。

#theorem[对角双曲组的适定性][在上述假设下，对任意 $U_0 in H^0$ 与连续源项 $G$，初值问题在 $H^0$ 中有唯一解，且解对初值与源项连续依赖。]

#proof[先用 Friedrichs 磨光把系统化为 $H^2$ 中的常微分方程组，由一致能量估计得到解的先验界；再由磨光换位子的一致有界性与强收敛取极限。唯一性由同一能量估计应用于两个解之差得到。]

== 伪微分算子的象征演算与对称双曲方程组的适定性

设 $V$、$W$ 为复希尔伯特空间，$n$ 为正整数，并记 $lr(chevron.l xi chevron.r) = sqrt(1 + norm(xi)^2)$。象征类与量子化如下。

#definition[一致 Hörmander 象征类][设 $m, rho, delta in bb(R)$。光滑映射 $a : bb(R)^n times bb(R)^n -> cal(L)(V, W)$ 属于 $S^m_(rho, delta)$，若对任意多重指标 $alpha$、$beta$ 存在常数 $C_(alpha, beta) >= 0$，使
$ norm(partial_x^alpha partial_xi^beta a(x, xi)) <= C_(alpha, beta) lr(chevron.l xi chevron.r)^(m - rho abs(beta) + delta abs(alpha)) $
对一切 $x, xi in bb(R)^n$ 成立。其 Kohn–Nirenberg 量子化先在 Schwartz 函数上定义为
$ "Op"(a) u(x) = integral.double e^(2 pi i lr(chevron.l xi, x - y chevron.r)) a(x, xi) u(y) dif y dif xi $.]

这些类具有单调性：当 $m_1 <= m_2$、$rho_2 <= rho_1$、$delta_1 <= delta_2$ 时有 $S^(m_1)_(rho_1, delta_1) subset S^(m_2)_(rho_2, delta_2)$。逐点复合、逐点伴随以及具有相应导数界的光滑乘子都在这些类中封闭，而 $S^0_(0, 0)$ 恰由混合导数一致有界的光滑象征组成。

#theorem[Calderón–Vaillancourt 定理][设 $0 <= delta <= rho$ 且 $delta < 1$，$a in S^0_(rho, delta)$。则 $"Op"(a)$ 由 Schwartz 函数唯一地延拓为有界线性算子
$ L^2(bb(R)^n; V) -> L^2(bb(R)^n; W) $,
其算子范数只依赖于 $a$ 的有限个导数的一致界。特别地，$S^0_(0, 0)$ 中的象征给出 $L^2$ 有界算子。]

#proof[将象征按频率作二进分解，每一块通过酉伸缩化归为 $S^0_(0, 0)$ 的定量估计；右端的正交性由放大的 Fourier 乘子得到，左端的几乎正交性由积分分部给出。$S^0_(0, 0)$ 的定量界也可由 Gabor 再生公式和相空间原子之间矩阵元的衰减得到，并且对相位参数一致。]

指标是尖锐的：当 $n >= 1$ 且 $m > 0$ 时，Bessel 位势象征 $(1 + norm(xi)^2)^(m/2)$ 不可能有 $L^2$ 有界延拓；坐标乘子 $x_0$ 则不满足 $S^0_(0, 0)$ 的一致估计，因而也不给出 $L^2$ 有界算子。

为了把演算搬到 Sobolev 空间上，记 $H^s(bb(R)^n, V)$ 为 Bessel 位势空间。Bessel 平移 $Lambda^m : H^s -> H^(s - m)$ 是等距算子，在 Schwartz 函数上表现为 Fourier 乘子 $lr(chevron.l xi chevron.r)^m$；沿 $v$ 的方向导数是有界算子 $H^s -> H^(s - 1)$，范数不超过 $2 pi norm(v)$。当维数小于 $2 s$ 时有嵌入 $H^s -> C_0$。

#definition[Sobolev 延拓][设 $s, r in bb(R)$。连续线性算子 $L : H^s(bb(R)^n, V) -> H^r(bb(R)^n, W)$ 称为象征 $a$ 的 Sobolev 延拓，若对任意 Schwartz 函数 $u$ 与 $phi$ 有
$ lr(chevron.l L u, phi chevron.r) = lr(chevron.l "Op"(a) u, phi chevron.r) $.]

这样的延拓若存在则唯一，因为 Schwartz 函数在 $H^s$ 中稠密。

#theorem[一致 Kohn–Nirenberg 象征演算][设 $V$ 为有限维复希尔伯特空间，$m, s in bb(R)$，$a in S^m_(1, 0)$。则存在唯一的连续线性算子
$ L : H^s(bb(R)^n, V) -> H^(s - m)(bb(R)^n, V) $
为 $"Op"(a)$ 的 Sobolev 延拓。此外，若 $a in S^(m_1)_(1, 0)$、$b in S^(m_2)_(1, 0)$，则存在 $c in S^(m_1 + m_2)_(1, 0)$ 使相应算子的复合由 $c$ 表示；每个 $a$ 有同阶的形式 $L^2$ 伴随象征；若 $p$ 一致椭圆，则有光滑阶为任意负数的全局参数拟基本解，并成立相应的先验正则性估计。]

#proof[唯一性由稠密性得到。存在性先在 $L^2$ 上由 Calderón–Vaillancourt 定理给出，再与 Bessel 平移共轭；复合、伴随与参数拟基本解的构造是象征的渐近展开，其各阶余项由 Schrödinger 型的导数估计控制，最后用稠密性延拓到所有 $s$。]

线性对称双曲组是这套演算的主要应用。设 $cal(A)_0(t, x)$ 与 $cal(A)_j(t, x)$ 为 $[0, T] times bb(R)^d$ 上的光滑矩阵函数，各阶导数一致有界，$cal(A)_0$ 为 Hermite 矩阵且满足 $0 < c_0 <= cal(A)_0(t, x) <= C_0$，$cal(A)_j$ 为 Hermite 矩阵，$cal(B)$ 为任意光滑矩阵函数。

#theorem[Friedrichs–Kato 定理][在上述假设下，设 $s >= 1$，$F in C([0, T]; H^s(bb(R)^d, bb(C)^M))$，$U_0 in H^s(bb(R)^d, bb(C)^M)$。则初值问题
$ partial_t U + sum_j cal(A)_j(t) partial_j U + cal(B)(t) U = F(t), quad U(0) = U_0 $
在 $[0, T]$ 上存在唯一的解 $U in C([0, T]; H^s) inter C^1([0, T]; H^(s - 1))$。]

#proof[以 Fourier 象征 $(epsilon^2 norm(xi)^2 + 1)^(-1)$ 定义的 Friedrichs 磨光子 $J_epsilon$ 把方程正则化为 Banach 空间中的线性常微分方程，其 $H^r$ 能量估计关于 $epsilon$ 一致；令 $epsilon -> 0$ 并利用能量关于极限的下半连续性得到解，$L^2$ 差估计给出唯一性。]

最后考虑拟线性情形：系数矩阵 $cal(A)_j$ 与源项 $cal(F)$ 依赖于未知函数 $U$ 的值，并在含原点的开集上光滑。

#theorem[Kato–Majda 局部适定性][设 $s > d / 2 + 1$，初值属于 $H^s(bb(R)^d, bb(C)^M)$ 且取值于某个紧子集。则拟线性对称双曲组存在局部时间 $T > 0$ 上的唯一解 $U in C([0, T]; H^s) inter C^1([0, T]; H^(s - 1))$，它连续依赖于初值，并且是经典意义下 $C^1$ 的。若解在有限区间上保持 $H^s$ 范数及其梯度的一致有界，则它可以延拓。]

#proof[先用频率磨光把方程化为常微分方程组，以带权 $H^s$ 能量和关于磨光参数一致的 Kato–Ponce 型交换子估计、Meyer–Moser 复合估计得到一致的能量微分不等式和一致的生存时间；再取弱极限并由能量下半连续性和 $L^2$ 差估计得到强收敛与唯一性。延拓判据由关于 $norm(U)_(H^s)^2$ 线性的先验估计得到。]

== 伪微分双曲方程的符号演算与适定性

设 $V$、$W$ 为复赋范空间，记 $cal(S)(bb(R)^n, V)$ 为 Schwartz 函数空间，$H^s(bb(R)^n, V)$ 为 $L^2$ 型 Sobolev 空间。把位置与频率拼成相空间点 $z = (x, zeta) in bb(R)^(2n)$，其上带有辛形式 $sigma(z, w) = chevron.l x_z, zeta_w chevron.r - chevron.l zeta_z, x_w chevron.r$，这一分解保持 Lebesgue 测度与欧氏内积。

#definition[全局一致符号与 $tau$-量子化][
称光滑函数 $a(x, xi) : bb(R)^n times bb(R)^n -> cal(L)(V, W)$ 属于全局一致符号类 $S^m_"unif"$，若对任意多重指标 $alpha$、$beta$ 与紧集 $K subset.eq bb(R)^n$，存在常数 $C_(alpha beta K)$ 使 $norm(partial_x^alpha partial_xi^beta a(x, xi)) <= C_(alpha beta K) chevron.l xi chevron.r^(m - abs(alpha))$ 对一切 $x in K$ 成立。对 $tau in bb(R)$ 与 $u, v in cal(S)(bb(R)^n, bb(C))$，$tau$-Wigner 分布 $W_tau(u, v)$ 是由 $u$、$v$ 沿相反方向平移之积经频率方向的 Fourier 积分得到的相空间函数；将它与二次型符号在相空间上积分即得 $tau$-量子化二次型，$tau = 1 slash 2$ 时即为 Weyl 量子化。
]

光滑乘子是最简单的伪微分算子，其在任意实指数 Sobolev 空间上的有界性由导数的一致界控制。

#lemma[一致有界导数的空间乘子][
设 $r >= 0$，$a : bb(R)^d -> bb(C)$ 为缓增光滑函数，且存在 $M >= 0$ 使 $norm(partial^alpha a)_(L^infinity) <= M$ 对一切 $abs(alpha) <= floor(r) + 1$ 成立。则逐点乘法延拓为有界线性算子 $H^r(bb(R)^d, bb(C)) -> H^r(bb(R)^d, bb(C))$，且 $norm(M_a) <= (2 + d)^(floor(r) + 1) M$。
]

#proof[
在频率一侧作 Fourier 变换并用 Leibniz 法则展开，各余项由阶数不超过 $floor(r) + 1$ 的导数控制；这些导数一致有界，故所得常数只依赖 $d$ 与 $r$。
]

该乘子在缓增分布上与逐点乘法一致，并与 Sobolev 嵌入及 $L^2$ 上的逐点乘法相容；它对乘子函数可加，而两个乘子算子的复合对应于乘子的逐点相乘。

#proposition[全局一致符号演算][
设 $a in S^(m')_"unif"(bb(R)^n; cal(L)(W, U))$，$b in S^m_"unif"(bb(R)^n; cal(L)(V, W))$。则存在阶为 $m' + m$ 的一致复合符号，以及阶为 $m' + m - N$ 的一致余项；对 $a in S^m_"unif"(bb(R)^n; cal(L)(V, W))$，同样存在阶为 $m - N$ 的一致伴随余项与阶为 $m$ 的形式伴随符号。若 $V = W$，则 $a$ 唯一地诱导连续线性映射 $H^s(bb(R)^n, V) -> H^(s - m)(bb(R)^n, V)$；空间常值符号 $chevron.l xi chevron.r^r = (1 + norm(xi)^2)^(r slash 2) I$ 由此给出可逆算子 $chevron.l D_x chevron.r^r : H^s(bb(R)^n, V) -> H^(s - r)(bb(R)^n, V)$。
]

#proof[
用光滑紧支截断把符号切成空间局部化的片，证明各片的余项随格点一致衰减，再对格点求和并以一致半范数控制级数；伴随情形完全相同。
]

在 Weyl 情形，相空间平移与调制、空间正交变换以及辛剪切 $(x, zeta) mapsto (x, zeta + S x)$ 都给出二次型的精确酉对称，这些对称与坐标切片恒等式是维数归纳的基础。此外，$W_tau(u, v)$ 关于位置与频率的导数可由被积函数求导得到，关于 $tau$ 的导数可由两次相空间积分精确表出，而其快速衰减在 $tau$ 的任一紧区间上一致。

记 $H^infinity(bb(R)^n, V) = inter.big_(s in bb(R)) H^s(bb(R)^n, V)$。一致伪微分算子保持 $H^infinity$，而 $H^infinity$ 中的每个元素都由一个在几乎处处意义下唯一的光滑函数代表。带时间参数的符号族按全局一致半范数定义连续性与可微性后，即可在 Sobolev 尺度上研究发展方程。

#theorem[上三角双曲伪微分系统的各向异性适定性][
设 $P$ 与 $L$ 分别为 $[0, T]$ 上取值于 $m times m$ 上三角矩阵值的一阶与零阶一致符号族，满足可容许条件：对角元实值且一阶椭圆，次对角元满足 Levi 条件 $L_(i j) in S^(j - i)$。则对任意 $s in bb(R)$、初值 $V_(0, k) in H^(s + k)(bb(R)^n, bb(C))$ 与外力 $F_k in C([0, T], H^(s + k)(bb(R)^n, bb(C)))$，初值问题 $D_t V = P(t, x, D_x) V + L(t, x, D_x) V + F(t)$ 在 $[0, T]$ 上存在唯一的解 $V_k in C([0, T], H^(s + k)(bb(R)^n, bb(C)))$。
]

#proof[
利用上三角结构对分量自下而上归纳：每一步的方程已是单个一阶双曲伪微分方程，可由一致符号的 Sobolev 映射与能量估计求解，再把已得分量代入更高分量作为外力。
]

上述条件不可省略：若对角元纯虚且椭圆（例如 $P_(0 0) = - i chevron.l xi chevron.r$），则问题不再适定；若取 $m = 2$、$P = mat(delim: "(", 0, chevron.l xi chevron.r; 0, 0)$ 而次对角元 $L_(1 0) = -1$ 不属于 $S^(-1)$，同样失效。作为基例，零算子系统的解由 Duhamel 公式 $V_k(t) = V_(0, k) + i integral_0^t F_k(tau) dif tau$ 给出，齐次对角系统 $D_t V = - V$ 的解为 $e^(- i t) V_0$。当 $V_0 in H^infinity$ 且外力连续地取值于每个 $H^r$ 时，解在各 Sobolev 尺度上唯一，因而给出光滑解。

#theorem[Friedrichs–Kato–Majda 适定性][
设 $(A_0, A, B)$ 为 $[0, T] times bb(R)^d$ 上一致强制的光滑线性对称双曲系统，$s >= 1$。则存在只依赖系统而与初值、外力无关的常数，使每个经典解满足指数型 $H^s$ 能量估计；特别地，初值问题存在唯一的经典 $H^s$ 解，齐次系统零初值的解恒为零。
]

#proof[
由 $A_0$ 的一致正定性作对称化，对各阶导数逐阶建立能量恒等式并估计交换子，再由所得能量不等式与标准的逼近论证得到存在唯一性。
]

拟线性情形中，设状态域为含零的开集，系数矩阵光滑且 Hermite，$cal(F)(0) = 0$。当 $s > d slash 2 + 1$ 时，Kato–Majda 定理给出局部经典 $H^s$ 解的存在唯一性以及延拓准则：解或整体存在，或在有限时间内离开任一固定紧集，或空间导数爆破；若解始终停留在某个紧集内且空间导数一致有界，则整体解存在。条件的必要性同样由反例说明：一维 Cauchy–Riemann 型的椭圆系统不满足 $H^s$ 适定性，而 $partial_t u = u^2$ 虽为光滑拟线性对称双曲系统，却不存在整体解。

== q-超几何级数的求和、变换与乘积恒等式

记 $(a; q)_n = product_(k=0)^(n-1) (1 - a q^k)$，并以 $(a; q)_infinity$ 表示相应的无穷乘积；当 $norm(q) < 1$ 时后者对任意 $a$ 收敛。整数指标的版本由 $(a; q)_n = (a; q)_infinity / (a q^n; q)_infinity$ 给出，它满足移位律 $(a; q)_(m+n) = (a; q)_m (a q^m; q)_n$ 以及负指标的反演公式。

#definition[基本超几何级数][设 $r, s in bb(N)$。基本超几何级数是
$ {}_r phi_s (a_1, dots, a_r; b_1, dots, b_s; q, z) = sum_(n=0)^infinity frac((a_1; q)_n dots (a_r; q)_n, (b_1; q)_n dots (b_s; q)_n (q; q)_n) ((-1)^n q^(binom(n, 2)))^(s - r) z^n. $
把求和范围换成 $n in bb(Z)$ 并保持同一通项，即得双边级数 ${}_r psi_s$。]

终止型求和来自有限卷积恒等式。

#theorem[终止型求和][设 $n in bb(N)$，且所出现的分母均不为零。则
$ sum_(m=0)^n frac((a; q)_m (b; q)_(n - m) b^m, (q; q)_m (q; q)_(n - m)) = frac((a b; q)_n, (q; q)_n), $
并且平衡的终止型 ${}_3 phi_2$ 满足 Pfaff–Saalschütz 求和，其值是若干有限 $q$-Pochhammer 乘积之比。]
#proof[两式都是 $q$-二项式卷积恒等式在特定参数下的特殊化；后一情形中取一个参数为终止参数即可。]

非终止情形须附加收敛条件。Heine 的五个 ${}_2 phi_1$ 变换把级数写成无穷乘积与另一个 ${}_2 phi_1$ 之积，Sears–Hall 与 Gasper–Rahman 的 ${}_3 phi_2$ 变换是其平衡型推广，Watson 的连接公式则把一般的 ${}_(N+1) phi_N$ 表示为 $N + 1$ 个 ${}_(M+1) phi_N$ 级数与 $q$-theta 乘积的组合。很良平衡的 ${}_6 phi_5$ 有三种求和：Jackson 的终止型、Rogers 的三参数非终止型，以及 Gasper–Rahman 的非终止型；令部分下参数趋于无穷即得合流的 ${}_5 phi_5$ 求和。

#theorem[Ramanujan 的 ${}_1 psi_1$ 求和][设 $0 < norm(q) < 1$，$a != 0$，$norm(b/a) < norm(z) < 1$，且 $(b; q)_infinity != 0$。则
$ {}_1 psi_1 (a; b; q, z) = frac((q; q)_infinity (b/a; q)_infinity (a z; q)_infinity (q/(a z); q)_infinity, (b; q)_infinity (q/a; q)_infinity (z; q)_infinity (b/(a z); q)_infinity). $]
#proof[先在极点已清除的形式下对正负指标两部分分别求和，再由解析延拓过渡到一般参数。]

收敛圆环的两条边界都是精确的，越界时级数不可和。同一双边机制还给出 Lambert 级数的求和。

#theorem[$q$-theta 级数与三重积][设 $norm(q) < 1$，$q != 0$，$x != 0$。则
$ theta_q (x) = sum_(n in bb(Z)) x^n q^(n(n-1)/2) = (q; q)_infinity (-x; q)_infinity (-q/x; q)_infinity, $
它满足拟周期性 $theta_q (x q^k) = x^(-k) q^(-k(k-1)/2) theta_q (x)$，且其零点恰为 $-q^k$（$k in bb(Z)$）。]
#proof[乘积分解即 Jacobi 三重积；拟周期性与零点刻画由乘积表示直接读出。]

在双边 Lambert 级数方面，Jordan–Kronecker 求和给出 $sum_(n in bb(Z)) frac(z^n, 1 - a q^n)$ 在圆环 $norm(q) < norm(z) < 1$ 上的闭式，其值同样是无穷乘积之比；该圆环的两条边界都是精确的，越界时级数不可和。Andrews–Subbarao–Vidyasagar、Chan–Mao 与 Dixit–Goswami 的求和以及 Ramanujan 的二次—线性变换，都由同一类有限裂项恒等式经极限得到。

#remark[收敛区域][上述非终止求和与变换都在完备赋范域上陈述，级数的绝对可和性由参数的范数条件保证；终止型恒等式则只须在任意域上要求所出现的分母不为零。]

Riemann 的四项 theta 恒等式给出四个 theta 乘积之间的线性关系，Watson 的五重积恒等式则把一个双边级数写成五个无穷乘积之积。取特殊参数即得 Rogers–Ramanujan 恒等式，例如
$ sum_(n=0)^infinity frac(q^(n^2), (q; q)_n) = frac(1, (q; q^5)_infinity (q^4; q^5)_infinity). $
Rogers–Fine 恒等式把一个 ${}_2 phi_1$ 型级数变换为单重级数；Ramanujan 的一般连分数的收敛子趋于两个 $q$-级数之比。

令 $0 < q < 1$。Jackson 的 $q$-Gamma 函数 $Gamma_q (z) = (1 - q)^(1 - z) (q; q)_infinity / (q^z; q)_infinity$ 在右半平面全纯且无零点，满足函数方程 $Gamma_q (z + 1) = frac(1 - q^z, 1 - q) Gamma_q (z)$，并在 $q -> 1^-$ 时在紧集上一致收敛于经典 Gamma 函数。两个 Jackson $q$-指数函数分别等于 $((1 - q) z; q)_infinity^(-1)$ 与 $(- (1 - q) z; q)_infinity$，因而满足 $e_q (z) E_q (-z) = 1$ 与 $D_q e_q = e_q$。左端 Riemann–Liouville $q$-分数阶积分满足半群律与实幂公式，其 Caputo 型导数满足 $I_q^alpha (upright("C") D_q^alpha f)(t) = f(t) - f(0)$；对称 $(q, q^(-1))$ 演算与双基 $(p, q)$ 数则给出相应的导数、积分与 Gauss–Cauchy 乘积公式。

#theorem[$S^2 times S^1$ 三角 beta 积分][设 $q != 0$，$norm(q) < 1$，$a in (bb(C) without {0})^4$ 且 $norm(q) < norm(product_j a_j)$，$u in bb(Z)^4$。去奇异化的单位圆周积分的双边和等于一个由 $q$-Pochhammer 无穷乘积组成的闭式。]
#proof[把每个周道积分项展开为单位圆盘内简单极点留数的收敛级数，用有限反射恒等式消去半整数共振处的分母零点；零磁通和的情形由此直接得到，一般情形再由三项邻接关系归纳。]

== 线性 $q$-差分方程的解析理论与定量收敛速率

设 $K$ 为赋范域。形式幂级数 $f = sum_(n >= 0) a_n x^n$ 的收敛半径严格为正时称为收敛的；形式 Laurent 级数称为收敛的，如果它的幂级数部分收敛。

#definition[收敛幂级数与收敛 Laurent 级数][收敛幂级数全体构成 $K[[x]]$ 的 $K$-子代数 $K \{ x \}$；收敛形式 Laurent 级数全体构成 $K((x))$ 的子域 $K[x^(-1)] \{ x \}$，其中 $f$ 收敛当且仅当 $f = x^n g$，$n in bb(Z)$，$g$ 为收敛幂级数。变量伸缩与乘法求逆都保持收敛性。]

设 $q$ 为可逆元，伸缩自同构 $sigma_q$ 由 $sigma_q (f)(x) = f(q x)$ 给出，并满足 $sigma_q^k = sigma_(q^k)$。线性 $q$-差分算子环 $K((x))[sigma_q]$ 及其收敛系数版本 $K \{ x \}[sigma_q]$ 由斜多项式扩张给出，后者自然嵌入前者。算子对级数的作用由 $(a sigma_q - b)(f) = a f(q x) - b f(x)$ 给出，且单项式穿越一阶因子时 $x^r (a sigma_q - b) = (q^(-r) a sigma_q - b) x^r$。把 $sigma_q$ 换成 $x frac(d, d x)$，即得 Euler 微分算子环。

取 $sigma_q$-不变的实赋值 $v$，例如 Laurent 级数的最低次项指数。算子 $L = sum_j L_j sigma_q^j$ 的 Newton 多边形是点列 $(j, v(L_j))$ 的下凸包，其斜率构成有限多重集。

#lemma[Newton 多边形的可加性][若自同构 $sigma$ 保持赋值 $v$，则 $p q$ 的 Newton 多边形是 $p$ 与 $q$ 的 Newton 多边形的 Minkowski 和；当两者多边形均非空时，$p q$ 的斜率多重集等于两者斜率多重集之和。]

#proof[扭乘积的系数由 $(p q)_n = sum_(i+j=n) p_i sigma^i(q_j)$ 给出，赋值的不变性使每项的赋值可按 $i$ 与 $j$ 分离，下凸包遂逐段相加。]

把 $sigma_q$ 映为 $x^s sigma_q$ 的自同构把全部 Newton 斜率平移 $s$，因而把非正斜率问题化归为正斜率问题。

在 $q -> 1$ 的极限下，$q$-差分方程给出二阶线性常微分方程 $p_2 y'' + p_1 y' + p_0 y = 0$，其解对加法、数乘以及系数乘以非零函数封闭，并在线性坐标伸缩下保持不变。极限方程经幂规范变换 $g(x) = x^rho h(x)$ 化为 Heun 方程族中的标准型：当 $b_2 != 0$、$b_0 != 0$ 且 $b_1^2 != 4 b_0 b_2$ 时得到 Heun 方程，首项系数退化时依次得到合流、双合流与三合流 Heun 方程及其约化形式。

形式 $q$-Borel 变换由 $hat(cal(B))_(q,k)(sum_(n >= 0) a_n x^n) = sum_(n >= 0) a_n q^(-k n(n-1)/2) xi^n$ 给出。沿方向 $theta$ 取开扇形 $S(theta, epsilon)$ 与对数分支 $log_theta w = "log"(e^(-i theta) w) + i theta$，则 Zhang 的 $q$-Laplace 变换 $cal(L)^theta_(q,delta)$ 对单项式可精确求值，其因子为 $q^(delta n(n-1)/2)$。若 $G$ 在该扇形上具有 $q$-指数增长阶 $delta$，则 $cal(L)^theta_(q,delta)(G)$ 局部全纯且一致有界；增长阶 $alpha > delta$ 时得到整体全纯性与相应的增长估计，从而可逐项加速 $q$-Gevrey 级数。

对斜率为 $ell$ 的纯斜率收敛算子，其特征多项式的根的辐角给出奇异方向。在避开这些方向的开扇形上，特征多项式有一致的多项式下界，于是 $q$-Borel 变换所满足的函数方程沿任意非奇异方向解析延拓，并获得 $q$-指数增长估计；$k = ell$ 与 $k < ell$ 两种情形分别给出同阶与降阶的增长阶。

#theorem[Marotte–Zhang 多重可和性定理][设 $q > 1$，$L$ 为系数收敛的线性 $q$-差分算子，其常数项非零，Newton 斜率均为正整数 $k_1 < dots < k_m$。则 $L(hat(f)) = 0$ 的每个形式幂级数解 $hat(f)$ 在除有限多个方向（模 $2 pi$）之外的所有方向上 $"Gq"$-可和，其级为 $(k_1, dots, k_m)$。]

#proof[先由 Newton 斜率的整数性与解析的斜率分裂把算子分解为纯斜率因子，再对每个因子施行 $q$-Borel 变换并在扇形上延拓，最后用 $q$-Laplace 变换逐级还原。]

该结论对系数为收敛 Laurent 级数的算子同样成立；零阶算子的基例无条件成立，而非退化性与斜率的整数性均不可去。

#definition[柯西模、收敛速率与亚稳性速率][设 $(x_n)$ 为伪度量空间 $(X, d)$ 中的序列。$phi$ 称为柯西模，若对所有 $k$、$n >= phi(k)$ 与 $p$ 有 $d(x_(n+p), x_n) <= (k+1)^(-1)$；称为收敛到 $l$ 的速率，若 $n >= phi(k)$ 时 $d(x_n, l) <= (k+1)^(-1)$。$Omega(k, g)$ 称为亚稳性速率，若对每个 $k$ 与每个 $g : bb(N) -> bb(N)$，存在 $N <= Omega(k, g)$，使 $i, j in [N, N + g(N)]$ 时 $d(x_i, x_j) <= (k+1)^(-1)$。]

柯西模给出常值亚稳性速率 $Omega(k, g) = phi(k)$，反之有亚稳性速率的序列必为柯西列；亚稳性速率可与实数阈值形式互相转换，并可沿带速率的序列扰动转移。若单调势函数满足 $0 <= f_n <= B$ 且 $d(x_i, x_j)^2 <= f_j - f_i$（$i <= j$），则 $g$ 的 $M^2 (k+1)^2$ 次迭代给出亚稳性速率，其中 $M$ 为 $B$ 的整数上界。

#proposition[Xu 递推的定量形式][设 $a_n in [0, 1]$，$0 <= s_n <= L$，且 $s_(n+1) <= (1 - a_n) s_n + a_n b_n$。若 $sum a_n$ 以 $theta$ 为发散速率，且 $n >= phi(k)$ 时 $b_n <= (k+1)^(-1)$，则 $(s_n)$ 以由 $theta$、$phi$ 与 $L$ 显式给出的速率收敛到 $0$。加法形式以满足级数柯西模的非负 $c_n$ 代替 $a_n b_n$，结论相同。]

另一类递推 $s_(n+1) <= (1 - gamma a_(n+1)) s_n + (a_n - a_(n+1)) c_n$，其中 $a_n = N / (gamma (n+J))$，在 $J >= N >= 2$ 且 $(c_n)$ 有界时给出线性衰减 $s_n = O(1/(n+J))$，条件 $N >= 2$ 不可放宽。乘积衰减模 $A(m, k)$ 要求 $A(m, k) >= m$ 且 $product_(i=m)^(A(m,k)) (1 - a_i) <= (k+1)^(-1)$；它等价于尾乘积趋于零，并对 $a_n = gamma/(n+J)$ 具有显式的多项式形式 $A(m,k) = ceil((m+J)(k+1)^(1/gamma)) - J$。此外，非负级数的柯西模给出可和性，而 $sum_(n >= 0) t/(n+L)^2$ 具有显式的柯西模与上界 $2 ceil(t)$。

== 定量可求长性与 Riesz 变换的平方函数估计

设 $X$ 为度量空间，$d$ 为非负整数，$cal(H)^d$ 为 $d$ 维 Hausdorff 测度，$B(x, r)$ 为开球。

#definition[Ahlfors–David 正则性与一致可求长性][设 $E subset.eq X$ 为闭集且 $cal(H)^d(E) != 0$。若存在 $C > 0$，使对任意 $x in E$ 及 $0 < r <= op("diam") E$ 都有 $ C^(-1) r^d <= cal(H)^d(E inter B(x, r)) <= C r^d $，则称 $E$ 为 $(d, C)$-Ahlfors–David 正则集。若再存在 $theta > 0$ 与 $M > 0$，使对每个这样的 $x, r$ 都有 $M$-Lipschitz 映射 $g : bb(R)^d -> X$ 满足 $ cal(H)^d(E inter B(x, r) inter g(bb(R)^d)) >= theta r^d $，则称 $E$ 为 $(d, C, theta, M)$-一致可求长集。]

欧氏空间中，$bb(R)^n times bb(R)$ 与 $bb(R)^(n+1)$ 之间的坐标拼接是线性等距同构，其逆为舍去末位坐标的投影。因此，若 $phi : bb(R)^n -> bb(R)$ 为 $M$-Lipschitz 函数，则 $u |-> (u, phi(u))$ 是 $sqrt(1 + M^2)$-Lipschitz 的。$cal(H)^d$ 对平移与伸缩的换元公式在所有维数下成立，单位球测度为正。把 $cal(H)^d$ 限制到正则集上得到局部有限的 Borel 测度，在适当度量 Borel 空间中它对有界集有限，且直径为正时必有 $C >= 1$。闭值域的等距嵌入保持正则性与一致可求长性及其参数。零维的情形是退化的：适当空间中的零维 Ahlfors–David 正则集是有限集，此时一致可求长性与正则性等价；在 $bb(R)^m$ 的最高维 $d = m$，二者同样等价。

#theorem[一致可求长性推出可数可求长性][可分度量 Borel 空间中的一致 $d$-可求长集必为可数 $d$-可求长集。特别地，若 $E subset.eq bb(R)^m$ 一致 $d$-可求长，则存在可数多个定义在 Borel 集上的双 Lipschitz 映射，其像之并覆盖 $E$，至多相差一个 $cal(H)^d$-零测集。]

#proof[由外 Hausdorff 零密度判据：在每个尺度上 Lipschitz 图像所覆盖的测度份额由 $theta$ 控制，零密度的补集于是分解为可求长部分与零测部分。]

#example[平行超平面与调和点列][在 $bb(R)^(n+1)$ 中令 $E_n = lr(\{ x : x_n = 0 \}) union lr(\{ x : x_n = 1 \})$。则 $E_n$ 是 $n$ 维 Ahlfors–David 正则且一致 $n$-可求长的，参数可显式取为 $(C_n, cal(H)^n(B(0, 1)), 1)$，其中 $C_n$ 由单位球的 $cal(H)^n$ 测度给出；$n = 0$ 时它是 $bb(R)$ 中的两点且直径为 $1$，$n >= 1$ 时直径为无穷。与之相对，$bb(R)^(m+1)$ 中的紧可数集 $lr(\{0\}) union lr(\{ (k+1)^(-1) e_0 : k in bb(N) \})$ 直径为 $1$，却对任何维数都不正则。]

再转向卷积核。$d$ 维向量 Riesz 核为 $K_d(x) = norm(x)^(-d-1) x$，其第 $j$ 个坐标分量为 $K_(d, j)(x) = norm(x)^(-d-1) x_j$。$bb(R)^(n+1) without {0}$ 上的 $C^k$ 奇 $-n$ 次正齐次核是承载下列估计的函数类：坐标 Riesz 核属于此类，径向核 $norm(x)^(-n)$ 因不满足奇性、线性坐标函数 $x_0$ 因不满足齐次性而不属于此类。

#proposition[奇齐次核的光滑性与尾部可积性][设 $K$ 为 $bb(R)^(n+1) without {0}$ 上的 $C^2$ 奇 $-n$ 次正齐次核。则存在常数 $C > 0$，使得当 $2 op("dist")(y, y') < op("dist")(x, y')$ 时有 $ abs(K(x - y) - K(x - y')) <= C op("dist")(y, y') op("dist")(x, y')^(-n-1) $；并且对任意满足 $n$ 次多项式球增长条件的 Borel 测度，核差在远离对角线处的 $L^1$ 尾部积分被只依赖于 $K$ 的常数一致控制。]

#proof[齐次性与二阶导在球面上的有界性给出中值型估计；再将积分区域按到集合的距离分层，用球增长条件控制每一层的测度。]

小波方面，存在 $bb(R)^(m+1)$ 上光滑、紧支撑且奇的核 $psi$，使 $psi(t e_0) >= t$ 对 $0 < t < 1$ 成立且其支撑含于闭球 $overline(B)(0, 2)$；其二进伸缩为 $psi_(d, k)(z) = 2^(-k d) psi(2^(-k) z)$。

立方体分解是正则集上的多尺度框架。Christ 立方体树给出尺度 $16^(-k)$ 的嵌套闭立方体；Hytönen–Kairema 的最近父点构造则在紧集上给出尺度 $10^(-k)$、有限分支且恰为 Borel 的立方体系统，并由此定义双侧平坦数 $b beta_infinity (E; x, r)$，即 $E$ 在 $overline(B)(x, r)$ 上被仿射 $n$-平面双侧逼近的归一化误差的下确界。用一族仿射 $n$-平面的并作双侧 $epsilon$-逼近记为 BAUP，用单个平面作双侧逼近记为 BWGL，多尺度的 Carleson 型 BWGL 条件蕴含 BAUP 条件。以 $2$ 为底的 David–Semmes 格点可由 Christ 树经四次停顿构造，对任意闭集存在；同一代相异立方体之交为 $mu$-零测集，各立方体的测度有双侧 Ahlfors–David 界。对具有 $n$ 维上增长条件的测度，还可选取半径在 $lr([frac(5, 8) ell, frac(7, 8) ell])$ 内的薄边界柱面。

#theorem[离集层势的平方函数界][设 $E subset.eq bb(R)^m$ 为 $n$ 维 Ahlfors–David 正则集，$x_0 in.not E$，$K$ 为 $C^2$ 奇 $-n$ 次齐次核。则层势 $cal(S)_(n, K, E) f(x) = integral_E K(x - y) f(y) dif cal(H)^n(y)$ 在 $x_0$ 处可微，且 $ D cal(S)_(n, K, E) f (x_0) = integral_E f(y) D K(x_0 - y) dif cal(H)^n(y) $。向量 Riesz 层势的离集梯度平方函数界成立，当且仅当对每个坐标 $j$，坐标 Riesz 核的相应界成立。]

#proof[在 $x_0 in.not E$ 处核及其导数有界并被可积函数控制，故可在积分号下求导；向量势与坐标势的平方函数只差有限个坐标分量。]

零维时结论退化：零维 Ahlfors–David 正则集满足 Littlewood–Paley 界，整个 $bb(R)^(m+1)$ 则不满足；余维为二时，$bb(R)^2$ 中的单点集不满足零维的离集平方函数界。对测度而言，截断 Riesz 变换 $T_(mu, epsilon)^n f(x) = integral_(epsilon < norm(x - y)) f(y) K_n(x - y) dif mu(y)$ 的 $L^2(mu)$ 有界性由常数 $C_R$ 定量刻画。Ahlfors–David 正则测度满足 $d <= m$，并具有全局球上增长条件，余维一时常数为 $8^(n+1) C$。

#theorem[帐篷平均的 Riesz 消去算子与小波平方和][设 $E subset.eq bb(R)^(n+1)$ 为 $(n, C)$-Ahlfors–David 正则集，$n >= 1$。则帐篷平均的 Riesz 消去算子关于限制在 $E$ 上的 $cal(H)^n$ 满足 $L^2$ 平方函数界。更一般地，在以 $2$ 为底的 David–Semmes 格点上，对零均值、球支撑、尺度归一的 Lipschitz 小波族，小波系数的平方和被 $f in L^2(mu)$ 的范数控制，常数由 $n$、上增长常数与 Lipschitz 常数显式给出。]

#proof[帐篷平均把问题化为相关核 $H_(j, k)(x_1, x_2) = integral_E L(x_1, y) L(x_2, y) dif cal(H)^n(y)$ 的估计，其中 $L$ 为消去核；相消与离对角 Lipschitz 衰减给出 Gram 矩阵的离对角衰减，再由 Schur 检验得到行和与列和的一致界。]

最后记下两类工具：$C^1$ 径向截断函数在 $overline(B)(0, R)$ 上为 $1$、在 $overline(B)(0, sqrt(2) R)$ 外为 $0$；牛顿核为 $Phi_n(z) = log norm(z)$（$n = 1$）与 $Phi_n(z) = -(n - 1)^(-1) norm(z)^(1 - n)$（$n >= 2$）。

== 拟算术平均与拟共形映射

设 $I subset bb(R)$ 为非空区间，$f : I -> bb(R)$ 严格递增。其广义逆 $f^{(-1)}(u) = op("sup") { x in I : f(x) <= u }$ 单调且为 $f$ 的左逆，$f$ 连续时严格递增并在值域上连续。若 $underline(f)$ 为 $f$ 的下半连续包络，则 $f^{(-1)}(u) < x <=> u < underline(f)(x)$，故 $f$ 的跳跃由上下半连续包络刻画。

#definition[加权广义拟算术平均][设 $I$ 为凸区间，$f : I -> bb(R)$ 严格递增，$x_1, dots, x_n in I$，权 $w_i >= 0$ 且 $sum_i w_i > 0$。定义
$ M_f(x, w) = f^{(-1)} ( frac(sum_(i=1)^n w_i f(x_i), sum_(i=1)^n w_i) ) . $]

$M_f$ 落在各正权坐标的最小值与最大值之间，对每个坐标单调并保持常值；把生成元换成 $a f + b$（$a > 0$）不改变它。把各坐标按整数重数重复后取等权平均即可逼近 $M_f$，故等权平均间的比较可传递到带权情形。

在有限非零测度 $mu$ 下，对几乎处处取值于 $I$ 的 $h$ 与 $I$ 上连续严格单调的 $g$，Kolmogorov–Nagumo 平均 $g^{-1} ( mu(X)^{-1} integral_X g(h) dif mu )$ 内蕴、单调、仿射不变。取 $g(t) = t^p$（$p != 0$）或 $g = op("log") t$ 即得 $L^p$ 幂平均 $P_p(h)$。

#theorem[$L^p$ 幂平均的单调性][设 $r < s$，$h > 0$ 几乎处处且相应的幂或对数可积。则 $P_r(h) <= P_s(h)$，等号成立当且仅当 $h$ 几乎处处等于正的常数。]

#proof[把两个幂平均都写成拟算术平均后，比较归结为幂函数与对数函数的凸性；等号情形由严格凸性得到。]

$P_p$ 关于 $p$ 连续且正齐次。若 $u |-> g(1/u)$ 在正半轴上为凸函数，则以 $g$ 生成的拟算术平均不小于调和平均；反之，正齐次的拟算术平均只能是幂平均。

#theorem[拟算术表示与生成元的唯一性][设 $I$ 为非退化凸区间。其一，若 ${F_(a,b)}_(a,b>0)$ 是 $I$ 上满足封闭性、连续性、单调性、幂等性及带权结合律恒等式的二元运算族，则存在连续严格递增的 $phi$ 使 $phi(F_(a,b)(x,y)) = (a phi(x) + b phi(y)) / (a+b)$。其二，若 $M$ 是 $I$ 上连续、严格坐标单调、幂等、对称且双对称的二元平均，则存在这样的 $phi$ 使 $phi(M(x,y)) = (phi(x)+phi(y)) / 2$。两种情形下生成元都在正仿射变换的意义下唯一。]

#proof[第一部分由结合律恒等式分离变量得到。第二部分在紧子区间上反复取中点得到二进网格，其值与层级无关且严格递增，取上确界得到局部生成元；嵌套区间上的仿射唯一性使它们相容，粘合即得整体生成元。]

中点复合泛函 $Psi(u,v) = F((F^{-1}(u)+F^{-1}(v)) / 2)$ 在 $F(I) times F(I)$ 上为凹函数，当且仅当 $F$ 二阶连续可微且 $F'' >= 0$。

转向拟共形部分，设 $X$ 为度量测度空间。曲线可求长是指它在 $[0,1]$ 上连续且有界变差；非负可测密度沿曲线的弧长线积分在单调重参数化下不变。

#definition[曲线族的 $p$-模][可容许密度族由满足 $integral_gamma rho dif s >= 1$（$gamma in Gamma$ 可求长）的可测 $rho : X -> [0, infinity]$ 组成，定义
$ M_p^mu(Gamma) = op("inf")_(rho in op("Adm")(Gamma)) integral_X rho(x)^p dif mu(x) . $]

模对曲线族的次化单调且对可数并次可加，$M_p^mu(Gamma) = 0$ 当且仅当存在 $p$ 次可积的密度使每条曲线上的积分为无穷。在 $bb(R)^n$ 中取 $p = n$ 即得共形模。

设 $e$ 是 $n$ 维空间上的线性同构，$J(e)$ 为雅可比行列式的绝对值。令 $H(e) = norm(e) norm(e^{-1})$，$H_O(e) = norm(e)^n / J(e)$，$H_I(e) = J(e) norm(e^{-1})^n$，$K(e) = max(H_O(e), H_I(e))$。单位球面上的最小伸长量 $ell(T) = op("inf")_(norm(x)=1) norm(T x)$ 满足 $ell(T)^n <= J(T) <= norm(T)^n$。

#theorem[共形线性刚性][在非平凡有限维空间上，$K(e) = 1$、$H_O(e) = 1$、$H_I(e) = 1$、$H(e) = 1$ 与 $e$ 为相似变换这五条相互等价。]

#proof[范数与最小伸长量分别是最大与最小奇异值，$J(e)$ 是全部奇异值之积，故各膨胀量由奇异值之比控制；它们同时等于 $1$ 当且仅当所有奇异值相等。]

设 $U, V subset bb(R)^n$ 为开集，$f : U -> V$ 为同胚。若对每个支撑在 $U$ 内的曲线族 $Gamma$ 都有 $M(Gamma) <= K M(f_* Gamma)$，则称 $f$ 为 $K$-拟共形。此性质对 $K$ 单调，恒等映射为 $1$-拟共形，逆映射与限制保持 $K$，复合时参数相乘。若 $f$ 是 $C^1$ 微分同胚且 $H_O(D f(x)) <= K_O$，则 $M(Gamma) <= K_O M(f_* Gamma)$；若同时两个线性膨胀量都不超过 $K$，则 $f$ 为 $K$-拟共形。可逆仿射映射是 $K(e)$-拟共形的；平面拉伸 $(x_1, x_2) |-> (K x_1, x_2)$ 是 $K$-拟共形的，且参数不能更小。

精确模值给出畸变界：矩形曲线族的 $p$-模为 $b / a^{p-1}$，同心球环的共形模为 $omega_(n-1) / (op("log")(r_2 / r_1))^{n-1}$。由模不等式，把球环 $R(r_1, r_2, x_0)$ 映到 $R(s_1, s_2, y_0)$ 的拟共形映射，其膨胀系数被两环模之比双侧控制；存在 $1$-拟共形映射当且仅当 $r_2 / r_1 = s_2 / s_1$。

在度量空间之间，$eta$-拟对称嵌入要求 $d(x,a) <= t d(x,b)$ 蕴含 $d(f x, f a) <= eta(t) d(f x, f b)$，其中 $eta$ 在非负半轴上连续严格递增；渐近对称则要求该比值在小尺度上趋于 $1$。实直线上的相应类满足 $"SS"(bb(R)) subset "SQS"(bb(R)) inter "S"(bb(R)) subset "QS"(bb(R))$，强类由导数属于 Muckenhoupt 类 $A_infinity$ 的局部绝对连续同胚刻画。Zygmund 函数的图嵌入 $x + i f(x)$ 弱拟对称，小 Zygmund 函数的图嵌入渐近共形，导数属于 $"BMO"$ 时图为弦弧曲线。

平面上的 Beltrami 方程 $partial_(overline(z)) f = mu partial_z f$ 由实对称矩阵 $A(mu)$ 刻画：当 $norm(mu) < 1$ 时 $A(mu)$ 正定且 $A(mu)^{-1} = A(-mu)$，方程等价于右 Cauchy–Green 恒等式 $D f^T D f = J_f A(-mu)$，其自由边界能量积分为零当且仅当 $f$ 几乎处处满足该方程。

#theorem[单位圆盘上的边界畸变与导数界][设 $f$ 为开单位圆盘的 $K$-拟共形调和自同胚且保持原点。则 $f$ 延拓为闭圆盘上的同胚，边界值由 Poisson 积分表示，边界映射双 Lipschitz 且满足 Mori–Hersch–Pfluger 型弦比估计，并且
$ norm(D f(z)) <= K^{3K} 2^{5(K - K^{-1}) / 2} quad (norm(z) < 1) . $]

#proof[利用把圆盘共形映到矩形的 Schwarz–Christoffel 映射及完全椭圆积分给出的模的精确值，由模不等式得到弦比估计，再由 Poisson 表示与 Harnack 梯度估计推出导数界。]

== 空间拟正则映射与四元数谱理论

#definition[拟正则映射][设 $U subset bb(R)^n$ 为开集，$f : U -> bb(R)^n$ 连续。若 $f$ 局部可积并具有弱导数 $D f$，几乎处处 $D f$ 可逆且保定向，而外、内线性膨胀率分别不超过常数 $K_O, K_I >= 1$，则称 $f$ 在 $U$ 上是 $(K_O, K_I)$-拟正则的；当 $K_O = K_I = K$ 时简称为 $K$-拟正则。]

依 Rademacher 型判别法，局部 Lipschitz 映射只要几乎处处满足膨胀率界就是拟正则的。拟正则性对正数倍缩放、保定向线性等距的复合以及开覆盖的粘合封闭。$bb(R)^3$ 上沿单一坐标轴拉伸 $K$ 倍的线性映射是 $(K^2, K)$-拟正则的，而翻转定向的坐标反射不是拟正则的。

论证拟正则性需要两类工具。其一是球面振荡估计：当 $n >= 2$ 且 $p > n - 1$ 时，存在只依赖于 $n, p$ 的常数，使光滑映射在球面上的 $L^p$ 振荡由其导数在相应球冠上的积分控制；证明借助半球图卡，它把球冠展开为超平面中的开球，并在单位球上是 1-扩张的。其二是精确开球填充：开集可被一列两两不交的开球覆盖至零测集，半径可预先限制；逐层迭代并把每个球缩为同心小球，第 $k$ 层的体积为初始体积的 $a^(k n)$ 倍，各层环带合起来穷尽原开集。向量值 Sobolev 演算给出局部空间在强极限与仿射重标下的封闭性，以及余因子算子的范数界与 Piola 恒等式：余因子矩阵散度为零，复合后的散度等于复合前的散度乘以雅可比行列式。

#theorem[空间 Zorich 映射的拟正则性][设 $h : [-1, 1]^2 -> S^2_+$ 是保定向的双 Lipschitz 同胚，且 $h(0, 0) = (0, 0, 1)$。由折叠映射、棋盘奇偶符号与指数伸缩 $e^(x_3)$ 构造的 $cal(Z)_h : bb(R)^3 -> bb(R)^3 without {0}$ 是局部 Lipschitz 的开映射，且是拟正则的，膨胀常数只依赖于 $h$ 的双 Lipschitz 常数。]

#proof[在基本束 $[-1, 1]^2 times bb(R)$ 上映射化为 $e^(x_3) h(x_1, x_2)$，故几乎处处可微，导数可逆且保定向。反射群的强自守性把这些局部估计搬到全空间，膨胀率界随之成立。]

Zorich 映射满足强自守性：$cal(Z)_h(a) = cal(Z)_h(b)$ 当且仅当存在反射之积生成的等距群中的元素 $R$ 使 $a = R(b)$；它满射到 $bb(R)^3 without {0}$，且 $norm(cal(Z)_h(x)) = e^(x_3)$。对奇数 $d$，由 Schröder 方程唯一确定的幂映射满足 $norm(p_(h, d)(x)) = norm(x)^d$，也是拟正则的，且膨胀常数与 $d$ 无关；取正弦型底映射即得标准 Zorich 映射及其幂映射。

迭代理论以共形容量为零的集合为工具：空集、单点与可数并具有零容量，含开球的集合则不然。爆破 Julia 集由那些邻域的迭代像的余集不具有零容量的点组成，其补集为拟 Fatou 集，后者对连续开映射完全不变。

四元数代数 $bb(H)$ 中，实部与虚部模长相同的元素构成轴向 2-球面 $[q]$；Ostrowski 定理断言 $q' in [q]$ 当且仅当 $q' = u q u^(-1)$，$u$ 为单位四元数。被轴向球面饱和的子集称为轴对称集。对纯虚单位 $I$，切片嵌入 $iota_I : bb(C) -> bb(H)$ 是实线性等距与含幺代数同态。

#definition[左切片正则函数][设 $U subset bb(H)$。若对每个纯虚单位 $I$ 与每个满足 $iota_I(z) in U$ 的 $z in bb(C)$，限制 $w mapsto f(iota_I(w))$ 在 $z$ 处实可微并满足 Cullen–Cauchy–Riemann 方程，则称 $f$ 在 $U$ 上左切片正则。]

右系数幂级数都是左切片正则的。在正交切片 $I, J$ 下，分裂引理把 $f(iota_I(z))$ 写成 $iota_I(F(z)) + iota_I(G(z)) J$，并把切片正则性化为 $F, G$ 的全纯性，由此得到 Liouville 定理、恒等原理与表示公式。后者给出沿单个切片的唯一延拓；切片 $*$ 乘积、正则共轭、对称化与 $*$ 逆在轴对称切片域上封闭，且 $f * f^(-*) = f^(-*) * f = 1$。

#theorem[S-谱的切片刻画][设 $V$ 为右四元数 Banach 空间，$A$ 为其上有界右线性算子，$Q_r(A) = A^2 - 2 op("Re")(r) A + norm(r)^2$。对虚单位 $I$ 与 $z in bb(C)$，有 $iota_I(z) in sigma_S(A)$ 当且仅当 $z$ 属于切片复化算子 $A_I$ 的复谱；预解集是开集，谱集非空。]

#proof[沿切片把右四元数作用限制为复数作用，得到复 Banach 空间与算子 $A_I$；二次 S-铅笔在此分解为 $(A_I - z)(A_I - bar(z))$，可逆性在两侧相互对应。]

在含幺实代数中，$sigma_S(s) = [s]$，左、右 S-预解式满足混合预解方程，互反 S-铅笔的逆可展开为实系数 Chebyshev 级数。Fredholm 理论经切片复化转移而来：复化保持 Fredholm 性与 Browder 性，指标可加，紧扰动保持指标，交换时保持 Browder 性。对孤立的轴向球面，Riesz 投影给出值域与核上的谱分解，其秩有限当且仅当相应的铅笔是 Weyl 算子。

右四元数 Hilbert 空间上有 Cauchy–Schwarz 不等式，右线性算子的伴随仍右线性，矩阵算子的伴随为共轭转置。数值域是单位向量上 Rayleigh 商 $chevron.l x, T x chevron.r$ 的像，数值半径 $w(T)$ 是其模的上确界；自伴或反自伴时 $w(T) = norm(T)$，且 $w(T) = 0$ 当且仅当 $T = 0$。

#theorem[Kittaneh 不等式][对任意有界右线性算子 $T$ 有
$ 1/2 sqrt(norm(T^* T + T T^*)) <= w(T) <= 1/sqrt(2) sqrt(norm(T^* T + T T^*)) $。
常数 $1/2$ 与 $1/sqrt(2)$ 均最佳，且 $norm(T) <= 2 w(T)$。]

#remark[四元数 Crouzeix 问题][有限维四元数矩阵的数值域紧，但不必凸：一阶矩阵的数值域是整个纯虚单位球面，含 $i$ 与 $-i$ 却不含 $0$。是否存在与维数无关的常数 $R$，使多项式的算子范数不超过 $R$ 倍于它在数值域上的上确界范数，仍未解决；一维时最佳常数为 $1$，且任何普适常数满足 $R >= 1$。]

== Radon 变换、切片对偶与反演

设 $omega$ 为 $bb(R)^n$ 中的单位向量，$H_omega = (bb(R) omega)^perp$ 为与它垂直的超平面。映射 $(s, y) mapsto s omega + y$ 是 $bb(R) times H_omega$ 到 $bb(R)^n$ 的线性等距同构，并保持 Lebesgue 测度，故可积函数满足切片分解
$ integral_(bb(R)^n) f(x) dif x = integral_(bb(R)) integral_(H_omega) f(s omega + y) dif y dif s . $

#definition[超平面 Radon 变换][对可积函数 $f : bb(R)^n -> bb(C)$，令
$ R f(omega, s) = integral_(H_omega) f(s omega + y) dif y, quad omega in bb(S)^(n-1), quad s in bb(R). $
这是 $f$ 在超平面 $lr(\{ x | chevron.l x, omega chevron.r = s \})$ 上关于 $(n-1)$ 维 Lebesgue 测度的积分。]

记 $cal(F) f(xi) = integral_(bb(R)^n) f(x) e^(-i chevron.l x, xi chevron.r) dif x$。切片分解立即给出如下基本对偶。

#theorem[投影切片定理][若 $f in L^1(bb(R)^n)$，则对每个单位向量 $omega$ 与每个 $eta in bb(R)$，
$ cal(F)(s mapsto R f(omega, s))(eta) = cal(F) f(eta omega). $]
#proof[将 $cal(F) f(eta omega)$ 按 $bb(R) times H_omega$ 的切片分解展开，再对 $y$ 作平移即得。]

若一个 $L^1(bb(R))$ 函数在有界区间外几乎处处为零，则其 Fourier 变换在任一非空开区间上消失即恒为零；结合 $L^1$ Fourier 变换的唯一性可知，$R f$ 在所有方向上恒为零时 $f$ 几乎处处为零。

在平面中，记 $omega(theta) = (cos theta, sin theta)$，$omega^perp(theta) = (-sin theta, cos theta)$，并以 $gamma_(theta, p)(s) = p omega(theta) + s omega^perp(theta)$ 参数化法向角为 $theta$、有向距离为 $p$ 的直线。平面 Radon 变换为 $cal(R) f(theta, p) = integral_(bb(R)) f(gamma_(theta, p)(s)) dif s$，其中 $s$ 是弧长参数。它满足对径对称 $cal(R) f(theta + pi, -p) = cal(R) f(theta, p)$；若 $g$ 与旋转平移 $T_(x_0, y_0, phi)$ 复合，则 Radon 变换在 $(theta, p)$ 处的值等于 $cal(R) g(theta - phi, p - x_0 cos theta - y_0 sin theta)$。若 $f(x, y) = g(x^2 + y^2)$，则 $cal(R) f(theta, p) = cal(A) g(p)$，其中 $cal(A) g(p) = integral_(bb(R)) g(p^2 + s^2) dif s$ 是 Abel 投影。

奇核 $K(r, s) = (r^2 - s^2)^(-1/2)$ 是这些径向积分的来源：代换 $s = r sin theta$ 给出
$ integral_0^r s^m K(r, s) dif s = r^m integral_0^(pi/2) (sin theta)^m dif theta, $
特别地 $integral_0^r K(r, s) dif s = pi / 2$，且 $s mapsto K(r, s)$ 在 $[0, r]$ 上可积。在 $bb(R)^n$ 中反复使用 Euler Beta 积分，可把迭代的 Abel–Funk 核化为 $(t^2 - s^2)^(n-3)$ 的常数倍，这是奇数维反演公式的出发点。

#example[椭圆、矩形与圆盘][设 $a, b > 0$，$E_(a, b) = lr(\{ (x, y) | x^2 / a^2 + y^2 / b^2 <= 1 \})$，$D_(a, b)(theta) = b^2 sin^2 theta + a^2 cos^2 theta$。则
$ cal(R) bold(1)_(E_(a, b))(theta, t) = cases(2 a b sqrt(D_(a, b)(theta) - t^2) / D_(a, b)(theta) & "若" t^2 <= D_(a, b)(theta), 0 & "否则") $
圆 $b = a$ 时它化为 $2 sqrt(a^2 - t^2)$。对中心矩形 $Q_(a, b) = lr(\{ (x, y) | abs(x) <= a and abs(y) <= b \})$，直线与之相交当且仅当 $abs(p) <= a abs(cos theta) + b abs(sin theta)$，此时 Radon 变换等于两个半平面约束所给交区间的长度；开单位圆盘的弦剖面为 $2 sqrt(1 - s^2)$。对径向 Gaussian $f_a(x, y) = e^(-a(x^2 + y^2))$（$a > 0$），有 $cal(R) f_a(theta, p) = sqrt(pi / a) e^(-a p^2)$，从而 $f_a(x, y) = (a / pi) cal(R) f_a(0, x) cal(R) f_a(0, y)$。]

一般情形是仿射 $d$-平面 $xi = sigma + x''$ 的 Radon 变换 $cal(R)_d f(xi) = integral_sigma f(y + x'') dif y$，其中方向子空间 $sigma$ 为 $d$ 维，$x'' in sigma^perp$。它对线性等距、平移与伸缩协变，当 $d = n - 1$ 时即超平面 Radon 变换。Grassmann 流形 $G(n, d)$ 上赋 $O(n)$ 不变概率测度，对偶变换为
$ cal(R)_d^* phi(x) = integral_(G(n, d)) phi(sigma + "proj"_(sigma^perp) x) dif sigma . $

#theorem[$d$-平面正规算子][设 $0 < d < n$，$f$ 为 $bb(R)^n$ 上连续紧支函数。则
$ cal(R)_d^* cal(R)_d f(x) = (omega_(d-1) / omega_(n-1)) integral_(bb(R)^n) f(x - y) norm(y)^(-(n - d)) dif y, $
其中 $omega_k$ 是 $bb(R)^(k+1)$ 中单位球的体积。特别地，若 $f in C_c^infinity$，则 $cal(R)_d^* cal(R)_d f in C^infinity$；若 $cal(R)_d f$ 在所有与集合 $U$ 相交的仿射 $d$-平面上为零，则 $cal(R)_d^* cal(R)_d f$ 在 $U$ 上为零；$cal(R)_d f$ 在所有仿射 $d$-平面上为零时 $f$ 恒为零。]
#proof[把 $cal(R)_d^* cal(R)_d f(x)$ 写成在 $G(n, d)$ 与 $sigma$ 上的二重积分并交换积分次序，再用 $O(n)$ 不变概率测度的唯一性把内层积分化为 $norm(y)^(-(n - d))$ 的常数倍。]

#corollary[平面正规算子与圆盘上的 $L^2$ 估计][在 $bb(R)^2$ 上有 $cal(R)^* cal(R) f = 4 pi (-Delta)^(-1/2) f$，其中右端是核为 $norm(x - y)^(-1)$ 的 Riesz 位势，径向 Gaussian 满足其全部假设。限制到开单位圆盘 $bb(D)$，$cal(R)_bb(D)$ 是从 $L^2(bb(D))$ 到 $L^2(bb(S)^1 times bb(R), mu)$ 的有界线性算子，其中 $mu$ 是球面测度与 $(1 - s^2)^(-1/2) dif s$ 的乘积，其范数不超过 $sqrt(4 pi)$。]

球谐函数给出切片公式的另一形式。设 $Y$ 为 $bb(S)^(n-1)$ 上 $l$ 次球谐函数，$f_(l, Y)(r) = integral_(bb(S)^(n-1)) f(r theta) Y(theta) dif sigma(theta)$ 为径向投影系数；则紧支连续函数 $f$ 的 Radon 变换在方向 $omega$ 处的切片是 $Y(omega)$ 与一个只含 $f_(l, Y)$ 及归一化 Gegenbauer 多项式 $P_l^((n))$ 的径向积分之积。这些多项式满足统一的 Rodrigues 公式 $(1 - x^2)^((n-3)/2) P_l^((n))(x) = K (dif^l)/(dif x^l) (1 - x^2)^(l + (n-3)/2)$（$K != 0$）与 $P_l^((n))(1) = 1$；若所有球谐径向系数都为零，则连续函数恒为零。相应的球面 Funk–Hecke 带状乘子是 Legendre 矩 $cal(F)_n(psi) = integral_(-1)^1 psi(t) P_n(t) dif t$，偶数次数时它对奇函数取零。

滤波反投影所需的角向展开依赖第一类 Bessel 函数：Jacobi–Anger 积分 $integral_(-pi)^pi e^(i n theta) e^(i x cos theta) dif theta = 2 pi i^n J_n(x)$ 给出 $abs(J_n(x)) <= 1$；$J_0$ 的正零点可排成严格递增序列 $j_(0, 1) < j_(0, 2) < dots$，全为单零点且趋于无穷，每个区间 $[a, a + pi]$（$a > 0$）至少含一个零点。

最后，对集合 $K subset bb(R)^n$ 的截面体积 $A_K(xi, t) = "vol"_(n-1)(lr(\{ y in H_xi | t xi + y in K \}))$，当 $K$ 紧且 $norm(xi) = 1$ 时有矩恒等式
$ integral_(bb(R)) A_K(xi, t) t^k dif t = integral_K chevron.l x, xi chevron.r^k dif x . $
奇数维时单位球的截面体积在 $[-1, 1]$ 上是 $n - 1$ 次多项式，一般维数下其平方是 $2(n-1)$ 次多项式，仿射椭球的情形阶数为 $2$。

== 实数上的根、展开与极值

实数幂函数在负底数上取主值支，$x^(1/3)$ 因而在负半轴上不再是立方映射的逆。为此先引入带符号的立方根。

#definition[带符号立方根][对 $x in bb(R)$，令
$ op("cbrt")(x) = cases(x^(1/3) & "若" 0 <= x, -(-x)^(1/3) & "若" x < 0) $
它是奇函数，保持乘法且严格递增，因而给出 $bb(R)$ 上以立方为逆的序同构；在 $x != 0$ 处其导数为 $1 / (3 op("cbrt")(x)^2)$，而在 $0$ 处不可微。]

#theorem[Cardano 公式][设 $p, q in bb(R)$，并记 $Delta = -(4 p^3 + 27 q^2)$。若 $Delta <= 0$，则
$ op("cbrt")(-q/2 + sqrt(q^2/4 + p^3/27)) + op("cbrt")(-q/2 - sqrt(q^2/4 + p^3/27)) $
是方程 $x^3 + p x + q = 0$ 的实根；若 $Delta < 0$，则它是唯一的实根。]

#proof[根号内的量 $q^2/4 + p^3/27$ 等于 $-Delta/108$，故非负。代入后由带符号立方根的乘法性与奇性即可消去三次项；唯一性由判别式的符号给出。]

部分几何和 $G_n(y) = sum_(k=1)^n y^k$ 在非负半轴上严格递增。对每个 $n >= 1$，方程 $G_n(y) = 1$ 在 $(1/2, 1)$ 内有唯一解 $y_n$，它满足 $2 y_n - 1 = y_n^(n+1)$，随 $n$ 递减并趋于 $1/2$；其倒数是 $u^n = sum_(k=0)^(n-1) u^k$ 的唯一正根，并随 $n$ 趋于 $2$。特别地 $y_2 = (sqrt(5) - 1) / 2$。

可测性在加法映射上留下深刻印记。Steinhaus 定理指出：两个正测度可测集的和集含有非退化开区间。由此，Ostrowski 证明加法映射若在正测度集上有界则为线性，Sierpiński 与 Fréchet 又分别把条件减弱为几乎处处可测与 Borel 可测。Darboux 的二分法更精确：加法映射或为 $x -> f(1) x$，或其图像在整个平面中稠密。因此连续、单调、有界、几乎处处可测、Borel 可测等八种正则性条件彼此等价。把 $bb(Q)$ 上线性映射延拓，可得处处不连续且图像稠密的加法映射。中点方程、指数方程与对数方程的可测或连续解也由此分类为仿射函数、$e^(c x)$ 与 $c log x$。

进制展开给出另一类精确分类。设底 $b > 1$。每个 $x in [0, 1)$ 有唯一的正则数字序列；$b$ 进有理数恰有两个展开，其一最终为零，另一最终全为 $b-1$；在 $(0, 1]$ 上改取非终止展开，又得到唯一性。并入整数部分即得整条实轴的双射。Euler–Lagrange 定理断言：数字序列的值是有理数，当且仅当该序列最终周期。取前 $n$ 位数字得到的有理数单调逼近 $x$，误差小于 $b^(-n)$；$sqrt(2)$ 的二进制截断是 $bb(Q)$ 中不以有理数为极限的 Cauchy 列。将第 $n$ 位数字加 $1$ 模 $b$ 的对角构造在 $b >= 3$ 时避开任何给定序列的值域，故实数不可数。

#definition[右 Dini 导数][对 $f : bb(R) -> bb(R)$ 与 $x in bb(R)$，令
$ D^+ f(x) = op("limsup")_(y -> x^+) (f(y) - f(x)) / (y - x) $
其值取在扩充实数中；左导数与下导数类似定义。]

#theorem[Zygmund–Scheeffer 判别][设 $f$ 在凸集 $s$ 上连续。若在某个可数集之外有 $0 <= D^+ f(x)$，则 $f$ 在 $s$ 上单调。]

#proof[用可数例外集构造严格单调的辅助摄动，再对连续函数应用经典的 Dini 论证。]

同一判别给出：右 Dini 导数被 $K$ 夹住当且仅当 $f$ 为 $K$-Lipschitz；两个连续函数的右 Dini 导数在可数集之外相等，则其差为常数。导函数具有介值性，而单调函数连续当且仅当它具有介值性。半连续情形有积分形式：若 $f$ 下半连续且下右 Dini 导数不超过可积函数 $g$，则 $f(t) - f(s) <= integral_s^t g(r) dif r$。右 Dini 导数在内部单调的连续函数为凸；凸函数与局部半凸函数至多在可数个点不可微。开集的连通分支至多可数，其长度可和；任意集合去掉其完美核后为零测集。在伪度量空间上，二次下包络 $Q_tau f(x) = op("inf")_y (f(y) + d(x, y)^2 / (2 tau))$ 与其对偶的上包络复合成 Lasry–Lions 正则化：它保持全局最小值，在下半连续点随 $tau -> 0^+$ 收敛，其梯度在 Hilbert 空间上以 $max(sigma^(-1), (tau - sigma)^(-1))$ 为 Lipschitz 常数。

#theorem[对数平均的比较][对 $a, b > 0$，令 $L(a, b) = (a - b) / (log a - log b)$，并在 $a = b$ 时取 $L(a, a) = a$。则
$ sqrt(a b) <= L(a, b) <= (a + b) / 2 $
且 $a b (a + b) / 2 <= L(a, b)^3$，后一不等式取等号当且仅当 $a = b$。]

#proof[写成积分表示 $L(a, b) = integral_0^1 a^t b^(1 - t) dif t$ 后，前两个不等式分别由算术—几何平均不等式与 $t$、$1 - t$ 的对称性得到；第三个不等式归结为双曲不等式 $s^3 cosh s < (sinh s)^3$。]

Stolarsky 平均 $S_gamma(a, b) = (gamma - 1) / gamma dot (a^gamma - b^gamma) / (a^(gamma - 1) - b^(gamma - 1))$ 夹在 $min(a, b)$ 与 $max(a, b)$ 之间，关于阶 $gamma$ 递增，且不小于对数平均；$gamma = 2$ 时退化为算术平均。Radon 不等式断言：对非负 $x_i$、正 $a_i$ 与 $p > 0$，
$ (sum_i x_i)^(p + 1) / (sum_i a_i)^p <= sum_i x_i^(p + 1) / a_i^p $
等号当且仅当比值 $x_i / a_i$ 恒定；$p = 1$ 给出 Titu 引理，并由此得到加权算术—调和平均不等式。

对称三元的极值由固定的和与积决定：在 $x + y + z = S$、$x y z = P < S^3 / 27$ 下，$x y + y z + z x$ 的两端由 $(S alpha / 2, S alpha / 2, S(1 - alpha))$ 的排列取得，其中 $alpha$ 是 $t^2 - t^3 = 4 P / S^3$ 在 $(0, 2/3)$ 内的唯一根。等变量方法进一步表明：若 $u -> f'(u^(1/(k - 1)))$ 严格凸，则在固定 $sum_i x_i^k$ 的约束下，$sum_i f(x_i)$ 的最大点有 $d - 1$ 个变量相等。Melas 函数 $H_p(z) = p z^(p - 1) - (p - 1) z^p$ 在正半轴上以 $z = 1$ 为唯一最大点，它在 $[1, p / (p - 1)]$ 上有连续且严格递减的反函数。Nike 定理断言：若 $f$ 有 $m >= 2$ 阶导数，$f^((m)) > 0$，且各阶导数在端点附近满足相应的符号条件，则 $f$ 有唯一零点与唯一极小点；对有限多个函数的逐点极大值取单侧导数，得到有限 Danskin 公式。

#theorem[子集和的稠密性][设非负序列 $x_k$ 趋于 $0$ 且级数 $sum_k x_k$ 发散，则其非空有限子集和组成的集合在 $[0, infinity)$ 中稠密。]

#proof[对给定的 $t$ 与 $epsilon > 0$，从充分远处起逐项取数使部分和刚超过 $t$，再由项趋于 $0$ 控制超出量不超过 $epsilon$。]

乘积版本把条件换成 $0 < a_k < 1$、$a_k -> 1$ 且 $sum_k (1 - a_k)$ 发散，结论是有限子积在 $[0, 1]$ 中稠密。取 $x_k$ 为奇素数的倒数，即得奇素数倒数级数发散。

== 再生核希尔伯特空间：表示、乘子与算子

设 $X$ 为集合，$V$ 为希尔伯特空间。取值于 $V$ 的再生核希尔伯特空间 $cal(H)$ 是点值映射连续的 $V$ 值函数希尔伯特空间，于是存在有界线性算子 $k_x : V -> cal(H)$ 使 $lr(chevron.l k_x v, f chevron.r) = f(x)(v)$，算子值核为 $K(x, y) = k_x^dagger k_y$。

#definition[正半定核算子值核与样本子空间][算子值核 $K : X times X -> op("Hom")(V, V)$ 称为正半定的，如果存在希尔伯特空间 $W$ 与有界线性算子族 $phi(x) : V -> W$ 使 $K(x, y) = phi(x)^dagger phi(y)$。给定有限样本 $x_1, dots, x_n$，样本子空间 $op("span") lr(\{ k_(x_i) v \})$ 有限维，其上的正交投影保持各样本点处的函数值。]

#theorem[向量值表示定理][设 $L$ 是 $V^n$ 上的连续损失泛函且有下界，$r : bb(R) -> bb(R)$ 连续、在 $[0, infinity)$ 上单调且趋于无穷。则极小化 $L(f(x_1), dots, f(x_n)) + r(norm(f)^2)$ 的每个元素都属于样本子空间。]

#proof[作关于样本子空间的正交分解。正交投影保持样本值，故损失项不变；由勾股定理范数不增，而惩罚项单调，故去掉垂直分量不会使目标函数增大。]

若实标量核二阶连续可微，则每个 $f in cal(H)$ 都 Fréchet 可微，且 $D f(y) v = lr(chevron.l partial_v k_y, f chevron.r)$，其中 $partial_v k_y$ 是差商 $t^(-1)(k_(y + t v) - k_y)$ 的范数极限。

标量核称为正半定的，如果它对称且一切有限 Gram 矩阵正半定。乘积核的 Gram 矩阵是因子 Gram 矩阵的 Kronecker 积，故正半定性与严格正定性对乘积封闭，逐项乘积由 Schur 乘积定理封闭。Gauss 核与逆多二次核正半定，Hardy 正指数多二次核则不是。

核联合连续且对角有界时，测度 $P$ 的核均值嵌入 $mu_P = integral_Z k(z, x) dif P(x)$ 满足 $lr(chevron.l k_y, mu_P chevron.r) = integral_Z k(y, x) dif P(x)$；两个均值嵌入的距离平方即最大均值偏差，可积密度的嵌入 Gram 矩阵正半定，正定当且仅当嵌入线性无关。

#theorem[压缩乘子的缺陷核刻画][设 $k, ell$ 为标量核，$cal(H)_k, cal(H)_ell$ 为相应的向量值再生核希尔伯特空间，$Phi(x) : E -> F$ 为有界线性算子，$c >= 0$。存在逐点实现乘以 $Phi$ 且范数不超过 $c$ 的乘子 $M : cal(H)_k -> cal(H)_ell$，当且仅当核算子值核 $c^2 ell(z, w) "id"_F - k(z, w) Phi(z) Phi(w)^dagger$ 正半定。]

#proof[充分性先在核截面的线性张成上定义算子，由正半定性得到范数界，再完备化延拓；必要性则由伴随在核向量上的作用给出。]

若逐点乘法把完备的 $cal(H)_k$ 映入完备的 $cal(H)_ell$，则由闭图定理有界。以处处非零的函数 $delta$ 同时重标 $k$ 与 $ell$ 不改变上述刻画与各范数界；在某点达到范数 $1$ 的压缩乘子必处处达到范数 $1$。在集合 $Y$ 上为零的函数构成闭子空间，其核仍正半定；单点情形给出 Schur 补 $k(w, v) - k(w, z_0) k(z_0, v) / k(z_0, z_0)$。

称 $(k, ell)$ 为完全 Pick 对，如果 $k, ell$ 正半定，且使有限块 Pick 矩阵正半定的每个矩阵值插值问题都有乘子解；$k$ 是完全 Pick 核是指 $(k, k)$ 为完全 Pick 对。Shimorin 的必要条件：若 $(k, ell)$ 是完全 Pick 对且 $k(x, x) != 0$，则存在正半定标量核 $g$ 使 $ell(z, w) = k(z, w) g(z, w)$。对角非零的完全 Pick 核可唯一分解为不可约块。

#theorem[广义 Leech 定理][设 $s$ 是对角非零的不可约完全 Pick 核，$A(x), B(x)$ 为取值于希尔伯特空间的有界线性算子族。若核算子值核 $s(z, w)(A(z) A(w)^dagger - B(z) B(w)^dagger)$ 正半定，则存在压缩乘子 $Phi$ 使 $A(x) = Phi(x) B(x)$。]

#proof[在核截面生成的希尔伯特空间上构造隐伏等距算子并扩张为压缩算子，限制到相应子空间即得所需乘子。]

单位圆盘上的 Szegő 核 $(1 - z overline(w))^(-1)$ 是不可约的完全 Pick 核，Bergman 核 $(1 - z overline(w))^(-2)$ 则不是。复单位球上的 Drury–Arveson 核同时是正规化完全 Nevanlinna–Pick 核与正规化 de Branges–Rovnyak 核。

设 $cal(H)$ 为标量再生核希尔伯特空间，$hat(k)_x = k_x / norm(k_x)$。$A$ 的 Berezin 符号是 $tilde(A)(x) = lr(chevron.l hat(k)_x, A hat(k)_x chevron.r)$，Berezin 数与 Berezin 范数分别为 $op("sup")_x norm(tilde(A)(x))$ 与 $op("sup")_x norm(A hat(k)_x)$；后者不超过算子范数且是忠实范数。

#theorem[解析空间上的 Berezin 唯一性][设 $U subset bb(C)$ 为开连通集，$cal(H)$ 是 $U$ 上完备的解析标量再生核希尔伯特空间。则对有界线性算子 $A$，$tilde(A) = 0$ 当且仅当 $A = 0$；等价地，其 Berezin 数为零当且仅当 $A = 0$。]

#proof[配对 $(z, w) mapsto lr(chevron.l k_z, A k_(overline(w)) chevron.r)$ 在 $U times overline(U)$ 上联合全纯，在对角线上恒为零，故恒为零；核向量张成稠密，于是 $A = 0$。离散的两点空间上存在 Berezin 符号为零的非零算子。]

对符号 $g : X -> bb(K)$，极大乘法算子 $M_g$ 的定义域由使 $g f$ 仍属于 $cal(H)$ 的 $f$ 组成，它是闭算子，稠定定义时其伴随以 $overline(g(x))$ 为特征值作用于 $k_x$。$phi : X -> X$ 诱导的极大复合算子同样闭，其伴随把 $k_x$ 推为 $k_(phi(x))$。对连续轨迹 $theta$，占用核 $integral_0^T k_(theta(t)) dif t$ 满足 $lr(chevron.l integral_0^T k_(theta(t)) dif t, f chevron.r) = integral_0^T f(theta(t)) dif t$。紧齐性空间上，群不变且 $L^2(mu)$ 中像仍闭的闭子空间成为再生核希尔伯特空间，其核满足 $K_(g x)(y) = K_x(g^(-1) y)$。

#theorem[平方根等距][设 $T$ 为紧的第二可数 Borel 空间，$mu$ 为有限测度，$cal(H)$ 的核 $K$ 联合连续。则包含映射 $J : cal(H) -> L^2(mu)$ 是 Hilbert–Schmidt 算子，积分算子 $L_K = J J^dagger$ 是自伴非负的迹类算子，迹为 $integral K(x, x) dif mu(x)$。若 $J$ 与 $L_K$ 都单射，则有线性等距同构 $L^2(mu) tilde.eq cal(H)$，把 $sqrt(L_K) g$ 映为 $J^dagger g$。]

#proof[伴随由 $(J^dagger g)(y) = integral K(y, x) g(x) dif mu(x)$ 给出，于是 $norm(sqrt(L_K) g) = norm(J^dagger g)$；单射性使 $J^dagger$ 的值域稠密，故该对应延拓为等距同构。]

Taylor–Sobolev 空间 $cal(W)_2^r[a, b]$ 是初始 Taylor 射流 $bb(R)^r$ 与 $r$ 阶弱导数的 $L^2((a, b))$ 的直和，再生核由截断 Peano 核给出，$cal(W)_2^1[0, 1]$ 的核为 $1 + op("min")(y, s)$，并给出平方根等距的实例；二元混合情形的再生核为乘积核。不定情形下，基本对称把再生核向量变为 $J k_x$，不相交的再生核希尔伯特空间对给出实现核之差的差空间。
#context metadata(counter(page).get().first()) <pages>
