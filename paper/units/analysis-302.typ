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
