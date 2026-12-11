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
