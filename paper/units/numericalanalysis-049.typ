== 数值求积的误差结构

#definition[节点求积与精确阶][设 $Omega subset bb(R)^d$ 可测，节点求积规则 $xi=(x_j,w_j)_{j=1}^J$ 定义为
$ Q(xi,f) = sum_(j=1)^J w_j f(x_j). $
若对每个总次数不超过 $p$ 的多项式 $P$ 均有 $Q(xi,P)=integral_Omega P$，则称 $xi$ 在 $Omega$ 上 $p$ 阶精确。随机规则 $mu$ 若几乎处处 $p$ 阶精确，且对每个可积 $f$ 都有 $bb(E)_mu Q(xi,f)=integral_Omega f$，则称其无偏。复合规则将 $[a,b]$ 等分为 $J$ 个子区间，并在每个子区间上施加同一局部规则；高维情形按坐标取张量积。]

端点、中点、梯形与 Simpson 规则构成一维复合求积的基本族，其误差可由 Peano 核、Euler–Maclaurin 展开或广义 Rolle 余项统一分析。

#theorem[一维复合求积的误差][设 $h=(b-a)/J$。复合左右端点规则之差为 $h(f(b)-f(a))$，二者平均即梯形规则，且中点规则满足 $M_L=2T_{2L}-T_L$。若 $f$ 分段 $C^2$ 且 Lipschitz，则复合梯形误差为 $O(h^2)$，折点函数 $|t-1/2|$ 使 $1/4$ 常数达到最优；端点规则在 $C^1$ 下为 $O(h)$，加入一阶 Euler–Maclaurin 边界项后，一阶修正的余项为 $O(h^2)$。中点规则的全阶 Euler–Maclaurin 展开由偶 Bernoulli 多项式给出，系数满足 $|B_{2r}(x)/(2r)!| <= 1/(12(2 pi)^{2r-2})$；当奇数阶端点导数相同时，相应边界项全部消失。Simpson $1/3$ 规则对三次多项式精确，对 $C^4$ 函数的误差为 $O(h^4)$，而 $x^4$ 使 $1/2880$ 的尖锐常数饱和；$3/8$ 规则同样三次精确。Taylor 展开的中点规则 $E_{L,K}$ 对 $2K+1$ 次多项式精确，误差由 $2K+2$ 阶导数控制，并在 $x^{2K+2}$ 上达到尖锐性。闭 Newton–Cotes 的权由节点排除多项式的积分唯一确定，$Q$ 阶规则对 $Q$ 次多项式精确；偶数阶的 Steffensen 误差核在 $(0,Q)$ 上严格为正。误差估计还依赖广义 Rolle 重数约化与两点 Hermite 插值的余项公式。]

上述规则可直接张量化，从而得到矩形盒上的复合中点求积，并对复值被积函数保持相应误差估计。

#theorem[随机求积的无偏性与方差][设 $0<|Omega|<infinity$。普通 $N$ 点 Monte Carlo 估计
$ Q_{"MC"}(Omega,x,f)=frac(abs(Omega),N) sum_(k=1)^N f(x_k) $
在 $f in L^1(Omega)$ 时无偏，在 $f in L^2(Omega)$ 时方差为
$ frac(abs(Omega)^2,N) lr( frac(1,abs(Omega)) integral_Omega f^2 dif x - lr( frac(1,abs(Omega)) integral_Omega f dif x )^2 ). $
重要抽样以 $f(x_k)/rho(x_k)$ 替代 $f(x_k)$；当 $integral_Omega rho=1$ 时同样无偏，且取比例密度 $rho^star=f/integral_Omega f$ 达到零方差。分层估计 $sum_k |E_k|f(x_k)$ 对可测分割无偏，其方差为各层方差之和，并在分片常数函数上给出确定性的精确零方差。除这些平均意义结论外，普通 Monte Carlo 不可能对连续函数给出统一的逐点误差界；例如在 $(0,1)$ 上 $f(x)=x$ 的方差为 $1/(12N)$，在 $(0,2)$ 上为 $4/(3N)$。]

#theorem[解析与样条求积的收敛性][设 $F$ 为 $2 pi$ 周期函数，在水平带 $|upright{Im}\,z|<a$ 内全纯，且在闭带上有界 $M$，则 $N$ 点周期梯形公式满足指数误差界，指数衰减率由 $a$ 决定，且常数 $4 pi$ 最优；若去掉全纯性或周期性，均存在违反该界的反例。对水平带内双指数衰减的解析函数，无限 sinc 求积 $k sum_{l in bb(Z)}f(l k)$ 的混叠误差与截断 Lund–Bowers 误差均随步长和截断指数衰减；Balakrishnan 核在对数变量替换下精确表示 $lambda^{-s}$（$0<s<1$），平衡选择步长与截断数后得到显式指数误差界及关于 $lambda$ 的一致稳定性，而取消步长上界会导致发散。另一方面，均匀开节点 B 样条的对称带限拟插值具有 $O(p)$ 带宽和 $p$ 次多项式再现，其 $C^{p+1}$ 误差为 $O(h^{p+1})$；当 $p$ 为偶数时，相应求积提升为 $O(h^{p+2})$ 的超收敛，并精确积分次数不超过 $p+1$ 的多项式。]

#theorem[高斯型与单纯形求积][$n$ 点 Gauss–Hermite 规则对权 $e^{-x^2}$ 精确到 $2n-1$ 次，其 Christoffel 权重全为正，误差由 $2n$ 阶导数与节点多项式给出；经平移与缩放后可用于权 $e^{-a x^2+kappa x+gamma}$。Gauss–Jacobi 规则在 $[0,1]$ 上对权 $(1-s)^k$ 精确到 $2m-1$ 次。Stroud 锥积规则把这一精确性推广到参考三角形与四面体：每个坐标取 $m$ 个 Gauss–Jacobi 节点时，规则对总次数小于 $2m$ 的多项式精确；在三棱柱上则得到各向异性的精确次数条件。左端点 Gauss–Radau 规则的 $M+1$ 个节点与正权满足 $2M$ 次精确性，但不精确到 $2M+1$ 次。二维乘积 Gauss–Laguerre 规则在适当的有界性条件下收敛于相应二重积分；平面三角形上的 $S_3$ 对称轨道规则中，三点 Hammer–Stroud 规则二次精确但不三次精确。]

#theorem[格点求积的临界误差][若 $F$ 是 $bb(R)^d$ 上的 $1$ 周期 $C^m$ 函数且 $d <= m$，则对任意 $x$ 有
$ abs(F(x)-integral_([0,1]^d) F) <= (2^d-1) integral_([0,1]^d) norm(D^m F). $
另一方面，临界索伯列夫嵌入 $W^{d,1}(bb(R)^d) arrow.r.hook C_0(bb(R)^d)$ 给出连续代表元，并使平移格点迹在 $bb(Z)^d$ 上为 $ell^1$；对 $u in W^{m,1}(bb(R)^d)$（$d <= m$），以步长 $epsilon$ 的格点求积具有 $O(epsilon^m)$ 的一致误差界。该阶数在 $m=0<d$ 时不能再改进：集中于原点的光滑小凸包使积分趋于零，而格点和保持为正。]
