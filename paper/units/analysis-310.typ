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
