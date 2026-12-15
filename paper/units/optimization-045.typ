== 一阶优化中的球面平滑、加权投影与零链

设 $H$ 为实希尔伯特空间。对 $L >= 0$，若 $f : H -> bb(R)$ 处处 Fréchet 可微且
$ norm(nabla f(x)-nabla f(y)) <= L norm(x-y), quad x,y in H, $
则称 $f$ 为 $L$-梯度光滑。对 $mu != 0$ 与方向 $u$，定义对称两点差分
$ D_mu f(x;u) = frac(f(x+mu u)-f(x-mu u), 2mu), $
并令
$ f_mu(x) = integral_(B_1) f(x+mu v) dif v $
为球面平滑，其中积分关于单位闭球上的均匀概率测度，且 $mu=0$ 时 $f_0=f$。

#theorem[球面平滑的偏差与矩][
若 $f$ 为 $L$-梯度光滑，则 $f$ 满足二次 Taylor 界
$ abs(lr((f(y)-f(x)-chevron.l nabla f(x), y-x chevron.r))) <= frac(L,2) norm(y-x)^2, $
以及下降引理
$ f(y) <= f(x)+chevron.l nabla f(x), y-x chevron.r + frac(L,2) norm(y-x)^2. $
若 $f_* <= f$ 处处成立，则 $norm(nabla f(x))^2 <= 2L(f(x)-f_*)$。对 $mu >= 0$，$f_mu$ 仍为 $L$-梯度光滑，且
$ abs(lr((f_mu(x)-f(x)))) <= frac(L,2) mu^2, quad norm(nabla f_mu(x)-nabla f(x)) <= L mu. $
两点差分满足
$ abs(lr((D_mu f(x;u)-chevron.l nabla f(x), u chevron.r))) <= frac(L,2) abs(mu) norm(u)^2. $
在 $d$ 维空间，球面测度有各向同性二阶矩
$ integral_(S^(d-1)) lr((chevron.l z,u chevron.r))^2 dif u = frac(norm(z)^2,d), $
且单点球面梯度恒等式将 $nabla f_mu(x)$ 表为球面上 $f(x+mu u)$ 的加权方向平均。
]
#proof[
二次 Taylor 界由沿线段积分一阶余项得到，下降引理随之而来；在极小点比较即得自界梯度不等式。对 $f_mu$ 在积分号下求导并利用单位球上的散度定理，得到单点球面梯度恒等式与偏差估计；各向同性二阶矩由旋转不变性推出。两点差分的估计由 $f(x+mu v)$ 在 $v$ 与 $-v$ 处相加后一次项相消得到。
]

在欧氏空间 $bb(R)^d$ 上，对称矩阵 $A$ 给出加权内积 $chevron.l x,y chevron.r_A = chevron.l x, A y chevron.r$ 与加权平方范数 $norm(x)_A^2 = chevron.l x,A x chevron.r$。当 $A$ 正定且 $C$ 非空闭凸时，记 $Pi_C^A(u)$ 为函数 $x -> norm(u-x)_A^2$ 在 $C$ 上的唯一极小点；半正定情形以 Tikhonov 极限
$ Pi_C^A(u) = lim_(n -> infinity) Pi_C^(A+(n+1)^(-1) I)(u) $
规定。在 $H$ 中，对 $u in H$ 与 $alpha,xi in bb(R)$，令
$ cal(H)_(u,alpha) = lr(\{ x in H | lr((chevron.l u,x chevron.r)) = alpha \}), quad cal(S)_(u,alpha,xi) = lr(\{ x in H | abs(lr((chevron.l u,x chevron.r - alpha))) <= xi \}). $
前者称为超平面，后者称为闭条纹；记 $Pi_S$ 为到 $cal(S)_(u,alpha,xi)$ 的度量投影。有限条纹交取相应投影，非负象限上的投影为逐坐标取正部。

#theorem[投影的变分刻画][
正定情形下，$w=Pi_C^A(u)$ 当且仅当 $w in C$ 且
$ chevron.l u-w, y-w chevron.r_A <= 0, quad y in C, $
并且满足加权 Pythagoras 不等式
$ norm(Pi_C^A(u)-y)_A^2 + norm(u-Pi_C^A(u))_A^2 <= norm(u-y)_A^2. $
对 $y in C$，预条件步 $x^+ = Pi_C^A(x-alpha A^(-1) g)$ 满足相应的一步内积估计。半正定情形由上述极限给出，保持固定可行点与加权极小性。当 $u != 0$ 且 $xi >= 0$ 时，条纹投影满足同样的变分不等式与 Pythagoras 不等式；其中 $t^+$ 表示 $t$ 的正部，并有闭式公式
$ Pi_S(x) = x - frac(lr((chevron.l u,x chevron.r - alpha - xi))^+ - lr((alpha - xi - chevron.l u,x chevron.r))^+, norm(u)^2) u, $
以及
$ norm(Pi_S(x)-x) = frac(lr((abs(lr((chevron.l u,x chevron.r - alpha))) - xi))^+, norm(u)). $
有限条纹交的投影仍满足该不等式；若交非空，则投影差属于各条纹法向量张成的有限维子空间。非负象限投影与逐坐标正部一致。
]
#proof[
通过 $A$ 的对称平方根将加权几何化为标准欧氏几何，变分不等式与 Pythagoras 不等式随即成立；令正则化参数趋于零，由唯一性与连续性得到半正定情形。条纹投影沿法向量作一维截断，即得正部公式与距离公式；有限交的法锥包含于法向量张成的子空间，故投影差落在该子空间内。
]

对 $x in bb(R)^T$ 与 $alpha >= 0$，令坐标进度 $op("prog")_alpha(x)$ 为最大下标 $i$ 使 $abs(x_i) > alpha$，无此坐标时取 $0$。若映射 $G$ 满足
$ op("prog")_0(G x) <= op("prog")_0(x)+1, $
则称其为零链；随机情形按给定测度以概率 $p$ 满足同样条件时称为概率 $p$ 零链。取
$ Psi(t) = cases(0 & t <= 1/2, exp(1-(2t-1)^(-2)) & t > 1/2), quad Phi'(t)=exp((1-t^2)/2), $
并定义非凸链目标
$ F_T(x) = sum_(i=1)^T lr((Psi(-x_(i-1)) Phi(-x_i) - Psi(x_(i-1)) Phi(x_i))), quad x_0=1. $
其初值间隙为 $12$，梯度 Lipschitz 常数为 $152$，坐标梯度上界为 $23$。取 $[1/4,1/2]$ 上的积分凸起光滑截断 $Gamma$，其一阶导数介于 $0$ 与 $6$ 之间，二阶导数绝对值不超过 $128$。令
$ S_i(x) = sqrt(sum_(j >= i) Gamma(abs(x_j))^2), quad Theta_i(x)=Gamma(1-S_i(x)), $
并令 $h_T(x)$ 的第 $i$ 个坐标为 $nabla_i F_T(x) Theta_i(x)$。对 Bernoulli 变量 $z$（参数 $p$），令
$ g_T(x,z) = nabla F_T(x) + (z/p - 1) h_T(x), quad 0 < p <= 1. $
又记 $kappa_d$ 为单位球面上单个坐标的绝对一阶矩，并定义比较预言机
$ C_delta(x,u) = frac(d, delta) op("sgn")(f_1(x+delta u)-f_2(x)) u. $

#theorem[零链困难实例与比较预言机][
$F_T$ 具有显式梯度与 Hessian 行表示，并满足确定性与概率零链条件。上述截断可取为积分凸起截断，其平滑估计 $g_T$ 对每个 $x$ 平方可积，并在 $p>0$ 时是概率 $p$ 零链，具有方差常数 $23$ 与均方光滑常数 $328$。对各维数，$kappa_d <= 1$，且当 $d>0$ 时
$ frac(1,d) <= kappa_d <= 1, quad integral_(S^(d-1)) abs(lr((chevron.l z,u chevron.r))) dif u = kappa_d norm(z). $
当 $u$ 在单位球面上时，$norm(C_delta(x,u)) = frac(d, abs(delta))$；若 $f_1$ 为 $L$-梯度光滑，则 $C_delta$ 与 $nabla f_1$ 的内积期望有由 $L$、$delta$ 及梯度失配控制的下界，从而给出沿随机方向的期望下降对齐。此外，一致 Hessian 有界时，期望的梯度与函数值积分可交换。
]
#proof[
链环函数在 $1/2$ 两侧光滑拼接，其导数界给出梯度 Lipschitz 与坐标梯度估计；截断门只在越过当前坐标进度时激活，故一次迭代至多推进一个坐标。Bernoulli 因子的均值为零，直接展开二阶矩即得方差与均方光滑常数。比较预言机的符号项投射到随机单位方向；由旋转不变性，线性观测量的绝对一阶矩只依赖 $kappa_d$，再结合梯度 Lipschitz 估计即得期望下降对齐。一致 Hessian 界下的积分交换由控制收敛与梯度期望的可测性得到。
]
