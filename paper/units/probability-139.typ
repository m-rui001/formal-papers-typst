== 随机矩阵的软边普适性与局部半圆律

设 $psi_n$ 为 $bb(R)$ 上标准正交的 Hermite 函数，即概率论 Hermite 多项式 $H_n$ 乘以 $e^(-x^2/2)$ 后归一化。GUE 的 $N$ 阶关联核由它们张成，而谱边缘 $sqrt(2N)$ 附近的缩放极限是 Airy 核。

#definition[Hermite 核、软边坐标与 Airy 核][
对 $N>=1$，Hermite 关联核为
$ K_N(x,y)=sum_(n<N) psi_n(x)psi_n(y) $。
软边坐标取 $x_N(u)=sqrt(2N)+u/(sqrt(2)N^(1/6))$，边缘缩放核为
$ tilde(K)_N(u,v)=(sqrt(2)N^(1/6))^(-1) K_N(x_N(u),x_N(v)) $。
Airy 核定义为
$ K_"Ai"(u,v)=integral_0^infinity "Ai"(u+w)"Ai"(v+w) dif w $，
其中 $"Ai"$ 为 Airy 函数。
]

当 $x!=y$ 时，Christoffel–Darboux 公式给出
$ K_N(x,y)=sqrt(N/2)(psi_N(x)psi_(N-1)(y)-psi_(N-1)(x)psi_N(y))/(x-y) $；
对角线上则有无导数恒等式
$ K_N(x,x)=N psi_(N-1)(x)^2-sqrt(N(N-1))psi_N(x)psi_(N-2)(x) $。
因此边缘极限归结为 $psi_N$、$psi_(N-1)$ 及其导数在 $x_N(u)$ 处的渐近。

#lemma[移位围道表示与一致指数尾部界][
概率论 Hermite 多项式满足
$ H_n(u)e^(-u^2/2)=(2pi)^(-1/2)op("Re")integral_(-infinity)^infinity(-i y)^n e^(-y^2/2+i u y) dif y $。
把积分路径平移到高度 $sigma$ 后，$psi_n$ 与 $psi_n'$ 仍可表示为以
$(sigma-i t)^n exp(-(t+i sigma)^2/2+i x(t+i sigma))$
为被积函数的水平围道积分，且积分值与 $sigma$ 无关。
对任意 $s_0 in bb(R)$，存在常数 $C>0$，使对一切 $n>=1$ 与 $s>=s_0$，
$ abs(n^(1/12)psi_n(x_n(s)))<=C e^(-s) $；
导数与移位指标的变体满足同型的界。
]

#theorem[软边 Airy 极限与体区渐近][
对每个 $u,v in bb(R)$，
$ lim_(N->infinity) tilde(K)_N(u,v)=K_"Ai"(u,v) $。
在体区 $x=sqrt(2N)cos theta$、$theta$ 属于 $[delta,pi-delta]$（$0<delta<pi/2$）上，对固定 $k$ 有一致的 Plancherel–Rotach 渐近：$psi_(N-k)(sqrt(2N)cos theta)$ 等于由相位
$ Phi_N(theta)=(N/2)sin(2theta)-(N+1/2)theta+pi/4 $
给出的振荡主项，误差为 $O(N^(-5/4))$。
以反对称原函数
$ (epsilon f)(x)=frac(1,2)(integral_(-infinity)^x f-integral_x^infinity f) $
构造的 GOE 核有相应的结论。
]
#proof[
Christoffel–Darboux 公式把核化为相邻 Hermite 函数的组合。鞍点模估计
$ norm(sigma-i t)^n e^(-t^2/2)<=sigma^n exp(-(sigma^2-n)t^2/(2sigma^2)) $
使围道可以移到最速下降线上，于是一致尾部界允许把积分限制在鞍点邻域并逐项取极限；体区渐近由同一围道的展开得到。
]

对 $t in (0,1/8]$ 与谱数据 $a=(a_1,dots,a_N)$，记 $J_N^t(a;x,y)$ 为 $A+sqrt(t) op("GUE")(N)$ 的 Johansson–Brézin–Hikami 核。取 Joukowsky 椭圆 $z(theta)=A_t cos theta+i B_t sin theta$，其中 $A_t=alpha+(1-t)/alpha$，则 $J_N^t$ 可写成沿该椭圆与一条竖直线 $w=c_w+i y$ 的双重围道积分。作软边缩放 $x=2+N^(-2/3)u$ 并以规范因子作对角共轭，得到边缘缩放核 $tilde(J)_N^t(a;u,v)$；这一变换使每个 $k$ 维 Fredholm 行列式积分保持不变。

#theorem[变形 GUE 的软边普适性][
设 $t in (0,1/8]$，$s in bb(R)$。存在与 $N$、$a$、$u$、$v$ 无关的常数 $B(t,s)$，使对 $u,v>=s$ 有
$ abs(tilde(J)_N^t(a;u,v))<=B(t,s)e^(-(u+v)/2) $。
若经验 Cauchy 变换在椭圆外紧集上一致收敛，并在三个实点 $(2-t)+j N^(-1/4)$（$j=0,1,2$）处以 $N^(2/3)$ 尺度收敛，则逐点有
$ lim_(N->infinity) tilde(J)_N^t(a;u,v)=K_"Ai"(u,v) $，
且相应的 Fredholm 行列式收敛。
]
#proof[
沿任意 $C^1$ 曲线 $gamma$ 有路径积分分解
$ product_m (gamma(u_1)-a_m)/(gamma(u_0)-a_m)=exp(N integral_(u_0)^(u_1) m_N(gamma(u))gamma'(u) dif u) $。
缩放半圆律的 Cauchy 变换在 Joukowsky 椭圆上取闭式 $m_t(z)=(alpha e^(i theta))^(-1)$，故最速下降相位估计给出统一的指数尾部；再用三点有限差分恢复导数、Cauchy 留数公式与可通过有限 $epsilon$-网检验的确定性 Fredholm 逼近，即得结论。
]

局部半圆律所需的确定性工具包括：删去指标集 $T$ 的主子矩阵及其零填充预解式 $G^(T)(z)$、Schur 补与秩一更新展开、各向同性 Ward 恒等式，以及独立中心化变量的高阶矩大偏差不等式；后者给出线性型、非对角二次型与双线性型的 $2p$ 阶矩界，并由一致偶数阶矩界推出随机支配。

#theorem[最优各向同性局部半圆律][
设 $(H_N)$ 为渐近广义 Wigner 矩阵序列，$G(z)=(H_N-z)^(-1)$，$m_"sc"$ 为标准半圆律的 Stieltjes 变换。存在 $tau>0$，使在局部谱域
$ cal(D)_N(tau)=lr(\{z in bb(C) | abs(op("Re") z)<=N,\ N^(-1+tau)<=op("Im") z<=tau^(-1)\}) $
上，对单位向量 $v,w$ 一致地有
$ abs(lr(chevron.l v,G(z)w chevron.r)-lr(chevron.l v,w chevron.r)m_"sc"(z)) prec Psi_N(z) $，
其中
$ Psi_N(z)=sqrt((op("Im")m_"sc"(z))/(N op("Im")z))+(N op("Im")z)^(-1) $。
取 $v,w$ 为标准基向量即得逐元素局部半圆律；同时得到平均迹局部律、体区与边缘的最优特征值刚性，以及特征向量的完全离域。
]
#proof[
先由多子式稳定性把对角 Schur 方程化归为广义 Wigner 自洽方程，并在网格上作迭代自举：每一步把亏损指数减半，最后用一次最优步长得到 $N^(-1)$ 尺度的界。各向同性部分由 $2p$ 阶矩自洽递推、线性大偏差界与好事件转移逐级提升。
]

在最优刚性下，经验谱分布与半圆律的 Kolmogorov–Smirnov 距离满足
$ op("sup")_x abs(F_(H_N)(x)-F_"sc"(x)) prec N^(-1) $，
其证明基于 Stieltjes 变换的矩形反演与对全部特征值的并界。特别地，GUE 与对称 Rademacher Wigner 矩阵都满足上述结论。

#remark[Stieltjes 变换的 Helffer–Sjöstrand 表示][
对 $bb(R)$ 上任意有限测度 $mu$，取在 $[-7/2,E]$ 上等于 $1$、在 $(-4,E+eta)$ 之外为零的分段五次 $C^2$ 光滑化示性函数，以及在 $[0,1/2]$ 上等于 $1$、在 $1$ 处为零的 $C^1$ 竖直截断函数，可得四项 Helffer–Sjöstrand 表示：光滑测试函数关于 $mu$ 的积分由 $m_mu$ 的实部、虚部及相应导数与截断的组合给出。特别地，$y mapsto y op("Im")m_mu(x+i y)$ 在 $y>0$ 上单调。
]

复 GUE 的特征值与 Dumitriu–Edelman 实对称三对角矩阵的特征值同分布（对角元为独立标准正态，次对角元为独立的 $chi$ 型分布），因此 $beta=2$ 的高斯系综可由实随机变量实现。另一方面，酉不变热半群在对角矩阵上的作用满足 Vandermonde 热方程，其径向 Laplace 算子的计算可由特征多项式的 $2 times 2$ 对角化完成。
