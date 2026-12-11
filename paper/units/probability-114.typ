== 矩变换、累积量与球面 Khinchin 型不等式

设 $mu$ 为 $bb(R)$ 上的概率测度。若 $log(1+abs(x))$ 关于 $mu$ 可积，则称 $mu$ 具有有限对数矩；这等价于 $log(1+x^2)$ 的可积性，并对仿射变换与对称截断封闭。对 $c>0$，记 $cal(M)_c mu$ 为以 $c mu$ 为基测度的 Dirichlet 过程的均值所服从的分布；它是概率测度，对仿射变换等变，固定点质量，并保持支撑的上端点。

#definition[广义 Stieltjes 变换与对数势][设 $tau$ 为 $bb(R)$ 上的测度，$c in bb(R)$，$z$ 取在上半平面。定义
$ S_c(tau)(z) = integral_(-infinity)^infinity (z-x)^(-c) dif tau(x), quad U_mu(z) = integral_(-infinity)^infinity log(z-x) dif mu(x). $]

两者都在上半平面全纯，可在积分号下求导。概率测度弱收敛时，$S_c$ 局部一致收敛，且 $(i y)^c S_c(tau)(i y) -> 1$（$y -> infinity$）。Geronimo–Hill 连续性定理说：若一列概率测度的广义 Stieltjes 变换局部一致收敛，且极限的对数导数可写成 $-c integral (z-x)^(-1) dif rho(x)$，则该列弱收敛；此时 $integral log(1+x^2) dif rho(x)$ 由对数导数唯一确定并有上界。

#theorem[Markov–Krein 关系][设 $c>0$，$mu$ 为具有有限对数矩的概率测度。则对上半平面中的 $z$，
$ S_c(cal(M)_c mu)(z) = exp(-c U_mu(z)), $
且左端不取零。]

有限 Borel 测度由任一正阶广义 Stieltjes 变换在上半平面的取值唯一确定，由此得到 $cal(M)_c$ 的单射性。反过来，若概率测度 $eta$ 的 $c$ 阶变换不为零，且其对数导数等于 $-c integral (z-x)^(-1) dif mu(x)$，则 $eta = cal(M)_c mu$。当 $mu$ 集中在 $[0,1]$ 上时，相应恒等式在去掉割线的复平面上成立；对称的两点分布不是 $cal(M)_1$ 的不动点。

设指标集 $iota$ 的基数为 $N$。总次数不超过 $m$ 的多重指标集的基数为 $binom(N+m, m)$；再限制非零坐标不超过 $S$ 个的维数分解情形，基数为 $sum_(s=0)^S binom(N, s) binom(m, s)$。按分级字典序可给出这些集合的规范枚举，相应单项式张成的子空间随次数增大而穷尽整个多项式环。

设 $(X_i)_(i in iota)$ 是概率空间上的实随机变量族。联合累积量由矩按集合分拆的反演定义，在几乎处处相等与测度推进下不变；它对每个坐标齐次且可加，各阶矩有限时完全多重线性，并对 2 阶以上的平移半不变。分离出含指定指标的块即得矩与对角累积量的递推；指数矩存在的邻域内，组合定义与由生成函数求导得到的累积量一致。

#theorem[累积量刻画高斯性][若实随机变量的各阶多项式矩都有限，且 3 阶以上的对角累积量全为零，则它服从高斯分布；反之亦然。对有限随机变量族与随机过程，同样的结论以联合累积量表述。]

高斯过程的三阶以上联合累积量恒为零，反方向借助高斯律的矩确定性证明。Banach 空间值随机变量若被分离点的连续线性泛函族映成高斯过程，则它本身是高斯随机元并具有各阶有限矩。Rademacher 分布的四阶累积量为 $-2$。

实随机变量的平方变异系数为 $"Var"(X) / (bb(E) X)^2$，它非负且对非零数乘不变。

#theorem[Bhatia–Davis 方差界][若概率空间上的随机变量几乎处处满足 $m <= X <= M$，则
$ "Var"(X) <= (M - bb(E) X)(bb(E) X - m), $
取等当且仅当 $X$ 几乎处处只取 $m, M$ 两值。]

由此得到 Popoviciu 界 $"Var"(X) <= (M-m)^2/4$，以及 $[0,1]$ 上的平方变异系数界 $(1-bb(E)P)/(bb(E)P)$。两点 Bernoulli 分布使这些界同时取等，而均匀分布的方差 $1/12$ 严格小于上界。

设 $E$ 为 $d$ 维实内积空间，$mu_(S(E))$ 为单位球面上的均匀测度。坐标边缘分布的密度为 $frac(Gamma(d/2), sqrt(pi) Gamma((d-1)/2)) (1-x^2)^((d-3)/2)$，故线性观测量均值为零，开半球质量为 $1/2$。分部积分把维数提升 2：若 $f in C^1([-1,1])$，则
$ integral_(S(E)) f(lr(chevron.l e, u chevron.r)) lr(chevron.l e, u chevron.r) dif mu_(S(E))(u) = 1/d integral_(S(E')) f'(lr(chevron.l e', w chevron.r)) dif mu_(S(E'))(w). $
平面情形由零阶 Bessel 函数刻画：$J_0(u) = 1/pi integral_0^pi cos(u cos theta) dif theta$，平面球面特征函数即 $J_0(u)$，各向同性球面高斯测度 $cal(N)(0, d^(-1) I_E)$ 的特征函数为 $exp(-u^2/(2d))$。进一步有 $integral_0^infinity (1-J_0(u)^2)/u^2 dif u = 4/pi$，以及 $0<=u<=12/5$ 上的 $J_0(u) <= exp(-u^2/4)$。Haagerup–Nazarov–Podkorytov 泛函 $Phi(s) = s integral_0^infinity (1-abs(J_0(u))^(frac(1, s^2)))/u^2 dif u$ 在 $0<s<=1/sqrt(2)$ 上满足 $Phi(s) >= sqrt(pi)/2$。

#proposition[球面平移矩的凹凸性][令 $g_(v,p,delta)(t) = integral_(S(E)) (norm(v + sqrt(t) u)^2 + delta)^(p/2) dif mu_(S(E))(u)$。当 $p>=2$、$d>=2$ 时，$t mapsto g_(v,p,delta)(t)$ 在 $[0,infinity)$ 上凸；当 $1<=q<=2$、$d>=3$ 时凹。]

#proof[对 $Psi_(p,delta)(x)=(norm(x)^2+delta)^(p/2)$ 计算 Laplace 与双调和算子，再用 Gauss–Green 散度定理作径向求导；双调和算子在 $p>=2$ 时逐点非负，在 $1<=q<=2$、$d>=3$ 时非正。]

正则化矩在 $delta -> 0^+$ 时逐点收敛到精确的球面平移矩。定量版本中，当 $2<=p<=4$ 时有 $g''_(v,p,delta)(u) >= beta_(p,d) (norm(v)^2 + delta + d/(d+4) u)^((p-4)/2)$，其中 $beta_(p,d)=p(p-2)(p+d-2)(p+d-4)/(4d(d+2))$。对 $q>=0$，积分 $integral_(S(E)) norm(v + sqrt(t) u)^q dif mu_(S(E))(u)$ 不小于 $norm(v)^q$，且对 $norm(v)$ 与 $t$ 双单调。

#theorem[球面–高斯比较][设 $d>=2$，$(X_i)$ 相互独立，每个 $X_i$ 服从单位球面均匀律或各向同性球面高斯律。则对 $p>=2$，把每个求和项换成独立的各向同性球面高斯向量后，和的 $L^p$ 范数不减。]

#proof[先用维数提升的分部积分比较球面与高斯两种分布的单步情形，再由独立性逐项替换。]

对 $1<=q<=2$、$d>=3$，反向替换使 $L^q$ 范数不减，由此得到常数 $77/100$ 的普适下 Khinchin 不等式及其纯球面版本。一维时两个等权的独立均匀向量退化为 Rademacher 情形，说明维数假设必要。另一条路线是系数向量的成对平均：保持平方和不变而把两个系数向中间挪动时，径向 $p$ 阶矩在 $p>=2$、$d>=2$ 时单调，故它是系数的 Schur 凹函数；$1<=q<=2$、$d>=3$ 时则为 Schur 凸函数。
