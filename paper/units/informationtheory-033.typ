== 得分匹配、Fokker–Planck 方程与 Fisher 信息

设 $E$ 为有限维实内积空间，$mu$ 为 $E$ 上的测度。先固定两类基本对象。

#definition[向量散度与密度得分][对可微向量场 $v : E -> E$，定义其散度为 $nabla dot v (x) = op("tr")(D v(x))$；等价地，在任一标准正交基 $(b_i)$ 下有 $nabla dot v (x) = sum_i chevron.l b_i, D v(x) b_i chevron.r$，并且它满足乘积法则 $nabla dot (p v) = p nabla dot v + chevron.l nabla p, v chevron.r$。对正函数 $p : E -> bb(R)$，定义其密度得分为 $nabla log p(x) = p(x)^(-1) nabla p(x)$。]

散度与梯度的这种坐标无关表述，使下述分部积分无需任何紧支撑假设。

#theorem[全空间分部积分][设 $p : E -> bb(R)$ 与 $s : E -> E$ 均为 $C^1$，且 $p s$、$p (nabla dot s)$ 与 $norm(nabla p) norm(s)$ 皆可积，则
$ integral_E p(x) (nabla dot s)(x) dif x = - integral_E chevron.l nabla p(x), s(x) chevron.r dif x $.]

#proof[用径向光滑截断把积分限制在球内并作分部积分，再由控制收敛令半径趋于无穷。一维情形的关键事实是：若 $g$ 与 $g'$ 皆可积，则 $g(t) -> 0$（$t -> plus.minus infinity$）且 $integral bb(R) g' = 0$。]

#theorem[得分匹配目标的等价][设 $dif mu = p dif x$，$p > 0$ 且 $C^1$，$s$ 为 $C^1$ 并满足相应可积性。记显式目标 $cal(L)_"oracle"(s) = integral norm(s(x) - nabla log p(x))^2 dif mu$，隐式目标 $cal(L)_"imp"(s) = integral lr(( 1/2 norm(s(x))^2 + nabla dot s(x) )) dif mu$。则
$ cal(L)_"imp"(s) = 1/2 cal(L)_"oracle"(s) - 1/2 integral norm(nabla log p)^2 dif mu $，
且显式目标非负，它为零当且仅当 $s = nabla log p$ 几乎处处成立。]

#proof[把平方展开并对 $p nabla log p = nabla p$ 应用全空间分部积分，即可把含 $chevron.l nabla log p, s chevron.r$ 的交叉项改写为 $-integral p nabla dot s$。]

这一等价还有两个常用变体。其一是切片形式：对任何具有有限二阶矩的各向同性测度 $rho$，有
$ integral integral lr(( 1/2 chevron.l v, s(x) chevron.r^2 + chevron.l v, D s(x)(v) chevron.r )) dif rho(v) dif mu(x) = cal(L)_"imp"(s) $，
这是 Hutchinson 迹恒等式 $integral chevron.l v, T v chevron.r dif rho(v) = op("tr")(T)$ 的直接推论。其二是条件（去噪）形式：给定先验 $p_0$ 与正转移核 $k$，记边缘密度 $p(x) = integral p_0(x_0) k(x_0, x) dif nu_0(x_0)$，则
$ integral integral p_0(x_0) k(x_0, x) norm(s(x) - nabla_x log k(x_0, x))^2 dif mu(x) dif nu_0(x_0) $
与显式目标只差一个与 $s$ 无关的常数。三种目标都可以按时间加权在 $[0, T]$ 上积分，等价性逐点成立，故积分后仍然成立。

下面转向随时间演化的情形。设漂移 $f(x, t) in E$，扩散 $G(x, t) : E -> E$ 为连续线性算子。算子值场的行散度由
$ chevron.l op("div") M(x), v chevron.r = nabla dot (y arrow.r.bar M(y)^* v)(x) $
刻画。定义漂移修正场 $A(x, t) = f(x, t) - 1/2 op("div")(y arrow.r.bar G(y, t) G(y, t)^*)(x)$，概率流速度 $tilde(f)(x, t) = A(x, t) - 1/2 G(x, t) G(x, t)^* s(x, t)$，以及对数似然算子 $cal(L)(A, G, s) = -(nabla dot tilde(f) + chevron.l s, tilde(f) chevron.r)$。

#theorem[Fokker–Planck 方程的等价形式][设 $p(dot, t) > 0$ 关于空间变量为 $C^2$，$G$ 与 $f$ 满足相应的光滑性。则 $p$ 满足 Fokker–Planck 方程
$ partial_t p = -nabla dot (p f) + 1/2 nabla dot lr(( op("div")(p G G^*) )) $
当且仅当 $q = log p$ 满足对数似然方程 $partial_t q = cal(L)(A, G, nabla q)$；此时得分 $s = nabla q$ 还满足得分方程 $partial_t s = nabla_x cal(L)(A, G, s)$。]

#proof[前两个方向由散度的乘积法则与 $nabla dot nabla u = Delta u$ 相互推出；得分方程则由对 $q$ 的方程取空间梯度，并利用 Schwarz 对称性交换混合偏导而得。欧氏坐标下的矩阵形式由标准正交基展开直接给出。]

例如从 $cal(N)(0, I_2)$ 出发的二维各向同性布朗运动，其热核
$ p(x, t) = (2 pi (1 + t))^(-1) exp(-norm(x)^2 / (2 (1 + t))) $
对一切 $t > -1$ 同时满足上述三个方程，而符号取反的 $s(x, t) = (1 + t)^(-1) x$ 在原点处破坏它们。

#definition[平方 Hellinger 距离与参数得分][对测度 $P$、$Q$，定义 $H^2(P, Q) = 1/2 integral lr(( sqrt(frac(d P, dif (P + Q))) - sqrt(frac(d Q, dif (P + Q))) ))^2 dif(P + Q)$。对参数族 $P_theta$，称 $u in L^2(P_theta)$ 为 $theta$ 处的参数得分，若
$ h^(-2) integral lr(( frac(d P_(theta + h), dif P_theta) - 1 - h u ))^2 dif P_theta -> 0 $（$h -> 0$）。]

平方 Hellinger 距离与支配测度的选取无关，对概率测度不超过 $1$，对有限测度为零当且仅当两测度相等；正交点质量表明上界 $1$ 是可达的。参数得分若存在则在 $L^2(P_theta)$ 中唯一，且在 $P_theta$ 下均值为零。

#theorem[Fisher 信息的性质与张量化][定义 $I_P(theta) = norm(u)^2$（若 $theta$ 处存在参数得分 $u$），否则令其为 $infinity$。则 $I_P(theta) = "Var"_(P_theta)(u)$，且
$ lim_(h -> 0) h^(-2) H^2(P_theta, P_(theta + h)) = 1/8 I_P(theta) $。
在光滑重参数化下有 $I_(P compose phi)(eta) = phi'(eta)^2 I_P(phi(eta))$；对乘积模型有 $I_(P times.o Q)(theta) = I_P(theta) + I_Q(theta)$ 与 $I_(P^(times.o.big iota))(theta) = abs(iota) I_P(theta)$。]

#proof[前两式由平方展开与二次均值展开得到；曲率恒等式是把 Hellinger 距离的平方按 $h$ 展开到二阶。乘积情形则利用得分的可加性与坐标分解。]

最后看具体的参数族。贝努利族 $theta delta_1 + (1 - theta) delta_0$ 在 $theta in (0, 1)$ 处的得分为 $u(1) = theta^(-1)$、$u(0) = -(1 - theta)^(-1)$，其 Fisher 信息为 $1/(theta(1 - theta))$。一维正态曲线 $cal(N)(mu(t), v)$ 的信息为 $mu'(theta)^2 / v$，各向同性多元正态曲线 $cal(N)(mu(t), v I)$ 的信息为 $norm(mu')^2 / v$。对协方差为 $sigma^2 I$ 的真圆对称复高斯均值曲线，其得分为 $z arrow.r.bar 2/sigma^2 sum_i "Re"(overline(mu'_i) (z_i - mu_i))$，Slepian–Bangs 公式给出
$ I(theta) = 2/sigma^2 sum_i norm(mu'_i)^2 $，
于是任一灵敏度为 $g'(theta)$ 的无偏估计量的方差至少为 $g'(theta)^2 / I(theta)$，而沿切向 $mu'$ 的线性估计量恰好达到该界。零噪声的退化情形则不具有二次均值可微性，其 Fisher 信息为 $infinity$。两个非退化一维正态之间的平方 Hellinger 距离有显式闭式；特别地，$cal(N)(mu, 1)$ 到 $cal(N)(mu, v)$ 与到 $cal(N)(mu, v^(-1))$ 的距离相等。
