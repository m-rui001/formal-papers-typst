== Sturm–Liouville 方程的 Prüfer 相位、结点与谱

设 $a < b$，$q in L^1([a, b])$ 为实值可积函数，$lambda in bb(R)$。我们先在 Carathéodory 意义下理解正则方程

$ -y'' + q(x) y = lambda y, quad x in [a, b]. $

#definition[Carathéodory 解][设 $q in L^1([a, b])$。称函数对 $(y, y')$ 是方程在 $[a, b]$ 上的 Carathéodory 解，若 $y$ 与 $y'$ 在 $[a, b]$ 上连续，且对一切 $x in [a, b]$ 有

$ y(x) = y(a) + integral_a^x y'(t) dif t, quad y'(x) = y'(a) + integral_a^x (q(t) - lambda) y(t) dif t. $]

这个定义对限制到子区间、在公共端点处按 $C^1$ 条件拼接以及线性组合封闭，并且关于势与谱参数的同步平移 $(q, lambda) arrow.r (q + c, lambda + c)$ 以及反射 $x arrow.r a + b - x$ 保持不变。等价地，$y$ 在 $[a, b]$ 上绝对连续，而 $y'' = (q - lambda) y$ 几乎处处成立；若 $q$ 连续，则解自动属于 $C^2([a, b])$。阶梯势的例子表明，当 $q$ 仅为可积时 $C^2$ 正则性不可指望。

初值问题在 $[a, b]$ 上存在唯一解。记 $S$ 与 $C$ 为满足 $S(a) = 0$，$S'(a) = 1$ 以及 $C(a) = 1$，$C'(a) = 0$ 的两个解。任意解可写成 $y = y(a) C + y'(a) S$，且 Green–Lagrange 恒等式给出 Wronskian 恒为 $1$。特别地，非零解的每个零点都是简单的，而 $L^1$ 型的 Grönwall 估计给出解对势、谱参数与初值的定量连续依赖。

Prüfer 相位 $theta$ 是方程

$ theta'(t) = cos^2 theta(t) + (lambda - q(t)) sin^2 theta(t), quad theta(a) = 0 $

的 Carathéodory 解，相应的振幅为 $r(x) = exp(integral_a^x (1 - lambda + q(t)) sin theta(t) cos theta(t) dif t)$，于是 $S = r sin theta$。相位在每个使 $theta = k pi$ 的点处以方向导数 $1$ 横截穿过，故 $S$ 的零点恰为相位取 $k pi$ 之点，内零点只有有限多个；若 $theta(b) = m pi$，则内部零点恰有 $m - 1$ 个。

#lemma[Sturm–Prüfer 比较][若 $q_2 <= q_1$ 几乎处处成立且 $lambda_1 <= lambda_2$，则对一切 $x in [a, b]$ 有

$ theta(x; q_1, lambda_1) <= theta(x; q_2, lambda_2). $

若 $lambda_1 < lambda_2$，则对 $x in (a, b]$ 严格不等。]

#proof[相位方程的右端关于 $q$ 单调递减、关于 $lambda$ 单调递增，对相应的 Volterra 积分方程作 Grönwall 比较即得非严格不等式；严格性由相位在 $(a, b]$ 上的严格正性推出。]

终端相位还满足高能估计：当 $lambda > 0$ 时，

$ sqrt(lambda) (b - a) - frac(integral_a^b abs(q(t)) dif t, sqrt(lambda)) - pi <= theta(b; q, lambda), $

因而 $theta(b; q, lambda) -> +infinity$。

#theorem[Dirichlet 特征值与结点计数][设 $a < b$，$q in L^1([a, b])$。对每个整数 $m >= 1$，存在唯一的实数 $lambda_m = lambda_m(q; a, b)$ 使 $theta(b; q, lambda_m) = m pi$。它满足 $S(b; q, lambda_m) = 0$，且反之 $S(b; q, lambda) = 0$ 蕴含 $lambda$ 是某个 $lambda_m$。序列 $lambda_1 < lambda_2 < dots$ 严格递增，关于势单调不减，并满足平移律 $lambda_m(q + c) = lambda_m(q) + c$；对常势 $q = c$ 有 $lambda_m = c + (m pi / (b - a))^2$。归一化特征函数 $phi_m$ 在 $(a, b)$ 内恰有 $m - 1$ 个零点。]

#proof[终端相位关于 $lambda$ 连续且严格递增，并在 $lambda -> +infinity$ 时趋于无穷，由介值定理得存在唯一性。零点计数来自相位横截地穿过 $k pi$；单调性与平移律分别由比较引理与相位的平移不变性给出，其余性质由 Green–Lagrange 恒等式推出。]

更精确地，取 $phi_m$ 为 $L^2$ 归一化的 $S(dot.op; q, lambda_m)$，则 $phi_m(b) = 0$，$phi_m'(a) > 0$，且不同指标的特征函数互相正交。内部结点 $T_(i m)$ 是相位取 $i pi$ 的唯一内点，$1 <= i < m$；它们严格递增，$phi_m$ 的零点集恰为 $lr(\{ T_(1 m), dots, T_(m - 1, m) \})$，并且限制到左子区间时仍有 $lambda_i(q; a, T_(i m)) = lambda_m(q; a, b)$。结点对势的平移不变，而对常势有 $T_(i m) = a + (i / m) (b - a)$。

加权方程 $-(y')' + q y = lambda w y$ 的理论平行成立。设 $w, q in L^1([a, b])$ 且 $w$ 几乎处处有正下界，并取分离边界条件 $y(a) cos gamma + y'(a) sin gamma = 0$，$y(b) cos delta + y'(b) sin delta = 0$，其中 $gamma in (0, pi]$，$delta in [0, pi)$。

#theorem[分离边界条件的加权谱][在上述假设下，对每个 $n in bb(N)$ 存在唯一的 $lambda_n$ 使初值为 $theta(a) = pi - gamma$ 的加权 Prüfer 相位满足 $theta(b) = n pi + (pi - delta)$。相应特征函数在 $(a, b)$ 内恰有 $n$ 个零点，基态在 $(a, b)$ 上严格为正；特征值关于指标严格递增、关于势单调不减，并满足 $lambda_n(w, q + c w) = lambda_n(w, q) + c$。当 $w$ 为常数 $c_w$ 且 $(gamma, delta) = (pi, 0)$ 时，$lambda_n = lambda_(n + 1)(q) / c_w$。]

#proof[加权相位的比较定理与严格谱单调性给出存在唯一性；由相位横截穿过 $k pi$ 得到结点计数，由 Green–Lagrange 恒等式得到按权 $L^2$ 归一化的特征函数系的正交性。]

对第 $m$ 个 Dirichlet 模态与 $1 <= i < m$，令

$ a_(i m) = integral_(T_(i m))^b lr(( frac(phi_m(x), phi_m'(T_(i m))) ))^2 dif x, quad b_(i m) = integral_a^(T_(i m)) lr(( frac(phi_m(x), phi_m'(T_(i m))) ))^2 dif x, $

并定义阶梯因子 $H_(i m)$：在 $x <= T_(i m)$ 处取 $a_(i m)$，在 $x > T_(i m)$ 处取 $-b_(i m)$；再令 $K_(i m) = H_(i m) phi_m^2$。尽管 $H_(i m)$ 在结点处跳跃，核 $K_(i m)$ 仍属于 $C^1([a, b])$，因为 $phi_m(T_(i m)) = 0$；此外 $integral_a^b K_(i m)(x) dif x = 0$。

#theorem[特征值与结点的可微性][对每个 $1 <= p <= infinity$，泛函 $q arrow.r lambda_m(q; a, b)$ 与 $q arrow.r T_(i m)(q; a, b)$ 在 $L^p([a, b])$ 上连续可微且严格 Fréchet 可微，其导数分别由

$ D lambda_m (h) = integral_a^b phi_m(x)^2 h(x) dif x, quad D T_(i m) (h) = integral_a^b K_(i m)(x) h(x) dif x $

给出；两个导数均不为零。]

#proof[变分公式由 Green–Lagrange 恒等式分别在 $[a, b]$ 与 $[a, T_(i m)]$ 上对扰动势展开得到。核 $K_(i m)$ 的 $C^1$ 正则性及其有界性保证配对泛函连续，余项的一致估计给出严格 Fréchet 可微性。]

在 $1 < p$ 时还有更弱的连续性：若 $u_n$ 在 $L^p([a, b])$ 中弱收敛于 $u_0$ 且 $lambda_n -> lambda_0$，则初值解、基本解与 Prüfer 相位在 $[a, b]$ 上一致收敛，从而特征值、归一化特征函数与内部结点都收敛，特征值的水平集是弱序列闭的。结点泛函的取值充满 $(a, b)$：对任意目标点 $t in (a, b)$，存在本性有界势 $q$ 使 $lambda_m(q) = 0$ 且 $T_(i m)(q) = t$，在每个 $L^p$ 中亦然；但结点泛函关于势既不单调也不反单调。

最后给出基态的唯一性判据。

#theorem[Picone 恒等式与基态唯一性][设两组加权分离边界问题具有相同的边界角 $(gamma, delta)$，比较解 $u$ 在 $(a, b)$ 上不为零。则对任意解 $v$ 有

$ 0 <= integral_a^b lr(( (q_1 - lambda_1 w_1) - (q_2 - lambda_2 w_2) )) v(x)^2 dif x. $

若 $u$ 与 $v$ 在 $(a, b)$ 上均无零点且等号成立，则 $q_1 - lambda_1 w_1 = q_2 - lambda_2 w_2$ 几乎处处成立。特别地，若两势之差几乎处处保号，则它必几乎处处为零。]

#proof[在比较解不为零的闭子区间上展开加权的 Picone 恒等式，边界项由分离边界条件消去，积分即得所求不等式。等号迫使 Picone 表达式消失，由此推出两势几乎处处相等。]

作为特例，记 $lambda_0(q)$ 为零势对应的基态特征值，则对任意 $q in L^1([a, b])$ 有

$ op("ess inf") q <= lambda_0(q) - lambda_0(0) <= op("ess sup") q. $
