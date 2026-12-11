== 抛物柱函数、多重伽马函数与多重正弦函数

#definition[Weber 抛物柱函数][设 $a, z in bb(C)$。抛物柱函数 $U_"p"(a,z)$ 由 Kummer 合流超几何函数 $M$ 按标准公式组合而成，系数中出现 $sqrt(pi) e^(-z^2/4)$ 以及 $2^(-a/2-1/4)/Gamma(3/4+a/2)$ 与 $2^(-a/2+1/4) z/Gamma(1/4+a/2)$，因而对一切 $a, z$ 无条件定义。当 $op("Re")(a+1/2) > 0$ 时它有 Laplace–Gaussian 积分表示
$ U_"p"(a,z) = e^(-z^2/4)/Gamma(a+1/2) integral_0^infinity t^(a-1/2) e^(-t^2/2 - z t) dif t, $
且把积分射线旋转角度 $psi$（$abs(psi) < pi/4$）不改变其值。]

#theorem[抛物柱函数的性质与渐近展开][对每个 $a in bb(C)$，函数 $z |-> U_"p"(a,z)$ 整，满足 Weber 方程 $U_"p"''(a,z) - (z^2/4+a) U_"p"(a,z) = 0$，以及升阶微分递推与三项递推
$ U_"p"'(a,z) = -(z/2) U_"p"(a,z) - (a+1/2) U_"p"(a+1,z), quad U_"p"(a-1,z) = z U_"p"(a,z) + (a+1/2) U_"p"(a+1,z). $
反射 Wronskian 恒等于 $sqrt(2 pi)/Gamma(a+1/2)$，$U_"p"(a,·)$ 与其导数不会同时为零，故其零点全为单零点。记 $P_s(a) = (-1)^s (a+1/2)_(2s)/(s! 2^s)$，则对任意 $N$ 与 $0 < delta < 3 pi/4$，在扇形 $abs(op("arg") z) <= 3 pi/4 - delta$、$abs(z) >= 1$ 上一致地有
$ U_"p"(a,z) = e^(-z^2/4) z^(-a-1/2) lr(( sum_(s<N) P_s(a) z^(-2s) + O(z^(-2N)) )). $
在扇形 $pi/4 + delta <= op("arg") z <= 5 pi/4 - delta$ 内须加上 Stokes 开关的指数增长项；特别地，沿负实轴且 $a = 1/2$ 时主展开失效。]

#proof[微分方程、递推与 Wronskian 恒等式由 Kummer 函数的相应性质直接代入得到。渐近展开则是在旋转后的射线上对积分表示施行 Laplace 方法，余项由一致的高斯型估计给出；越过 $abs(op("arg") z) = 3 pi/4$ 时另一鞍点的贡献被开启。]

参数取半整数时函数有闭形式：$U_"p"(-1/2,z) = e^(-z^2/4)$，$U_"p"(-3/2,z) = z e^(-z^2/4)$，沿实轴 $U_"p"(1/2,x) = sqrt(pi/2) e^(x^2/4) op("erfc")(x/sqrt(2))$，此时展开的系数与 $op("erfc")$ 的渐近系数一致，而在 $a = -1/2$ 时展开精确终止。连接公式把 $U_"p"(a,z)$ 表为 $U_"p"(a,-z)$ 与 $U_"p"(-a,-i z)$ 的线性组合，其系数为 $e^(-i pi (a+1/2))$ 与 $sqrt(2 pi) e^(-i pi (a-1/2)/2)/Gamma(a+1/2)$。在 $U_"p"(a,z) != 0$ 处，比值 $w(z) = -(a+1/2) U_"p"(a+1,z)/U_"p"(a,z)$ 满足 Riccati 方程 $w' = (a+1/2) + z w - w^2$。

#definition[Cornu–Bloch 对角传播子][设 $mu in bb(C)$，$a, s in bb(R)$。Cornu–Bloch 自旋方程组为
$ U'(s) = -(mu/4) e^(-i s^2) V(s), quad V'(s) = e^(i s^2) U(s). $
以 $a$ 为基点的基本解记为 $(U_a(mu,s), V_a(mu,s))$，对角传播子定义为 $Z(mu; a,b) = 2 U_a(mu,b) overline(U_a(bar(mu),b)) - 1$；对实耦合 $lambda$ 令 $Z_lambda(a,b) = op("Re") Z(lambda^2; a,b)$。]

方程组的解若在某点为零则恒为零。任意解与伴随方程的解之间有守恒配对 $U U_a + (mu/4) V V_a$；基本解满足
$ U_a(mu,s) overline(U_a(bar(mu),s)) + (mu/4) V_a(mu,s) overline(V_a(bar(mu),s)) = 1, $
故 $Z(mu;a,b) = U_a U_a^ast - (mu/4) V_a V_a^ast$。基点 $a=0$ 时 $U_0$ 为偶函数、$V_0$ 为奇函数。传播子满足反射与加倍对称 $Z(mu;-R,0) = Z(mu;0,R)$、$Z(mu;-R,R) = 2 Z(mu;0,R)^2 - 1$，在 $mu$ 为实数时取实值，并对上端点连续。它满足 Volterra 积分方程
$ Z(mu;a,b) = 1 - mu integral_a^b integral_a^(s_1) cos(s_1^2 - s_2^2) Z(mu;a,s_2) dif s_2 dif s_1. $

#theorem[Cornu–Bloch 传播子的极限][设 $mu = lambda^2 >= 0$。由 Weber 抛物柱积分
$ h_(plus.minus)(alpha,s) = integral_0^infinity t^(-i alpha) e^(-t^2/2 plus.minus (1-i) s t) dif t $
所给出的解给出
$ lim_(R -> infinity) Z(mu;0,R) = e^(-pi mu/8), quad lim_(R -> infinity) Z_lambda(-R,R) = 2 e^(-pi lambda^2/4) - 1. $]

#proof[把 Volterra 方程与 $h_(plus.minus)$ 的积分表示相比较，并用复 Laplace–Gamma 恒等式 $integral_0^infinity t^(z-1) e^(-c t) dif t = c^(-z) Gamma(z)$（$op("Re") z, op("Re") c > 0$）计算主导项。]

多重 Mittag-Leffler 函数为
$ E_(beta,beta_0)(s_1, dots, s_m) = sum_(k=0)^infinity sum_(kappa_1+dots+kappa_m=k) frac(k!, kappa_1! dots kappa_m!) frac(product_(j=1)^m s_j^(kappa_j), Gamma(beta_0 + sum_(j=1)^m beta_j kappa_j)), $
相应的分数阶核为 $cal(F)_(mu,beta)(t;a) = t^(beta-1) E_(mu,beta)(-a_1 t^(mu_1), dots, -a_m t^(mu_m))$。当所有 $beta_j > 0$ 时该级数绝对收敛，并给出 $bb(R)^m$ 上的连续函数；它对指标置换不变，$m=1$ 时退化为一维 Mittag-Leffler 函数，$s_j=0$ 时可删去第 $j$ 个坐标，且 $E_(beta,beta_0)(0) = 1/Gamma(beta_0)$。Li–Liu–Yamamoto 参数平移恒等式成立。当 $mu_j > 0$、$beta > 0$、$a_j >= 0$ 且 $sum_(j=1)^m a_j p^(-mu_j) < 1$ 时，核在 $(0,infinity)$ 上可积，其单边 Laplace 变换可逐项求出。

#theorem[核的完全单调性][若 $m >= 1$，$0 < mu_j <= beta <= 1$，$a_j >= 0$，则 $t |-> cal(F)_(mu,beta)(t;a)$ 在 $(0,infinity)$ 上完全单调，特别地处处非负。]

#proof[沿用预解式方法：由核所满足的积分方程逐步推出各阶导数的符号。]

分数阶积分满足 $I_(0^+)^alpha cal(F)_(mu,beta)(·;c) = cal(F)_(mu,beta+alpha)(·;c)$，并有 Luchko–Gorenflo 预解恒等式
$ cal(F)_(mu,beta)(t;c) + sum_(j=1)^m c_j (I_(0^+)^(mu_j) cal(F)_(mu,beta)(·;c))(t) = t^(beta-1)/Gamma(beta). $
由此，Volterra 卷积 $w = cal(F)_(mu,alpha) * v$ 给出相应多指标分数阶方程的解；多阶 Caputo 齐次初值问题的解为 $y(t) = 1 - lambda t^(alpha_1) E_(mu,1+alpha_1)(-c_1 t^(mu_1), dots, -c_(n+1) t^(mu_(n+1)))$，且可经参数平移恒等式分解为正项之和。

Barnes–Choi–Srivastava 多重伽马函数由 Weierstrass 标准乘积定义：$Gamma_n(z)^(-1) = e^(-Q_n(z-1)) product_(k>=0) E_n(z/(k+1))^(binom(n-1+k,n-1))$ 为整函数，其中 $E_n$ 为 $n$ 阶 Weierstrass 初等因子，$Q_n$ 为由 $Q_1 = -gamma_"E" X$ 递归确定的归一化多项式，而 $Gamma_n$ 为其倒数，在 $bb(C)$ 上亚纯。位移方程为 $Gamma_(n+1)(z+1) = Gamma_(n+1)(z)/Gamma_n(z)$。在 $(0,infinity)$ 上 $Gamma_n$ 取正值且实解析，$log Gamma_n$ 的各阶导数有高阶部分分式级数。Duke 多项式 $D_(k,l)(z) = sum_(j=1)^l binom(l-1,j-1) (-1)^(j+k) (j-z)^(k-1)$（$k,l >= 1$，否则为零）在 $k<l$ 时恒为零，并满足有限差分递推 $D_(k,l)(z+1) - D_(k,l+1)(z+1) = D_(k,l)(z)$ 与二项式重组恒等式 $sum_(l=1)^k D_(k,l)(x) binom(m+l-1,l-1) = (x+m)^(k-1)$。

#theorem[Adamchik 恒等式][对整数 $k >= 1$ 与 $x > 0$，Hurwitz zeta 函数在 $s = 1-k$ 处的导数的实部减去 $zeta'(1-k)$ 的实部，等于 $sum_(l=1)^k D_(k,l)(x) log Gamma_l(x)$。Dirichlet $L$ 函数在非正整数处的导数亦由 Duke–Imamoglu 公式用同一组多项式与 $log Gamma_l$ 表示。]

Koyama–Kurokawa 规范化为 $Gamma_1(s) = Gamma(s)/sqrt(2 pi)$，$S_1(s) = Gamma_1(s)^(-1) Gamma_1(1-s)^(-1) = 2 sin(pi s)$，以及 $Gamma_2(s) = e^(zeta'(-1)) (2 pi)^((s-1)/2)/G(s)$，$S_2(s) = Gamma_2(s)^(-1) Gamma_2(2-s) = (2 pi)^(1-s) G(s)/G(2-s)$，其中 $G$ 为 Barnes $G$ 函数。位移关系 $Gamma_2(s+1) = Gamma_2(s) Gamma_1(s)^(-1)$ 与 $S_2(s+1) = S_2(s) S_1(s)^(-1)$、反射 $S_2(s) S_2(2-s) = 1$ 及对数导数 $S_2'(s)/S_2(s) = pi (1-s) cot(pi s)$ 均成立，且 $S_2(1) = 1$、$S_2(1/2) = sqrt(2)$。Selberg 相位积分 $I(s) = (s-1/2) integral_0^1 pi u (s-1/2) tan(pi u (s-1/2)) dif u$ 在临界带内满足 $I'(s) = pi (s-1/2) tan(pi (s-1/2))$，并有 $exp(-2 n I(s)) = (S_2(s) S_2(s+1))^(-n)$。

Kurokawa 多重正弦由 $cal(S)_1(z) = 2 sin(pi z)$ 及高阶 Weierstrass 初等因子乘积定义，乘积无条件收敛；奇数阶 $r >= 2$ 时 $cal(S)_r$ 为整函数，零点恰为 $bb(Z) without {0}$。三重余弦 $cal(C)_3$ 由相应乘积定义，倍角公式为 $cal(S)_3(2z) = cal(S)_3(z)^4 cal(C)_3(z)^4$。二重正弦满足 $cal(S)_2(z) = e^z product_(n>=1) ((1 - z/n)/(1 + z/n))^n e^(2z) = (2 pi)^z G(1-z)/G(1+z)$，与 $S_2(1-z)$ 一致，并有 $cal(S)_2'(z)/cal(S)_2(z) = pi z cot(pi z)$ 与反演 $cal(S)_2(-z) = cal(S)_2(z)^(-1)$。在 $x in (0,1)$ 上有 Clausen 表示
$ cal(S)_2(x) = (2 sin(pi x))^x exp("Cl"_2(2 pi x)/(2 pi)), quad cal(S)_3(x) = (2 sin(pi x))^(x^2) exp(x/pi "Cl"_2(2 pi x) + ("Cl"_3(2 pi x) - zeta(3))/(2 pi^2)), $
由此得到特殊值 $cal(S)_2(1/4) = 2^(1/8) e^(G_"cat"/(2 pi))$、$cal(S)_3(1/2) = 2^(1/4) e^(-7 zeta(3)/(8 pi^2))$、$cal(C)_3(1/4) = 2^(1/32) e^(21 zeta(3)/(64 pi^2) - G_"cat"/(4 pi))$，其中 $G_"cat"$ 为 Catalan 常数；此外 $cal(S)_3'(1) = -2 pi$，并有 $pi = e^(3/2) product_(n>=2) e (1 - 1/n^2)^(n^2)$。
