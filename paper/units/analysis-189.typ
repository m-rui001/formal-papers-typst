== 拉普拉斯变换的指数凸表示与数值反演

设 $mu : bb(R) -> bb(C)$ 在 $bb(R)$ 上局部有界变差。此时 $mu$ 处处有左、右极限，至多在可数多个点不连续，并在每个有界区间上可积。中点归一化要求 $mu(0) = 0$ 且 $mu(t) = (mu(t+) + mu(t-)) / 2$ 对一切 $t$ 成立；局部有界变差函数的中点归一化仍局部有界变差，并且与原函数只差一个常数，故几乎处处相等。对 $A < B$，分部积分形式的指数 Riemann–Stieltjes 积分定义为

$ integral_A^B e^(-s t) dif mu(t) = e^(-s B) mu(B) - e^(-s A) mu(A) + s integral_A^B e^(-s t) mu(t) dif t . $

它对区间可加；把 $mu(t)$ 换成 $-mu(-t)$ 相当于把 $s$ 换成 $-s$ 并反转区间；当 $mu$ 是局部可积函数的原函数时它退化为 Lebesgue 积分，当 $mu$ 是 Stieltjes 函数时它就是 $e^(-s t)$ 关于相应 Lebesgue–Stieltjes 测度的积分。

若当 $A -> -infinity$、$B -> +infinity$ 时该积分趋于 $L$，则称双边 Laplace–Stieltjes 积分在 $s$ 处收敛到 $L$；此时两个半直线积分分别收敛，其差为 $L$。对局部有限 Borel 测度 $M$，只要 $e^(-(op("Re") s) t)$ 关于 $M$ 可积，其累积 Stieltjes 函数的双边积分就收敛到 $integral_(bb(R)) e^(-s t) dif M(t)$。收敛点组成开竖带 $a < op("Re") s < b$。若 $mu$ 局部有界变差且积分在 $c_0 > 0$ 处收敛，则 $mu$ 在 $-infinity$ 处有极限，并且 $e^(-c_0 t) (mu(t) - mu(-infinity))$ 在 $bb(R)$ 上有界、随 $t -> -infinity$ 趋于零。变换在竖带内全纯，而且对任意闭子区间 $[x_1, x_2] subset (a, b)$，$F(x + i y) / y -> 0$ 关于 $x in [x_1, x_2]$ 一致成立。

#theorem[复反演公式][设 $mu$ 局部有界变差且中点归一化，$F$ 为它在竖带 $a < op("Re") s < b$ 上的双边 Laplace–Stieltjes 变换。若 $0 < c in (a, b)$，则对每个 $t$ 有

$ lim_(R -> infinity) 1 / (2 pi i) integral_(-R)^R F(c + i y) / (c + i y) e^((c + i y) t) i dif y = mu(t) - mu(-infinity) . $]

#proof[把 $F(c + i y) / (c + i y)$ 写成 $mu$ 的截断指数积分，交换积分次序后被积函数化为对称 Dirichlet 核，再由其逐点收敛性得到极限；中点归一化保证极限取左右极限的平均。]

例如对中点归一化的单位跳跃，$F(s) = 1$ 在 $op("Re") s > 0$ 上反演为 $0$、$1/2$、$1$，分别对应 $t < 0$、$t = 0$、$t > 0$；对 $F(s) = (1 + s)^(-1) + (1 - s)^(-1)$，取 $0 < c < 1$ 反演得到 $t >= 0$ 时的 $2 - e^(-t)$ 与 $t < 0$ 时的 $e^t$。

下面转向指数凸性。设 $f : bb(R) -> bb(C)$。

#definition[指数凸函数][若对任意正整数 $N$、任意正数 $t_1, dots, t_N$ 与任意复数 $c_1, dots, c_N$，二次型

$ sum_(j,k=1)^N f(t_j + t_k) c_j overline(c_k) $

的虚部为零、实部非负，则称 $f$ 在 $(0, infinity)$ 上指数凸。实值函数 $g$ 的指数凸性定义为同一二次型（系数取实数）非负；这等价于 $g$ 的复化指数凸。]

指数凸函数在 $(0, infinity)$ 上取实值且非负，并满足中点型的 Cauchy–Schwarz 不等式

$ (op("Re") f((t_1 + t_2) / 2))^2 <= (op("Re") f(t_1)) (op("Re") f(t_2)) ; $

若 $op("Re") f(t_0) = 0$ 于某点 $t_0 > 0$，则 $f$ 在 $(0, infinity)$ 上恒为零。指数凸函数全体对加法与非负数乘封闭。若 $f$ 在 $(0, infinity)$ 上连续，则指数凸性还等价于 Hankel 核 $(t, s) mapsto f(t + s)$ 对一切紧支撑连续函数（或光滑检验函数）$u$ 给出 Hermite 半正定的积分型，即二重积分 $integral_0^infinity integral_0^infinity f(t + s) u(t) overline(u(s)) dif s dif t$ 的虚部为零、实部非负。正向由二维中点 Riemann 和逼近得到，反向用越来越窄的光滑峰恢复有限和。

表示定理的证明用到三样工具：实直线上的正分布都是零阶的并由唯一的局部有限 Borel 测度表示；Lukács 定理断言实多项式在 $[0, infinity)$ 上非负当且仅当它可写成 $A^2 + X B^2$ 的形式，由此结合正线性泛函的延拓与 Riesz–Markov–Kakutani 定理得到 $[0, infinity)$ 上的 Stieltjes 矩定理；光滑截断 $x mapsto chi_1(x / (n + 1)) W(x)$ 及相应的 Fatou 型积分界则控制测度在两端的增长。

#theorem[Widder 表示定理][设 $f$ 在 $(0, infinity)$ 上连续。则 $f$ 在 $(0, infinity)$ 上指数凸，当且仅当存在 $bb(R)$ 上的局部有限 Borel 测度 $M$，使对每个 $t > 0$ 函数 $x mapsto e^(-t x)$ 关于 $M$ 可积并且 $f(t) = integral_(bb(R)) e^(-t x) dif M(x)$。这样的测度唯一。]

#proof[由 Hankel 积分刻画在试验函数空间上构造正线性泛函，再用正分布的测度表示得到 $M$；截断函数与 Fatou 型界保证各个指数权可积。唯一性则来自双边 Laplace 积分的开区间唯一性：若两个测度在 $(a, b)$ 上可积两端指数权且积分处处相等，则它们相等。]

特别地，表示测度的双边 Laplace 积分在右半平面全纯。

最后考虑单边变换的数值反演。设 $cal(L){f}(s) = integral_0^infinity e^(-s t) f(t) dif t$；当 $t mapsto e^(-sigma t) f(t)$ 可积时，$op("Re") cal(L){f}(sigma + i omega)$ 是半直线上的阻尼余弦积分，由此得到沿竖线的因果 Bromwich 余弦反演。对单位周期函数 $F$，对称 Fourier 部分和

$ S_ell F(x) = sum_(k=-ell)^ell lr(( integral_0^1 F(y) e^(-2 pi i k y) dif y )) e^(2 pi i k x) $

等于 $integral_0^1 F(y) D_ell(x - y) dif y$，其中 $D_ell(y) = sum_(k=-ell)^ell e^(2 pi i k y) = 1 + 2 sum_(k=1)^ell cos(2 pi k y)$。

#theorem[对称 Dini 逐点收敛][设 $F$ 单位周期且在 $[0, 1]$ 上可积。若存在 $delta > 0$ 使 $t mapsto (F(x + t) + F(x - t) - 2 L) / t$ 在 $(0, delta)$ 上可积，则 $S_ell F(x) -> L$ 当 $ell -> infinity$。]

#proof[把 $S_ell F(x) - L$ 写成对称差商与 $D_ell$ 的乘积在 $(0, 1/2)$ 上的积分，Dini 条件控制原点附近的贡献，而 $D_ell$ 的振荡使远离原点的部分趋于零。]

固定 $x > 0$ 与 $a > 0$，令 $s_k = (a + 2 k pi i) / (2 x)$，并定义截断和

$ s_ell(f, a, x) = e^(a/2) / (2 x) op("Re") cal(L){f}(a / (2 x)) + e^(a/2) / x sum_(k=1)^ell (-1)^k op("Re") cal(L){f}(s_k) . $

它是沿竖线 $op("Re") s = a / (2 x)$、步长 $pi / (2 x)$ 的复合梯形和。折叠阻尼函数 $G(u) = sum_(m=0)^infinity e^(-(a/(2x)) (2 m x + u)) f(2 m x + u)$ 周期化为 $y mapsto G(2 x (y - floor(y)))$，其 Fourier 系数由 $op("Re") cal(L){f}(s_k)$ 给出，因而 $s_ell$ 正是该周期函数在 $1/2$ 处的对称 Fourier 部分和。

#theorem[Abate–Whitt 离散反演][设 $x > 0$，且上述周期化在对应点满足对称 Dini 条件，其 Dini 值为 $L$。则 $s_ell(f, a, x) -> e^(a/2) L$ 当 $ell -> infinity$。若单侧极限 $G_+$、$G_-$ 存在且 $f$ 与其右导数满足 Lipschitz 型界，则 $s_ell(f, a, x) -> e^(a/2) (G_+ + G_-) / 2$，无穷梯形和 $f_"disc"$ 也等于这一中点值。]

#proof[前一结论是 Dini 收敛定理在周期化折叠函数上的直接应用；后一结论先由中点恒等式 $e^(a/2) G(x) = f(x) + sum_(k=0)^infinity e^(-a (k+1)) f((2 k + 3) x)$ 识别混叠项，再用 Lipschitz 界控制跳跃处的逼近。]

#example[混叠误差与闭式][在 Dini 条件与右导数的指数界之下，误差有精确表示

$ f_"disc"(f, a, x) - f(x) = sum_(k=0)^infinity e^(-a (k + 1)) f((2 k + 3) x) . $

若 $0 <= f <= 1$，则该误差不超过 $e^(-a) / (1 - e^(-a))$；若 $f$ 与其右导数非负有界，则误差非负。对 $f(t) = e^(-beta t)$（要求 $a + 2 beta x > 0$）以及区间 $[0, x]$ 的特征函数，$f_"disc"$ 有闭式，后者在 $x$ 处取中点值 $1/2$。对截断和作 Euler 二项式加速，所得近似在加速阶数趋于无穷时收敛到 $f_"disc"$。]
