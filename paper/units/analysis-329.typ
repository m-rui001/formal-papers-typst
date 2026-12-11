== 抽象双曲方程、半经典非线性 Schrödinger 方程与半线性热方程

设 $V$ 为实 Banach 空间，$H$ 为实 Hilbert 空间，$iota : V arrow.r.hook H$ 为连续单射且像稠密，于是 $V arrow.r.hook H arrow.r.hook V^*$ 构成 Gelfand 三元组。设 $a : V times V -> RR$ 为连续双线性型，$A$ 为由它诱导的算子，$rho > 0$。考虑 $(0, T)$ 上的抽象二阶双曲方程 $rho u''(t) + A u(t) = f(t)$。

#definition[弱解与强解][称 $(u, v)$ 为该方程在 $(0, T)$ 上、初值 $(u_0, u_1) in V times H$ 的正向弱解，若 $u in L^2(0, T; V)$，$v in L^2(0, T; H)$ 为 $iota(u)$ 的弱导数，$rho v' + A u = f$ 在 $V^*$ 中成立，并在 $t = 0$ 处取给定初值。若 $u in H^1(0, T; V) inter H^2(0, T; H)$ 且方程在 $H$ 中成立，则称 $(u, u', u'')$ 为强解。]

#theorem[Lions–Magenes 适定性][设 $V$ 可分且一致凸，双线性型满足 Gårding 强制条件 $alpha norm(x)_V^2 <= a(x, x) + lambda norm(iota x)_H^2$，其中 $alpha > 0$，$lambda >= 0$。若 $f in L^2(0, T; H) + H^1(0, T; V^*)$，则对给定的 $(u_0, u_1)$ 存在唯一正向弱解，且 $u in L^infinity(0, T; V)$、$v in L^infinity(0, T; H)$，并满足只依赖算子范数、$rho$、$alpha$、$lambda$ 与 $T$ 的能量稳定性界；若初值与外力满足一阶相容条件，则进一步存在唯一强解。]

证明思路是：Galerkin 逼近给出有限维常微分方程组的唯一 $C^2$ 解，一致的能量–Grönwall 估计给出逼近解的有界性，取弱极限即得解，而唯一性来自齐次问题的积分能量恒等式。时间反演把后向伴随弱解化归为正向情形，因而后向问题同样适定；正向强解与后向伴随弱解之间成立分部积分互反关系。若双线性型仿射地依赖于参数 $q in Q$，则强解映射 $q mapsto u(q)$ 是 Fréchet 可微的，其导数由线性化方程的弱解给出。

转向圆周上的半经典三次非线性 Schrödinger 方程。设 $H^s$ 为 $2 pi$-周期函数的 Sobolev 空间，$s > 1/2$。自由传播子 $S(t) = e^{i t (epsilon / 2) partial_(x x)}$ 在 $H^s$ 上是酉算子：它把第 $k$ 个 Fourier 系数乘以相应的相位，满足群律，关于 $t$ 强连续，并以 $i (epsilon / 2) partial_(x x)$ 为无穷小生成元。逐点复共轭是连续的实线性映射，三次非线性 $a mapsto abs(a)^2 a$ 局部 Lipschitz。

#lemma[乘积估计][若 $s >= 1$，则对 $a, b in H^s$ 有 $norm(a b)_(H^s) <= C(s) lr(( norm(a)_(H^1) norm(b)_(H^s) + norm(a)_(H^s) norm(b)_(H^1) ))$，其中 $C(s) = sqrt(2 * 4^s sum_(n in bb(Z)) (1 + abs(n))^(-2))$。一维周期情形还成立相应的 Gagliardo–Nirenberg 插值不等式。]

#theorem[局部温和解][设 $s > 1/2$。对任意 $u_0 in H^s$ 与耦合常数 $lambda$，存在只依赖 $abs(lambda)$、$s$ 与 $norm(u_0)_(H^s)$ 的时间 $T^* > 0$，使 Duhamel 积分方程 $u(t) = S(t) u_0 + integral_0^t S(t - s) lr(( lambda abs(u(s))^2 u(s) )) dif s$ 在 $C([0, T^*], H^s)$ 中有唯一解；相邻区间上的解可以粘合。]

证明只需把 Duhamel 算子限制在初值的小邻域上，由三次项的局部 Lipschitz 估计与乘积估计得到压缩映射。

再看全直线上的半线性热方程 $partial_t u - partial_(x x) u = F(t, x, u)$，其解有古典、弱（分布意义）与温和（常数变易公式）三种概念。热势算子保持常数、保序并保持闭区间不变，满足半群性质；对非负强迫的 Duhamel 势仍保序，对有界强迫有差值估计 $norm(w_f(t, x) - w_g(t, x)) <= M t$ 及其指数加权形式。桥接定理表明古典解是温和解、温和解是弱解，时间反演给出前向与后向抛物方程弱解之间的等价，行波拟设 $Theta(x - c t)$ 也有古典与弱意义下的对应。

#theorem[全局温和解的存在唯一与比较][设 $F$ 关于 $z$ 在 $[a, b]$ 上局部 Lipschitz 且在每个有限时间片上有界，初值 $u_0$ 可测并取值于 $[a, b]$。则存在唯一的取值于 $[a, b]$ 的全局温和解；若 $u_0 <= v_0$ 且两个反应项在 $[a, b]$ 上有序，则相应的解保持同样的次序。]

这由热势与 Duhamel 势的保序性、区间不变性和指数加权估计得到，并涵盖 Fisher–KPP 型反应 $u(1 - u)$ 的 $[0, 1]$-值解。去掉 Lipschitz 假设时唯一性失效：取 $F = 2 sqrt(abs(z))$ 与 $u_0 = 0$，零解与 $v(t, x) = "max"(t, 0)^2$ 同为全局温和解。此外，对有限维实内积空间中开集上的正 $C^2$ 函数成立 Quittner–Souplet 型二阶积分 Bernstein 不等式；对双稳反应项，行波导数在无穷远处消失，Fife–McLeod 型行波障碍给出与温和解的比较。

最后考虑 $(0, l)$ 上抛物方程与常微分方程的耦合系统 $partial_t x = a^2 partial_(z z) x + f_1(t, x, y)$，$dot(y) = c^2 y + f_2(t, x, y)$，$x(0, t) = x(l, t) = 0$。以梯度内积把 $H_0^1(0, l)$ 作成 Hilbert 空间，则 Dirichlet 正弦模态构成其标准正交基，Wirtinger 不等式 $norm(x)_(L^2) <= (l / pi) norm(x)$ 是最佳的，且 $norm(x)_(L^infinity) <= sqrt(l) norm(x)$。热半群在正弦基上是对角的，由模态 Laplace 关系可得一维椭圆 $H^2$ 正则性。

#theorem[耦合系统的适定性][设 $l > 0$，$a != 0$。若 $(f_1, f_2)$ 关于时间局部 Hölder、关于状态局部 Lipschitz，则每个初值 $(x_0, y_0) in H_0^1(0, l) times RR$ 都确定唯一的局部古典解；若强迫在每个紧区间上满足线性增长，或所有有限区间解保持一致有界，则解可延拓为 $[t_0, infinity)$ 上的全局古典解。]

证明是在 $H_0^1(0, l) times RR$ 中用常数变易公式作压缩映射得到温和解，再由 Hölder 强迫下 Duhamel 积分的 $C^1$ 正则性提升为古典解；能量估计与 Grönwall 不等式给出重叠区间上的唯一性以及线性增长下的先验界。温和解与古典解可以互相转化，并可在相邻区间上粘合。线性增长条件不可去掉：标量分量的强迫取二次增长时，解在有限时间内爆破。
