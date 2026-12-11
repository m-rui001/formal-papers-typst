== 整空间双调和板方程、通道 Stokes 空间与若干分析工具

设 $E$ 为有限维实内积空间，赋予 Lebesgue 测度。称 $u : E -> bb(R)$ 具有至多 $m$ 阶多项式增长，若存在 $C > 0$ 使 $abs(u(x)) <= C (1 + norm(x)^m)$ 对一切 $x in E$ 成立；二次增长是 $m = 2$ 的情形。

#theorem[多项式的渐近唯一性与增长阶][设 $d != 0$。若 $d$ 元实多项式 $p, q$ 满足 $abs(p(x) - q(x)) -> 0$（$norm(x) -> infinity$），则 $p = q$。又 $p$ 的求值具有多项式增长，其最小增长阶恰为 $p$ 的总次数：若求值具有 $m$ 阶增长，则 $p$ 的总次数不超过 $m$。]

#proof[沿任意非零方向限制到射线，射线上范数趋于无穷，而趋于零的一元多项式必恒为零，故 $p - q$ 在每条直线上消失。增长阶的下界由最高次齐次部分在射线上的 $t^k$ 行为给出。]

设 $Psi(phi) = frac(1, 4)(phi^2 - 1)^2$。对 $epsilon != 0$，剖面 $phi^epsilon(x) = "tanh"(x / (sqrt(2) epsilon))$ 满足一维稳态 Cahn–Hilliard 方程 $sigma epsilon phi'' - (sigma / epsilon) Psi'(phi) = 0$，并逐点满足梯度能与势能的均分。记 $delta_epsilon(s) = frac(3, 4 sqrt(2) epsilon) ("cosh"(s / (sqrt(2) epsilon)))^(-4)$，则 $epsilon > 0$ 时 $delta_epsilon$ 在 $bb(R)$ 上可积且积分为 $1$。

#theorem[能量的尖界面集中][剖面 $phi^epsilon$ 的一维 Ginzburg–Landau 能量密度等于 $frac(2 sqrt(2) sigma, 3) delta_epsilon$。于是对在 $0$ 处连续的一致有界可测函数 $psi$ 及满足 $epsilon / a(epsilon) -> 0$ 的对称窗口，成立 $integral_(-a(epsilon))^(a(epsilon)) delta_epsilon(s) psi(s) dif s -> psi(0)$；更一般地，管道型 Ginzburg–Landau 能量在有限测度空间上沿法向集中为界面测度。]

#proof[能量密度的表达式由剖面的显式形式直接计算得到。核的总质量为 $1$ 且在 $epsilon -> 0$ 时集中于原点，窗口外的质量趋于零，故与有界检验函数的配对趋于该函数在原点的值；管道型结论由法向变量与切向测度的分解得到。]

设 $v : bb(R) -> E -> E$ 在 $[a, b]$ 上为 $L^1$-Carathéodory–Lipschitz 向量场，其空间 Lipschitz 常数由可积函数 $L$ 控制，并且对几乎处处的 $t$ 向量场 $v(t)$ 的弱散度为零；称这样的 $v$ 在 $[a, b]$ 上不可压缩。

#theorem[Liouville 保测定理][对不可压缩的 $v$ 与每个 $t in [a, b]$，从时刻 $a$ 出发的特征流 $Phi_t : E -> E$ 是保持 Lebesgue 测度的双射，其逆映射同样保测。流关于 $(t, x)$ 联合连续，并满足半群合成律：从 $a$ 流到 $s$ 再从 $s$ 流到 $t$ 等于直接从 $a$ 流到 $t$。正、反向流的导数满足 $norm(D Phi_t(x)) + norm(D Phi_t^(-1)(x)) <= 2 exp(integral_a^t L(s) dif s)$。]

#proof[沿特征线求导并利用弱散度为零与 $L^1$-Grönwall 估计，可得体积形式沿流守恒；导数界由线性化方程的 Grönwall 不等式给出。]



板方程 $u_(t t) + Delta^2 u = 0$ 的能量解是指连续曲线 $u : bb(R) -> W^(2, 2)(E)$，其 $L^2$ 值曲线可微，满足 $u(0) = u_0$、$u_t(0) = u_1$（其中 $u_0 in W^(2, 2)(E)$，$u_1 in L^2(E)$），并对一切 $psi in W^(2, 2)(E)$ 成立 $L^2$ 配对下的弱恒等式 $chevron.l u_t(t), psi chevron.r + chevron.l Delta_w u(t), Delta_w psi chevron.r = 0$。能量解对线性组合封闭。实偶 $L^infinity$ Fourier 乘子给出传播子 $cos(t Delta)$ 与 $t "sinc"(t Delta)$，其符号分别为 $cos(4 pi^2 t norm(xi)^2)$ 与 $t "sinc"(4 pi^2 t norm(xi)^2)$。

#theorem[整体适定性与能量守恒][对任意初值 $(u_0, u_1)$，板方程存在唯一整体能量解，其 $L^2$ 值为 $cos(t Delta) u_0 + t "sinc"(t Delta) u_1$。能量 $cal(E)(u, t) = frac(1, 2)(norm(u_t(t))^2 + norm(Delta_w u(t))^2)$ 与 $t$ 无关，其中两个范数均取 $L^2$ 范数。]

#proof[乘子构造给出满足弱恒等式的解。唯一性化为零初值情形：对时间原函数 $U(t) = integral_0^t u(s) dif s$ 建立积分弱形式与能量恒等式，即得解恒为零。能量守恒由同一恒等式对光滑逼近取极限得到。]



#theorem[热方程的 Weyl 引理与内部估计][开柱体 $Omega times I$ 上的连续热粘性解是联合光滑函数，逐点满足 $partial_t u = Delta u$；反之经典光滑热函数是粘性解。给定 $0 < r < R$，存在只依赖维数与 $r, R$ 的常数及中间尺度，使这类解直到顶时刻 $t = 0$ 都满足定量的内部 $C^(2, 1)$ 估计与热 Taylor 展开。]

#proof[用截断的 Duhamel 表示把解写成热核卷积与位势之和；热核的光滑性给出各阶导数的一致控制，Taylor 余项由二阶导数的界估计。]

通道 $S = bb(R) times (-1, 1) subset bb(R)^2$ 上的 $H^m$ 空间在水平平移下等距同构。局部 $H^m$ 是指在每个有限切片 $S_(a, b) = (a, b) times (-1, 1)$ 上属于 $H^m(S_(a, b))$；若整数切片上的范数一致有界，则得到一致局部空间 $cal(X)^m(S)$，它带有到各切片的连续限制、压缩的降阶映射以及压缩嵌入 $H^m(S) arrow.r.hook cal(X)^m(S)$。单位切片上的嵌入 $H^1 arrow.r.hook L^4$ 与 $H^2 arrow.r.hook L^infinity$ 的常数与切片位置无关。函数 $(x, y) mapsto (1 - y^2)^2$ 属于 $cal(X)^2(S)$ 但不属于 $L^2(S)$，故 $H^2(S) arrow.r.hook cal(X)^2(S)$ 不是满射。

一维复值情形中，$H^2(-1, 1; bb(C))$、$H_0^2(-1, 1; bb(C))$、$H^3(-1, 1; bb(C))$ 与对偶空间 $H^(-1)(-1, 1; bb(C))$ 由弱导数逐阶定义；$H_0^1$ 上有尖锐的上确界界 $norm(u(y))^2 <= frac(1, 2) integral_(-1)^1 norm(u')^2 dif y$ 及相应的 Poincaré 不等式。

#theorem[一维 Helmholtz 与固支双调和问题][对任意实数 $xi$ 与 $f in L^2(-1, 1; bb(C))$，边值问题 $-u'' + xi^2 u = f$、$u(-1) = u(1) = 0$ 在 $H^2 inter H_0^1$ 中有唯一解，并满足 $integral_(-1)^1 (norm(u'')^2 + 2 xi^2 norm(u')^2 + xi^4 norm(u)^2) dif y = integral_(-1)^1 norm(f)^2 dif y$。对任意 $h in H^(-1)(-1, 1; bb(C))$，固支双调和问题 $phi'''' - 2 xi^2 phi'' + xi^4 phi = h$、$phi(plus.minus 1) = phi'(plus.minus 1) = 0$ 有唯一弱解，且该解属于 $H^3 inter H_0^2$。]

#proof[将方程与解自身作内积并分部积分，得到所列能量恒等式，它同时给出先验估计与唯一性；存在性由同一估计与弱解的逼近构造得到，$H^3$ 正则性来自一维情形弱导数的逐阶提升。]

沿水平方向的部分 Fourier 变换给出线性等距同构 $L^2(S; bb(C)) tilde.eq L^2(bb(R); L^2((-1, 1); bb(C)))$，满足 Plancherel 与 Parseval 恒等式；实值函数的变换满足共轭对称性，满足该对称条件的截面族由取实部的逆变换还原。对 $v in H^1(S_(c, d); bb(R)^2)$，若 $v_1$ 在两条壁上有零迹，则截面通量的增量等于散度在切片上的积分。因此 $H_0^1(S; bb(R)^2)$ 中散度为零的场具有常数截面通量，而平方可积性迫使该常数为零；一致局部空间中无散、零壁迹的速度场的零通量性质在水平平移下保持。
