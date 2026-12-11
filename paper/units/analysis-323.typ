== 非局部多孔介质方程、非局部弥散方程与归一化 p-Laplace 方程

多孔介质型方程的非线性由带符号幂函数给出。设 $m>0$，令 $Phi_m(x) = abs(x)^(m-1) x$。它是奇函数、严格递增且对乘法封闭，并诱导实直线上的保序同构与同胚，其逆为 $Phi_(m^(-1))$。以水平截断 $u_k^+ = max(u-k, 0)$ 与 $u_k^- = max(k-u, 0)$ 构造的凸原函数
$ integral_Q^P (Phi_m(R) - Phi_m(Q))_+ dif R $
满足两侧的多项式型等价估计，相应的 Cozzi 换位子不等式在 $m>=1$ 时对任意水平成立，并在截断被钳制的情形给出强制性。

#definition[对称 Lévy 核与非局部弥散算子][设 $J: bb(R) -> bb(R)$ 可测、非负、偶，且 $integral_(-1)^1 y^2 J(y) dif y < infinity$、$integral_(abs(y)>=1) J(y) dif y < infinity$；称 $J$ 非平凡，若 $integral_(bb(R)) min(y^2, 1) J(y) dif y > 0$。对 $delta>0$ 令
$ cal(D)_(J, delta)[u](x) = integral_(abs(y) >= delta) (u(x-y) - u(x)) J(y) dif y $
并以对称二阶差分定义内层算子 $cal(D)_J^(< r)$、以尾积分定义外层算子 $cal(D)_J^(>= r)$，主值算子为 $cal(D)_J = cal(D)_J^(< 1) + cal(D)_J^(>= 1)$。]

高斯核 $pi^(-1/2) e^(-y^2)$ 与分数阶核 $abs(y)^(-(1+2s))$（$0<s<1$）都是非平凡的对称 Lévy 核，而零核与奇核 $y$ 不满足上述条件。

#theorem[主值收敛与尺度不变性][设 $u$ 有界可测，且在某邻域 $[x-eta, x+eta]$ 上为 $C^2$。则
$ lim_(delta -> 0^+) cal(D)_(J, delta)[u](x) = cal(D)_J[u](x) $
且对任意 $r>0$ 有 $cal(D)_J[u](x) = cal(D)_J^(< r)[u](x) + cal(D)_J^(>= r)[u](x)$；若 $J in L^1(bb(R))$，则 $cal(D)_J[u](x) = integral_(bb(R)) (u(x-y) - u(x)) J(y) dif y$。]

#proof[在 $[-1,1]$ 上把积分写成二阶差分形式并作 Taylor 展开，尾积分由 $J$ 的可积性控制，再应用控制收敛定理。]

该算子在接触点处单调：若 $u_1 <= u_2$ 且 $u_1(x) = u_2(x)$，则 $cal(D)_J[u_1](x) <= cal(D)_J[u_2](x)$。对任意对称 Lévy 核，还存在光滑、偶、在 $+infinity$ 处强制、全局 Lipschitz 且二阶导有界的次可加慢增长障碍函数，其增长率由 $J$ 的尾积分决定。

考虑反应—弥散方程 $partial_t u - cal(D)_J[u] - tilde(f)(u) = 0$，其中 $tilde(f)(s) = f(max(0, min(1, s)))$。黏性下解与上解按局部极值处的检验函数不等式定义；逐点满足方程的经典函数自动是黏性解，下解的逐点最大值仍为下解，在 $f(0)=0$ 时从下方截断到 $0$ 保持下解性质，上解在 $f(1)=0$ 时从上方截断到 $1$。上半松弛极限与下半松弛极限分别保持下解与上解性质，非空一致有界族的上确界的上半连续包络仍是下解，下确界的下半连续包络仍是上解。

#theorem[Cauchy 问题][设 $J$ 为对称非负 Lévy 核，$f$ 在 $[0,1]$ 上 Lipschitz 且 $f(0)=f(1)=0$，$u_0: bb(R) -> [0,1]$ 连续。则存在唯一的全局连续黏性解 $u$ 满足 $u(0, x) = u_0$；它保持初值的序、空间平移与时间平移，且 $u(t,x) in [0,1]$。若 $u_0 <= v_0$，则相应解满足 $u <= v$；若 $u_0(x) <= v_0(x) + delta$，则 $u(t,x) <= v(t,x) + delta e^(L_f t)$。]

#proof[存在性由局部障碍函数与 Perron 方法给出：包络稳定性与比较原理排除 Perron 解在内部同时是下解与上解的极端情形，从而得到连续解；唯一性是全空间比较原理的直接推论。]

#theorem[行波解与发端速度][设 $J$ 非平凡，$f$ 在 $[0,1]$ 上 Lipschitz，$f(0)=f(1)=0$ 且在 $(0,1)$ 上为正。则存在最小速度 $c_*>0$，使对每个 $c >= c_*$ 存在从 $1$ 到 $0$ 的反单调行波黏性解，而 $c<c_*$ 时不存在；每个行波解的波形连续。若初值在某半直线上有正下界，则解以正速度侵入：对任意 $lambda in (0,1)$ 与 $X in bb(R)$，存在 $T$ 使 $t >= T$ 时 $u(t,x) > lambda$ 对一切 $x >= X$ 成立。]

#proof[先由光滑障碍与截断构造行波上解并沿空间平移取上确界得到临界速度，再用 Helly 选择原理与半松弛极限稳定性得到极限波形，最后以发端速度的正下界和比较原理排除低于最小速度的行波。]

归一化 $p(x)$-Laplace 方程是非局部理论的有限维对照。设 $n>=2$，临界可积指数为 $beta_*(n,t) = -1 + frac(n-2, 2(n-1)) (t-1)$，次临界区域在 $n<=2$ 时为全区域，在 $n>=3$ 时由 $p(x) < 3 + frac(2, n-2)$ 刻画。

#definition[归一化 $p(x)$-Laplace 算子][设 $E$ 为有限维实内积空间，$p>1$。归一化 $p$-Laplace 算子为
$ -Delta_p^N v = -Delta v - (p-2) frac(lr(chevron.l D^2 v D v, D v chevron.r), norm(D v)^2) $
在梯度为零处取 Crandall–Lions 的上半连续包络 $F_p^*$ 与下半连续包络 $(F_p)_* = -F_p^*(-q, -X)$；变量指数情形逐点以 $p(x)$ 代入。黏性解为同时为上解与下解的连续函数。]

该算子在 $p>1$ 时退化椭圆，经典 $C^2$ 解必为黏性解。例如 $u(x) = frac(1,2) norm(x)^2$ 是 $bb(R)^2$ 上 $-Delta_3^N u = -3$ 的黏性解。记 $sigma_2(M)$ 为带符号的第二初等对称不变量，则 $sigma_2(M) = frac(1,2)(norm(M)_F^2 - op("tr") M^2)$，并有联系 $sigma_2(D^2 v)$、$norm(D^2 v D v)^2$ 与 $Delta_infinity v Delta v$ 的 Hessian–梯度不等式。同心球上的反向 Hölder 自改进与指数为 $frac(2n, n+1)$ 的向量值 Sobolev–Poincaré 振荡不等式给出所需的先验积分；$sigma_2(D F)$ 的散界型分部积分公式及其 Cauchy–Schwarz 吸收不等式与弱 $L^2$ 连续性使这些估计在弱极限下稳定。

#theorem[正则化方程的可解性与梯度估计][设 $B = B(z,R)$，$epsilon>0$，$p$ 局部有界、Lipschitz 且 $1 < t_- <= p(x) <= t_+$。则方程
$ -Delta v - (p(x)-2) frac(Delta_infinity v, norm(D v)^2 + epsilon) + v = g $
在 $B$ 上有经典解，光滑于 $B$ 且连续到边界；当 $norm(g)_(L^infinity(B)) <= M$ 时，其梯度满足与 $epsilon in (0,1]$ 及球心无关的内部 $L^infinity$ 与 $C^(0,alpha)$ 估计。]

#proof[方程的一致椭圆性给出经典 Dirichlet 可解性；梯度估计由 $sigma_2$ 恒等式、Sobolev–Poincaré 不等式与反向 Hölder 自改进经 Moser 迭代得到。]

相应的 $-Delta_(p(x))^N v + v = h$ 在有界开集上满足黏性比较原理，故边值相同的连续解唯一，而有界性假设是尖锐的。
