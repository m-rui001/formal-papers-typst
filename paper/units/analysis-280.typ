== 周期变指数 $p(t)$-Laplacian 方程与带权径向 Robin 特征值

固定 $T>0$。记 $C_T^1$ 为 $[0,T]$ 上满足 $v(0)=v(T)$ 与 $v'(0)=v'(T)$ 的实值 $C^1$ 函数全体，赋以范数 $norm(v)_1 = norm(v)_infinity + norm(v')_infinity$ 后成为 Banach 空间。常值嵌入 $bb(R) -> C_T^1$ 与在 $0$ 处取值的泛函均为连续线性映射，二者复合给出秩一投影 $P u = u(0)$；每个元素也可由其导函数积分并配以初值得到。

#theorem[Arzelà–Ascoli 型紧性判别][设 $S subset C_T^1$。若初值族 $lr(\{ u(0) | u in S \})$ 有界，导函数族在 $[0,T]$ 上一致有界且等度连续，则 $S$ 的闭包在 $C_T^1$ 中紧。]
#proof[对函数族与其导函数族分别应用 Arzelà–Ascoli 定理，再按 $C^1$ 范数的定义合并即可。]

变指数算子的基本构件是标量 $p$-Laplacian 映射：对 $p>1$ 令 $phi_p(x) = abs(x)^(p-2) x$，并记共轭指数 $p' = p/(p-1)$。

#proposition[标量 $p$-Laplacian 的同胚性][对每个 $p>1$，$phi_p : bb(R) -> bb(R)$ 是奇函数、严格递增且连续，因而是同胚，其逆为 $phi_(p')$；$(p,x) |-> phi_p(x)$ 在 $(1,infinity) times bb(R)$ 上联合连续。若 $1 < p_"min" <= p$ 且 $R >= 1$，则 $abs(phi_p(x)) <= R$ 蕴含 $abs(x) <= R^(1/(p_"min"-1))$，而 $abs(x) >= 1$ 蕴含 $abs(x)^(p_"min"-1) <= abs(phi_p(x))$。]

称 $g(t,x,y)$ 在 $[0,T] times bb(R)^2$ 上为 Carathéodory 函数，若它对几乎处处的 $t$ 关于 $(x,y)$ 连续、关于 $t$ 可测，且在每个有界集上有可积控制函数。此时对 $[0,T]$ 上的连续函数 $u,v$，复合函数 $t |-> g(t,u(t),v(t))$ 几乎处处强可测且可积，相应的 Nemytskii 算子在一致收敛并带一致界时于 $L^1([0,T])$ 中连续。联合连续函数、Carathéodory 函数之和、以及加上 $L^1$ 强迫项与自治连续函数所得的函数都保持这一性质。

记区间平均 $overline(v) = T^(-1) integral_0^T v(t) dif t$ 与零均值部分 $tilde(v) = v - overline(v)$。若 $v$ 在 $[0,T]$ 上绝对连续，则 $abs(tilde(v)(t)) <= integral_0^T abs(v'(s)) dif s$。结合 $L^1$–$L^p$ 型 Hölder 不等式与变指数截断（在 $1 < p_"min" <= p(t)$ 且 $integral_0^T abs(w(t))^(p(t)) dif t <= M$ 时有 $integral_0^T abs(w(t))^(p_"min") dif t <= T+M$），得到零均值 Poincaré–Wirtinger 不等式 $integral_0^T abs(v(t))^p dif t <= T^p integral_0^T abs(v'(t))^p dif t$ 以及逐点嵌入估计 $W^(1,p)([0,T]) arrow.r.hook C([0,T])$。另一个常用的代数事实是：当 $1<p$、$A>=0$、$B>0$ 时，$x^p - A x - B = 0$ 有唯一正根 $R$，且 $x>=0$ 与 $x^p <= A x + B$ 一起蕴含 $x <= R$。

设 $E$ 为实 Banach 空间。连续函数 $y$ 称为非线性 Volterra 积分方程 $y(t) = f(t) + integral_(t_0)^t K(t,s,y(s)) dif s$ 在集合 $I$ 上的解，若该等式对所有 $t in I$ 成立；积分微分初值问题 $y'(t) = f(t,y(t)) + integral_(t_0)^t K(t,s,y(s)) dif s$、$y(t_0)=y_0$ 的解则要求 $y$ 连续、满足初值并在 $I$ 上具有所述导数。

#theorem[积分形式与微分形式的等价][设 $f$ 在 $[t_"min",t_"max"] times u$ 上连续，$K$ 在 $([t_"min",t_"max"] times [t_"min",t_"max"]) times u$ 上连续，$t_0 in [t_"min",t_"max"]$，且 $y$ 在该闭区间上连续并取值于 $u$。则 $y$ 是上述积分微分初值问题的解，当且仅当它是相应 Volterra 积分方程的解。]
#proof[右端关于 $t$ 连续，对它应用微积分基本定理即可在两种形式之间互相转化。]

据此，$T$-周期变指数方程 $(phi_(p(t))(u'(t)))' = g(t,u(t),u'(t))$（其中 $p(0)=p(T)$）的 Carathéodory 周期解可定义为 $C_T^1$ 中使 $t |-> phi_(p(t))(u'(t))$ 在 $[0,T]$ 上绝对连续且等式几乎处处成立的元素，其右端由 Nemytskii 算子 $N_g(u)(t) = g(t,u(t),u'(t))$ 给出。

设 $m>=1$ 为整数，$ell in bb(N)$，$R>0$，$h in C^1([0,R])$。带权径向 Sturm–Liouville 方程为
$ w''(r) + (frac(m-1,r) + h'(r)) w'(r) + (lambda - frac(ell(ell+m-2), r^2)) w(r) = 0 . $
其解要求在 $(0,R]$ 上二阶连续可微、在 $[0,R]$ 上连续可微，并在 $(0,R)$ 上满足方程。方程可写成散度形式
$ (r^(m-1) e^(h(r)) w'(r))' = (frac(ell(ell+m-2), r^2) - lambda) r^(m-1) e^(h(r)) w(r) $。
对两个解，加权 Wronskian 满足
$ (r^(m-1) e^(h(r)) (w_1' w_2 - w_1 w_2'))' = (lambda_2 - lambda_1) r^(m-1) e^(h(r)) w_1 w_2 $，
并可积分到任意 $[a,b] subset [0,R]$；分部积分给出能量恒等式与对 $C^1$ 检验函数的弱双线性恒等式，而对正的 Robin 解及单节面解分别有奇异 Picone 变分不等式。

Frobenius–Volterra–Dyson 构造给出正则因子 $y_lambda in C^1(bb(R)) inter C^2((0,R])$，它满足 $y_lambda(0)=1$、$y_lambda'(0) = -frac(ell h'(0), m+2ell-1)$ 及变换后的方程
$ y''(r) + (frac(m+2ell-1, r) + h'(r)) y'(r) + (frac(ell h'(r), r) + lambda) y(r) = 0 $，
且关于 $(lambda,r)$ 联合连续。令 $w_lambda(r) = r^ell y_lambda(r)$，则它是原方程的解；当 $ell=0$ 时 $w_lambda(0)=1$、$w_lambda'(0)=0$，当 $ell>=1$ 时 $w_lambda(0)=0$。反过来，$ell=0$（或 $ell=1$ 且在 $0$ 处消失）时每个正则解都是 $w_lambda$ 的常数倍。

#proposition[Sturm 比较、振荡与边界比][非平凡解在 $(0,R]$ 上的零点都是单零点。若 $lambda <= 0$，则 $w_lambda$ 在 $(0,R]$ 上为正、$y_lambda$ 在 $[0,R]$ 上为正；对任意 $0<a<b<=R$，当 $lambda$ 充分大时每个解在 $(a,b)$ 内有零点。若 $lambda_1 <= lambda_2$ 且 $w_(lambda_2)$ 在 $(0,b]$ 上为正，则 $w_(lambda_1)$ 在 $(0,b]$ 上为正；若 $lambda_1 < lambda_2$ 且 $w_(lambda_1)$ 在 $(0,b)$ 上为正、$w_(lambda_1)(b)=0$，则 $w_(lambda_2)$ 在 $(0,b)$ 内有零点。只要 $w_lambda$ 在 $(0,b]$ 上为正，边界比 $lambda |-> w_lambda'(b)/w_lambda(b)$ 关于 $lambda$ 严格递减。]
#proof[以上结论分别由加权 Wronskian 恒等式、能量恒等式与 Picone 不等式推出；高频振荡则由 Sturm–Picone 比较得到。]

令 $lambda_D$ 为使 $w_lambda$ 在 $(0,R]$ 上为正的参数集合的上确界。则 $lambda_D > 0$；当 $lambda < lambda_D$ 时 $w_lambda$ 在 $(0,R]$ 上为正，而 $w_(lambda_D)$ 在 $(0,R)$ 上为正、$w_(lambda_D)(R)=0$ 且 $w_(lambda_D)'(R)<0$。边界比在 $(-infinity,lambda_D)$ 上连续且严格递减，并在 $lambda -> lambda_D^(-)$ 时趋于 $-infinity$。

#theorem[第一、第二 Robin 特征对][对任意 $m>=1$、$ell in bb(N)$、$R>0$、$h in C^1([0,R])$ 与 $alpha in bb(R)$，存在第一 Robin 特征值 $mu_1 < lambda_D$ 及在 $(0,R]$ 上严格为正的正则解 $w$，满足 $w'(R) + alpha w(R) = 0$；这样的 $mu_1$ 唯一，满足 Picone 变分不等式，并关于角向次数 $ell$ 严格递增。在 $ell=0$ 时还存在第二特征对 $(tau_2,f)$，其中 $tau_1 < tau_2$，$f$ 在 $(0,R)$ 内恰有一个零点，且开区间 $(tau_1,tau_2)$ 内没有非平凡的 $ell=0$ 阶 Robin 特征函数。]
#proof[当 $lambda$ 充分负时 $w_lambda$ 为正且 $w_lambda'(R)+alpha w_lambda(R)>0$，结合边界比的连续性、严格递减性与在 $lambda_D$ 处的爆破，由介值定理得到 $mu_1$ 及其唯一性；第二特征对则由单节面解的振荡与节点域 Picone 不等式得到。]

#example[单位区间上的解][取 $m=1$、$R=1$、$h=0$、$alpha=0$：常函数 $1$ 对应 $ell=0$、$lambda=0$；$sin(frac(pi r, 2))$ 对应 $ell=1$、$lambda=(pi/2)^2$；$cos(pi r)$ 对应 $ell=0$、$lambda=pi^2$。]
