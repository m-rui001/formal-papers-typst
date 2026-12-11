== Gamma 函数、误差函数与 Bessel 函数的精细估计

设 $Gamma$ 与 $psi$ 分别为 Euler 的 Gamma 函数及其对数导数，$gamma(a,x)$ 为下不完全 Gamma 函数，$J_nu$、$I_nu$、$K_nu$ 为第一类与修正 Bessel 函数。沿整数位移的 Gamma 比值可写成有限乘积，并在 $sin(pi a) != 0$、$sin(pi b) != 0$ 时满足反射恒等式
$ Gamma(a-n)/Gamma(b-n) = (sin(pi b)/sin(pi a)) Gamma(1-b+n)/Gamma(1-a+n) $；
若 $a+n$、$b+n$ 对一切 $n in bb(N)$ 均不为零，则存在 $C>0$ 使 $norm(Gamma(a+n)/Gamma(b+n)) <= C (1+n)^(op("Re")(a-b))$。qKZ 差分核 $d Gamma(d-c)/Gamma(d+c+1)$ 满足单位位移递推与沿 $bb(Z)$ 的多项式界；由 $(1+abs(n))^(-1-delta)$（$delta>0$）的可和性，qKZ 型函数在多维整数格点上绝对可和。

#theorem[对数凸性与 Hölder 估计][设权 $w_i >= 0$ 且 $sum_i w_i = 1$，$x_i > 0$，则
$ Gamma(sum_i w_i x_i) <= product_i Gamma(x_i)^(w_i) $。
特别地，对共轭指数 $1/p+1/q=1$ 有 $Gamma(s/p+t/q) <= Gamma(s)^(1/p) Gamma(t)^(1/q)$，而对 $q >= 1$、$x > -1$ 有 $Gamma(x/q+1) <= Gamma(x+1)^(1/q)$，等号在 $q=1$ 或 $x=0$ 时成立。]
#proof[对 $log Gamma$ 应用凸函数的有限加权 Jensen 不等式再取指数；共轭情形取两点权 $1/p$、$1/q$，缩放情形再作变量替换。]

Gauss 乘积公式
$ product_(j=0)^(q-1) Gamma(s+j/q) = (2 pi)^((q-1)/2) q^(1/2-q s) Gamma(q s) $
及其三倍公式、中心对称乘积比 $product_(k=1)^q Gamma(k/q)^2/(Gamma((k-x)/q) Gamma((k+x)/q)) = sin(pi x)/(pi x)$，连同有理自变量的多阶乘表示 $Gamma(n+1/p) = Gamma(1/p) (p n-(p-1))!^((p))/p^n$，给出算术自变量上的闭式。竖直线上共轭乘积由双曲函数表出，例如
$ Gamma(1/2+i y) Gamma(1/2-i y) = pi/(cosh(pi y)) $，
$ Gamma(d+1+i y) Gamma(d+1-i y) = (pi y)/(sinh(pi y)) product_(k=1)^d (k^2+y^2) $。

Gauss 的 digamma 定理
$ psi(l/n) = -gamma - log n - (pi/2) cot(pi l/n) + sum_(nu=1)^(n-1) cos(2 pi nu l/n) log(2 sin(pi nu/n)) $
源自有限正弦乘积 $product_(nu=1)^(n-1) 2 sin(pi nu/n) = n$ 与单位圆上对数级数的边界收敛。在 $m>0$、$alpha+m-mu>0$、$alpha+m+mu>0$ 下，双曲正弦比 $e^(-alpha x) sinh(mu x)/sinh(m x)$ 在 $(0,infinity)$ 上可积，其 Laplace 积分由 digamma 值之差表出；余弦比的情形由四个 digamma 值表出，这些条件都是精确的。digamma 本身满足反射公式 $psi(1-x)=psi(x)+pi cot(pi x)$ 与倍元公式 $psi(2x)=(psi(x)+psi(x+1/2))/2+log 2$，三倍公式 $3 psi(3x)=psi(x)+psi(x+1/3)+psi(x+2/3)+3 log 3$ 及其高阶版本由 Gauss 乘积公式求导得到。

Euler 的 Beta 积分与负二项级数给出 Gauss 求和
$ sum_(m=0)^infinity (Gamma(a+m) Gamma(b+m))/(m! Gamma(c+m)) = (Gamma(a) Gamma(b) Gamma(c-a-b))/(Gamma(c-a) Gamma(c-b)) $
（$a,b>0$，$a+b<c$），以及交替的 Chu–Vandermonde 恒等式。记 $F(a,b;c;z)$ 为 Gauss 超几何级数，则终止级数满足 Pfaff 变换，而
$ F(a,b;(a+b+1)/2;1/2) = (Gamma((a+b+1)/2) Gamma(1/2))/(Gamma((a+1)/2) Gamma((b+1)/2)) $。

#theorem[Gamma 商的一致渐近][对 $R >= 0$、$n >= 8+6R^2+2R$ 及 $norm(a),norm(b) <= R$，有
$ norm(Gamma(n+a)/Gamma(n+b)/n^(a-b)-1) <= (16+12R^2+4R)/n $；
在扇形 $abs(op("arg") s) <= pi-delta$（$0<delta<pi$）上一致地有 $Gamma(s+alpha)/(Gamma(s) s^alpha) = 1+alpha(alpha-1)/(2s)+O(norm(s)^(-2))$。]
#proof[前一式由带显式余项的对数 Stirling 展开作差得到；后一式沿单位线段积分二阶 digamma 界，并利用线段保持在扇形内。]

于是 $n^w product_(i=0)^(n-1)(1-w/(i+z))$ 在紧集上一致地以 $O(1/n)$ 的速度收敛到 $Gamma(z)/Gamma(z-w)$。

#theorem[Neuman 双边不等式][对 $a>0$、$x >= 0$，
$ (x^a/a) e^(-a x/(a+1)) <= gamma(a,x) <= (x^a)/(a(a+1)) (1+a e^(-x)) $，
且 $x>0$ 时两端均为严格不等式；特别地 $lim_(x->0^+) gamma(a,x)/(x^a/a) = 1$。]

#definition[广义不完全 Gamma 函数][对 $a,b,c in bb(R)$ 令
$ Gamma(a;b;c) = integral_(max(b,0))^infinity t^(a-1) e^(-t-c/t) dif t $，
并对 $a>0$ 令 $Q(a;b;c) = Gamma(a;b;c)/Gamma(a)$。]

#theorem[Bessel K 表示与可积性][被积函数 $t^(a-1) e^(-t-c/t)$ 在 $(0,infinity)$ 上可积当且仅当 $c>0$，或 $c=0$ 且 $a>0$；此时 $Gamma(a;0;c) = 2 c^(a/2) K_a(2 sqrt(c))$，且 $Gamma(a;b;c)$ 对 $b$、$c$ 均单调不增。]
#proof[在 $b=0$ 处作代换 $t=sqrt(c) e^u$ 化为 $K_a$ 的积分表示；可积性由原点的幂次与无穷远处的指数衰减决定。]

缩放 Gaussian 矩为 $integral_(-infinity)^infinity e^(-n u^2) u^(2j) dif u = Gamma(j+1/2)/n^(j+1/2)$（$n>0$），奇数阶矩为零；尾部矩 $I_(j,delta)(n) = integral_delta^infinity e^(-n u^2) u^(2j) dif u$ 满足分部积分递推，并在 $j <= n$、$1/(2delta) <= n$ 时有 $I_(j,delta)(n) <= (j delta+1) e^(-n delta^2)$。倾斜 Gaussian 满足 $integral_(-infinity)^infinity e^(a x-c x^2) dif x = sqrt(pi/c) e^(a^2/(4c))$，误差函数的原函数为 $u op("erf") u + e^(-u^2)/sqrt(pi)$，由此得到对称误差函数比 $(op("erf")(u+v)+op("erf")(u-v))/(2 op("erf") u) <= 1$；倒二次核满足 $integral_0^infinity e^(-a^2 u^2-b^2/u^2) dif u = sqrt(pi)/(2a) e^(-2 a b)$。Gudermannian $op("gd")(psi) = op("arctan")(sinh psi)$ 是 $bb(R)$ 到 $(-pi/2,pi/2)$ 的保序同胚，其逆为 $op("arsinh")(tan phi)$。广义 $p$-三角函数由 $op("arcsin")_p (y) = integral_0^y (1-abs(s)^p)^(-1/p) dif s$ 与 $pi_p = 2 pi/(p sin(pi/p))$ 定义，满足 $abs(sin_p x)^p+abs(cos_p x)^p = 1$；幂势余弦是 $C_n''+n C_n^(2n-1)=0$ 的周期解，四分之一周期为 $B(1/(2n),1/2)/(2n)$。

Hadamard 分数阶积分 $integral_a^t (log(t/s))^(sigma-1)/(Gamma(sigma) s) f(s) dif s$ 经 $s=e^x$ 化为 Riemann–Liouville 分数阶积分，并满足分部积分公式；缩放谐振子 $-w''+kappa zeta^2 w = mu w$ 的归一化本征函数为 $w_n(zeta)=kappa^(1/8) h_n(kappa^(1/4) zeta)$，本征值为 $kappa^(1/2)(2n+1)$。沿正实轴旋转的 Bateman 积分给出 $integral_0^infinity t^(gamma-1) e^(-c t e^(i beta)) dif t = Gamma(gamma) c^(-gamma) e^(-i gamma beta)$，在 $-pi/2<beta<pi/2$、$op("Re") gamma>0$ 时成立，临界射线 $beta=pi/2$ 上需 $op("Re") gamma<1$。截断 Gamma-二项系数在整数参数处与通常的二项式系数一致，并在 $b>=1$ 时对 $a$ 凸。三变量 Gauss–Airy 积分有闭式 $e^(a(x+2a^2/3)) op("Ai")(x+a^2)$，且 $integral_(-infinity)^infinity e^(alpha t) op("Ai")(t) dif t = e^(alpha^3/3)$（$alpha>0$）。广义 Marcum Q 函数、Kummer 与 Humbert 级数的 Gamma 加权积分，以及 Böhmer 广义正弦积分的 Stieltjes 表示，给出相应的级数工具。

#theorem[Hankel 渐近的精确余项界][设 $-1/2<nu$，$nu-1/2 <= 2N$，$x>0$，$omega = x-nu pi/2-pi/4$。则
$ abs(J_nu(x)-sqrt(2/(pi x))(cos omega P_N(nu,x)-sin omega Q_N(nu,x))) <= sqrt(2/(pi x)) abs(a_(2N)(nu)) x^(-2N) $，
其中 $P_N$、$Q_N$ 为截断的偶次与奇次 Hankel 多项式，系数由 $a_0(nu)=1$、$a_(k+1)(nu)=a_k(nu)(4nu^2-(2k+1)^2)/(8(k+1))$ 递归给出。]
#proof[在 Watson 振幅积分中把二项式展开截断到 $2N$ 阶并估计余项，再取实部。]

由此 $J_nu(x)=O(x^(-1/2))$，半整数阶时渐近式精确。小自变量处 $J_nu(x)=(x/2)^nu/Gamma(nu+1)+O(x^(nu+2))$；加权平方 $r K_nu(c r)^2$ 在 $(0,infinity)$ 上可积当且仅当 $abs(nu)<1$，而 $I_nu$ 对任何阶都不可积。
