== 特殊函数的积分表示、单调性与渐近展开

形式幂级数 $"artanh"(T) = sum_(k>=0) frac(T^(2k+1), 2k+1)$ 满足 $(1-T^2) frac(dif, dif T) "artanh"(T) = 1$。由生成函数 $frac(1,2) exp(2 X "artanh"(T)) = sum_(n>=0) g_n(X) T^n$ 得到的 Mittag–Leffler 多项式满足 $g_n(-X)=(-1)^n g_n(X)$，且对 $n>=1$ 有 $g_n(0)=0$、$g_n(1)=1$；Bateman 归一化取 $M_n = 2 n! g_n$。

#definition[超几何型级数与 Mittag–Leffler 函数][
记 $(a)_n = product_(j=0)^(n-1) (a+j)$，并以 $frac(product_i (a_i)_k, product_j (b_j)_k) frac(z^k, k!)$ 为第 $k$ 项定义广义超几何级数。称
$ E_(alpha,beta)(z) = sum_(k>=0) frac(z^k, "Gamma"(alpha k+beta)) $
为双参数 Mittag–Leffler 函数，$E_alpha = E_(alpha,1)$；称
$ E_(alpha,beta)^gamma(z) = sum_(k>=0) frac((gamma)_k z^k, k! "Gamma"(alpha k+beta)) $
为 Prabhakar 函数；多对数函数为 $"Li"_s(z) = sum_(n>=1) frac(z^n, n^s)$。
]

对多指标 $a=(a_1,dots,a_n)$ 与 $z in bb(C)^n$，多变量 Mittag–Leffler 函数为
$ E_(a,b)(z) = sum_(k>=0) sum_(l in bb(N)^n, abs(l)=k) frac(k!, product_i l_i!) frac(product_i z_i^(l_i), "Gamma"(b + sum_i a_i l_i)) $。
它满足 $E_(a,b)(0)=1/"Gamma"(b)$，单变量时退化为 $E_(a_1,b)$，尾坐标为零时可删去该坐标，且 $E_((1,dots,1),1)(z)=exp(sum_i z_i)$。当 $a_i>0$ 时该级数在 $bb(R)^n$ 上绝对收敛并连续，在 $[0,infinity)^n$ 上严格为正。

#theorem[多变量 Mittag–Leffler 函数的单侧 Laplace 变换][
设 $a_i>0$、$b>0$、$s>0$ 且 $sum_i abs(c_i) s^(-a_i) < 1$。则核 $t |-> e^(-s t) t^(b-1) E_(a,b)(c_1 t^(a_1), dots, c_n t^(a_n))$ 在 $(0,infinity)$ 上可积，且
$ integral_0^infinity e^(-s t) t^(b-1) E_(a,b)(c_1 t^(a_1), dots, c_n t^(a_n)) dif t = frac(1, s^b - sum_i c_i s^(b-a_i)) $。
]

#proof[逐项积分，第 $l$ 项由 $integral_0^infinity e^(-s t) t^(beta-1) dif t = "Gamma"(beta) s^(-beta)$ 给出；条件 $sum_i abs(c_i) s^(-a_i)<1$ 保证绝对收敛，因而可交换求和与积分，余下的是多指标几何级数。该条件不可放宽：取 $a=(1,1)$、$b=1$、$c=(1,1)$、$s=1$ 时核不可积。]

单变量情形中 $alpha E_alpha'(x)=E_(alpha,alpha)(x)$，而 $frac(dif^n, dif x^n) E_(alpha,beta)^gamma(x) = (gamma)_n E_(alpha,beta+n alpha)^(gamma+n)(x)$。正半轴上还有 Stieltjes 型谱表示
$ E_(beta,1)(t^beta) = frac(1,beta) e^t - integral_0^infinity e^(-t r) K_beta(r) dif r $，
其中 $K_beta(r)=frac(sin(pi beta),pi) frac(r^(beta-1), r^(2 beta)-2 r^beta cos(pi beta)+1)$ 在 $0<beta<1$ 时非负可积。

#theorem[完全单调性与衰减估计][
若 $0<alpha<=1$，则 $x |-> E_alpha(-x)$ 在 $[0,infinity)$ 上完全单调。更一般地，若 $0<alpha<=1$、$gamma>0$ 且 $alpha gamma<=beta$，则 $x |-> E_(alpha,beta)^gamma(-x)$ 在 $[0,infinity)$ 上完全单调，并且
$ 0 < E_(alpha,beta)^gamma(-x) <= beta e (1+x)^(-gamma) $。
若 $0<alpha<2$ 且 $beta in bb(R)$，则存在 $C>0$ 使 $abs(E_(alpha,beta)(-xi)) <= C/(1+xi)$ 对一切 $xi>=0$ 成立。
]

#proof[完全单调性来自把函数写成某个正测度的 Laplace 变换，扇形衰减则由 Hankel 围道表示沿负实轴积分得到。条件 $alpha gamma<=beta$ 不可去：$E_(1,1)^2(-2)=-e^(-2)<0$；衰减界在 $alpha=2$ 处失效，因为 $E_(2,1)(-(2 pi n)^2)=1$。]

多伽马函数是双伽马函数的迭代导数 $psi^((m))(z)=frac(dif^m, dif z^m) psi(z)$，在 $bb(C) without (-bb(N))$ 上全纯，满足 Hurwitz 部分分式展开 $psi^((m))(z)=sum_(k>=0) frac((-1)^(m+1) m!, (z+k)^(m+1))$（$m>=1$）以及移位递推、倍元公式与三角伽马的 Euler 反射公式。Nörlund 反阶乘级数给出
$ psi(z+h)-psi(z) = sum_(n>=0) frac((-1)^n product_(j=0)^n (h-j), (n+1) product_(j=0)^n (z+j)) $，
在 $z in.not -bb(N)$ 且 $op("Re")(z+h)>0$ 时绝对收敛，逐项求导即得 $psi^((1))$ 与 $psi^((2))$ 的相应级数。

#lemma[Gamma 型积分与振荡积分][
若 $alpha>0$ 且 $op("Re") z>0$，则
$ integral_0^infinity e^(-z u) u^(alpha-1) dif u = "Gamma"(alpha) z^(-alpha) $。
若 $0<alpha<1$ 且 $R>0$，则
$ norm(integral_0^R e^(i u) u^(alpha-1) dif u - e^(i pi alpha/2) "Gamma"(alpha)) <= 2 R^(alpha-1) $。
]

#proof[第一式是半平面上的复 Laplace 变换。第二式把尾积分分部积分，被积函数导数的界给出 $2 R^(alpha-1)$，从而也得到 $R->infinity$ 时的极限。]

以单项式代换 $u=c t^N$ 化归，可得 $integral_0^epsilon e^(i c t^N) dif t = frac(1,N) c^(-1/N) "Gamma"(1/N) e^(i pi/(2N)) + O((c epsilon^N)^(1/N-1))$；取 $N=2$、$c=1$ 即得 Fresnel 积分的主项 $frac(sqrt(pi),2) e^(i pi/4)$。Weber 抛物柱函数
$ D_p(z) = frac(e^(-z^2/4), "Gamma"(-p)) integral_0^infinity t^(-p-1) e^(-z t - t^2/2) dif t $
在 $p<0$ 时严格为正并满足 $D_p''(z) + (p + 1/2 - z^2/4) D_p(z)=0$；$D_p(z)$ 与 $D_p(-z)$ 的 Wronskian 恒正，故二者张成解空间。周期柱面核的镜像和可求和为
$ sum_(n in bb(Z)) frac(1, r^2+(w-2 pi n R)^2) = frac(1, 2 R r) frac(sinh(r/R), cosh(r/R)-cos(w/R)) $，
其平方具有双边 Poisson–Fourier 展开。分数阶积分 $I_(a^+)^alpha f(x)=frac(1, "Gamma"(alpha)) integral_a^x (x-t)^(alpha-1) f(t) dif t$ 满足半群律，其与 Caputo 导数的关系由 $I^alpha ({}^C D^alpha f)(x)=f(x)-f(a)$ 给出。

#theorem[多对数函数的积分表示与奇点展开][
设 $op("Re") alpha>0$。积分
$ B_alpha(z) = frac(1, "Gamma"(alpha)) integral_0^infinity t^(alpha-1) frac(z, e^t - z) dif t $
在割平面 $bb(C) without [1,infinity)$ 上全纯，在单位圆盘上等于 $"Li"_alpha(z)$，并在 $op("Re") alpha>1$ 时于 $z=1$ 取值 $"zeta"(alpha)$。对正整数 $n$、$op("Re") mu<0$ 与 $norm(mu)<2 pi$，
$ "Li"_n(e^mu) = frac(mu^(n-1), (n-1)!) (H_(n-1) - log(-mu)) + sum_(k>=0, k != n-1) frac("zeta"(n-k), k!) mu^k $。
]

#proof[可积性由 $t->0$ 与 $t->infinity$ 处的幂级数估计给出，局部一致收敛保证全纯性；单位圆盘上逐项展开 $z/(e^t-z)$ 再积分。奇点展开由去掉极点项的正则化 zeta 幂级数逐项求导得到，该级数在 $norm(mu)<2 pi$ 内收敛。]

实变量情形中 $"Li"_s$ 在 $[0,1)$ 上严格递增，关于权重 $s$ 严格递减，并满足径向积分 $integral_0^z frac("Li"_s(t), t) dif t = "Li"_(s+1)(z)$；$s<=1$ 时 $z->1^-$ 发散，$s>1$ 时收敛到 $"zeta"(s)$，而 $s<1$ 时 $"Li"_s(z) tilde.eq "Gamma"(1-s)(-log z)^(s-1)$。

#remark[相关的核与恒等式][
Ornstein–Uhlenbeck 热核关于起点与终点对称，满足 Chapman–Kolmogorov 恒等式，并以精确的指数率压缩 $W_p$ 距离。实不变的 Weierstrass 函数在实轴上取实值并满足实加法定理。修正 Struve 函数在负半整数阶退化为修正 Bessel 函数 $L_(-n-1/2)(x)=I_(n+1/2)(x)$，且 $L_0(x)=frac(4,pi) sum_(k>=0) frac((-1)^k, 2k+1) I_(2k+1)(x)$。修正球 Bessel 函数满足 $integral_(-1)^1 e^(z x) P_n(x) dif x = 2 i_n^((1))(z)$。Riesz–Mellin 核常数给出 $integral_0^infinity frac(1-cos s, s^(1+alpha)) dif s = frac(1, 2 C_alpha)$，而 $sum_(m in bb(Z)) "sinc"(z+m pi)^2=1$。奇数二项式展开可化归为 Gauss 超几何级数，Racah 多项式则是二次格点上的终止超几何级数。
]
