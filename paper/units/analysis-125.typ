== 非谐指数族、Dirichlet–Jordan 判别与 Bessel 型积分

对 $T>0$ 与 $mu in bb(R)$，记 $e_mu(t)=exp(-i mu t)$，并把它看作 $L^2([0,T],bb(C))$ 中的元素，其范数平方等于 $T$。若 $(mu_i)$ 是 $delta$-分离的，则任意有限和满足一致的合成估计：令 $L=2T+4pi/delta$，有
$ norm(sum_(i in F) c_i e_(mu_i))^2 <= (4 sqrt(2) L)/pi sum_(i in F) abs(c_i)^2. $
因此正的一致间距已保证指数族在每个有限区间上构成 Bessel 族。

#definition[频率间距][设 $(mu_i)_(i in I)$ 为实数族。其一致间距为 $gamma_0 = inf_(i != j) abs(mu_i - mu_j)$；其渐近间距为 $gamma = sup_S inf_(i,j in.not S, i != j) abs(mu_i - mu_j)$，其中 $S$ 取遍 $I$ 的有限子集。]

渐近间距不小于一致间距；两者在重新编号下不变，并沿单射指标映射反向单调。一致间距为正的族必为单射，而单射整数值族的一致间距与渐近间距均不小于 $1$。

#theorem[Ingham–Haraux 定理][设 $T>0$，实数族 $(mu_i)$ 的一致间距为正，且其渐近间距 $gamma$ 满足 $2pi<T gamma$。则 $(e_(mu_i))_(i in I)$ 是 $L^2([0,T],bb(C))$ 中的 Riesz 序列。特别地，条件 $2pi<T gamma_0$ 已足够。]

#proof[删去有限个频率后应用经典 Ingham 定理，再把被删去的频率逐个添回；关键步骤是证明新添的指数不属于已有族的闭线性张成，这由一致间距与一个定量的线性无关性引理给出。]

设 $H_(T,mu)$ 为指数族的闭线性张成。在上述条件下，$H_(T,mu)$ 中存在唯一的双正交族 $(q_i)$，满足 $chevron.l q_i, e_(mu_j) chevron.r = delta_(i j)$；它本身是 Riesz 序列，范数一致有界，并与 $(e_(mu_i))$ 一起构成 $H_(T,mu)$ 的 Riesz 基。条件是尖锐的：整数频率在 $T=pi<2pi$ 时甚至不是极小族，因为偶数频率已经张成稠密子空间；而取 $mu_0=1/2$、$mu_n=n$（$n != 0$）时，一致间距为 $1/2$、渐近间距为 $1$，在 $T=3pi$ 处经典条件失效，上述定理却仍然适用。

定量形式依赖帐篷核 $w(t)=max(1-abs(t),0)$，其 Fourier 变换为 $op("sinc")^2(pi eta)$。对 $delta$-分离的有限频率族，有
$ sum_(j,k in S) op("sinc")^2(pi(xi_j-xi_k)) <= 1+1/(3delta^2). $

#theorem[定量 Ingham 不等式][设 $delta>0$，$(xi_k)_(k in S)$ 为有限 $delta$-分离频率族，$(c_k)$ 为复系数。则对任意 $h in bb(R)$，
$ integral_h^(h+1) norm(sum_(k in S) c_k exp(2 pi i xi_k t))^2 dif t <= 2(1+1/(3delta^2)) sum_(k in S) abs(c_k)^2. $
若 $delta>1$，则反向不等式成立，其常数在 $1<delta<=2$ 时可取 $(pi^2/8)((delta^2-1)/delta^3)$，在 $delta>2$ 时可取 $pi^2/64$。]

#proof[上界由帐篷核的 Fourier 变换展开平方和得到；下界用 Ingham 的余弦窗 $u(eta)=cos(pi eta)$（支集为 $[-1/2,1/2]$）的 Fourier 变换 $W$ 构造变号检验函数 $psi_delta(t)=((delta/2)^2-t^2)abs(W(t))^2$，它在 $abs(zeta)>=1$ 处的 Fourier 变换为零，且全积分为 $(delta^2-1)/8$。]

当 $delta>=1$ 时，上界给出较简的常数 $2(delta+1)/delta$；负指数的相应版本同样成立。亚临界情形是尖锐的：对任意 $0<delta<1$ 与 $C>0$，存在有限 $delta$-分离频率族及非零系数，使任何形如 $C sum_k abs(c_k)^2$ 的一致下界都不成立。

下面转向 Fourier 级数的逐点收敛。设 $f$ 取值于完备赋范空间并在 $[a,b]$ 上有界变差，则 $f$ 在每点都有左右极限；右连续时累计变差在端点附近趋于零，而 $f$ 连续时累计变差在 $[a,b]$ 上连续，子区间上的变差关于区间位置一致地小。逐段 $C^1$、Lipschitz 条件，以及在一点两侧可微且导数有有限单侧极限，都保证有界变差。振荡积分的 Bonnet–Dirichlet 估计表明：若 $g$ 在 $[0,eta]$ 上有界变差，则 $integral_0^eta g(t) sin(omega t)/t dif t$ 被只依赖于 $abs(g(0))$ 与 $g$ 的全变差的常数控制，实值情形可取 $pi+4$。

#theorem[Dirichlet–Jordan 判别][设 $T>0$，$f$ 为周期 $T$ 的可积函数，$x_0 in bb(R)$。若 $f$ 在 $x_0$ 附近有界变差，则对称 Fourier 部分和 $S_N f(x_0)$ 收敛于 $(f(x_0+)+f(x_0-))/2$；若 $f$ 在 $x_0$ 处连续，则收敛于 $f(x_0)$。若 $f$ 连续且在一个周期上有界变差，则 $S_N f$ 一致收敛于 $f$。]

#proof[把部分和与目标值之差写成对称 Dirichlet 积分，余项由正则化的余割函数 $r_T(u)=1/(T sin(pi u/T))-1/(pi u)$（在 $0$ 处取 $0$，在 $[0,T/2]$ 上非负且不超过 $(pi^2/(12T^2))u$）控制，再用 Bonnet–Dirichlet 估计。]

在对称区间 $[-L,L]$ 上，系数为 $a_n=(1/L) integral_(-L)^L f(x)cos(n pi x/L) dif x$（正弦系数类似），部分和为 $S_(L,N)f=a_0/2+sum_(n=1)^N (a_n cos(n pi x/L)+b_n sin(n pi x/L))$。若 $f$ 在 $[-L,L]$ 上连续、有界变差且 $f(-L)=f(L)$，则一致收敛；若端点不等，则一致收敛不可能。典型例子是 $f(x)=x$：其 Fourier 级数在内点收敛于 $x$，在端点 $plus.minus L$ 收敛于跳跃中点 $0$；半周期阶梯函数的级数在跳跃点收敛于 $1/2$。

Kaiser–Bessel 窗给出另一类具有精确 Fourier 变换的紧支光滑权。记 $op("sincSq")(w)=sum_(m>=0)(-1)^m w^m/(2m+1)!$，则 $op("sincSq")(x^2)=op("sinc")(x)$，且 $op("sincSq")(-y^2)=sinh y/y$。

#proposition[Kaiser–Bessel 窗][设 $b>0$、$delta>0$，令 $k_(b,delta)(t)=b/(delta sinh b) I_0(b sqrt(1-(2t/delta-1)^2))$（在 $[0,delta]$ 之外取零）。则 $k_(b,delta)$ 在全直线上可积且积分为 $1$，并且
$ integral_(-infinity)^(infinity) k_(b,delta)(t) exp(i omega t) dif t = b/sinh b exp(i delta omega/2) op("sincSq")((delta omega/2)^2-b^2). $
取 $b=log(1/epsilon)$（$0<epsilon<1$）时，对 $theta>1$ 及满足 $2b/(delta sqrt(1-theta^(-2)))<=abs(omega)$ 的 $omega$，该积分的绝对值不超过 $4 log(1/epsilon) theta epsilon/((1-epsilon^2) delta abs(omega))$，且此界在适当参数下取等。]

#proof[先计算 $integral_(-1)^1 I_0(b sqrt(1-u^2)) exp(i z u) dif u = 2 op("sincSq")(z^2-b^2)$，再作平移与伸缩；高频界由 $op("sincSq")$ 的双曲下界与相应的渐近估计得到。]

由 $k_(b,delta)$ 积分得到的累积函数 $B(t)=integral_0^t k_(b,delta)(tau) dif tau$ 全局连续、单调不减，满足反射恒等式 $B(delta-t)=1-B(t)$，并在 $(0,delta)$ 内实解析。

最后是 Bessel 型函数的积分表示。记 $I_nu$、$J_nu$、$K_nu$ 分别为第一类修正、第一类与第二类修正 Bessel 函数。对 $-1<nu$、$x>=0$ 有 $abs(J_nu(x))<=I_nu(x)$。

#theorem[Gegenbauer–Sonine 积分表示][设 $0<x$，$-1<nu$，且 $nu+3/2<2op("Re")rho$。则
$ integral_0^(infinity) exp(-x cosh t) cosh((nu-rho+1)t) dif t = (2/x)^(rho-1) op("Gamma")(rho) integral_0^(infinity) y^(nu+1) J_nu(x y)(1+y^2)^(-rho) dif y. $
此外，对 $0<x$、$0<t$、$-1<nu$ 有 Weber 积分 $integral_0^(infinity) y^(nu+1) I_nu(x y) exp(-t y^2) dif y = x^nu/(2t)^(nu+1) exp(x^2/(4t))$。]

#proof[用 Schläfli 的 $u$-代换把双曲余弦积分化为带 $exp(-u-x^2/(4u))$ 的积分，再展开并代入 Weber 积分；可积性由 $abs(J_nu)<=I_nu$ 保证。]

Macdonald 函数的 Mellin 变换为 $integral_0^(infinity) K_(i tau)(x) x^(s-1) dif x = 2^(s-2) op("Gamma")((s+i tau)/2) op("Gamma")((s-i tau)/2)$（$op("Re")s>0$），带权版本为 $integral_0^(infinity) exp(-x) K_(i tau)(x) x^(s-1) dif x = 2^(-s) sqrt(pi) op("Gamma")(s+i tau) op("Gamma")(s-i tau)/op("Gamma")(s+1/2)$。由此得到 Ramanujan 积分：对 $op("Re")s>0$ 与 $abs(b)<pi$，
$ integral_0^(infinity) cosh(b tau) op("Gamma")(s+i tau) op("Gamma")(s-i tau) dif tau = (pi op("Gamma")(2s))/2^(2s) cos(b/2)^(-2s), $
其参数导数有相应的闭式；条件 $abs(b)<pi$ 是尖锐的，在 $s=1/2$、$b=pi$ 时被积函数恒等于 $pi$，不可积。

对任意复阶 $nu$ 与 $op("Re")z>0$，Macdonald 函数由 Schläfli 积分 $K_nu(z)=integral_0^(infinity) exp(-z cosh t) cosh(nu t) dif t$ 定义。它关于阶是整函数，关于 $z$ 在右半平面全纯，满足 $K_(-nu)=K_nu$、Schwarz 反射对称与递推 $K_(nu+1)(z)-K_(nu-1)(z)=(2nu/z)K_nu(z)$，并有连接公式 $2 sin(pi nu)K_nu(z)=pi(I_(-nu)(z)-I_nu(z))$。在纯虚阶情形，扇形围道平移给出 $abs(K_(i tau)(x))<=exp(-delta tau)K_0(x cos delta)$，$0<=delta<pi/2$。

加权上确界 $c_nu=sup_(x>=0) sqrt(x) abs(J_nu(x))$ 在 $nu>=-1/2$ 时有限，Szegő 定理给出 $abs(nu)<=1/2$ 时 $c_nu=sqrt(2/pi)$。记 Landau 常数 $b=2^(1/3) sup_t abs("Ai"(t))$（$b>0.67$）与首个负零点常数 $alpha=2^(-1/3) inf lr(\{ t>0 | "Ai"(-t)=0 \})$（$alpha>3/2$），则 Olenko 界为 $c_nu<=b(nu^(1/3)+alpha/nu^(1/3)+(3alpha^2)/(10nu))^(1/2)$（$nu>0$）。在 $nu=1$ 处这由 Nemes 的显式 Hankel 渐近展开得到：$J_nu(z)$ 等于截断的三角级数加上由 $K_nu$ 构成的积分余项，其系数为 $(-1)^n cos(pi nu)/(2^n n! pi) op("Gamma")(n+1/2+nu) op("Gamma")(n+1/2-nu)$，适用于 $abs(nu)<2N-1/2$。
