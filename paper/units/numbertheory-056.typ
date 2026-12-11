== 指数和的 van der Corput 方法与有限域特征和

记 $e(t)=exp(2 pi i t)$。估计指数和的第一步是把相位 $g$ 的各阶导数纳入统一的尺度控制：若 $g$ 在 $[B,B+h]$ 上光滑，且对每个 $j>=1$ 与 $x in [B,B+h]$ 有
$ c_1(j) A B^(1-j) <= abs(g^((j))(x)) <= c_2(j) A B^(1-j), $
其中 $c_1(j),c_2(j)>0$ 只依赖 $j$，则称 $g$ 具有光滑导数尺度。更具体地，若存在 $s>0$ 与符号 $sigma$（$sigma=1$ 或 $sigma=-1$），使每个 $g^((p+1))(x)$ 与
$ sigma (-1)^p (product_(i=0)^p (s+i)) A x^(-s-p-1) $
的相对误差不超过 $epsilon$，则称 $g$ 为 $s$-单项式相位。对数函数与分数幂 $x mapsto c x^theta$（$0<theta<1$）都是其例子，常函数则不是；单项式相位自动具有光滑导数尺度，并且可以只追踪有限阶导数。

#definition[指数对][
称 $(kappa,lambda) in [0,1/2] times [1/2,1]$ 为一个指数对，若对每个 $s>0$，存在 $0<epsilon<1/2$ 与常数 $C>0$，使任何满足 $1<=B$、$1<=h<=B$、$A>0$ 的 $s$-单项式相位 $g$ 都满足
$ abs(sum_(B<n<=B+h) e(g(n))) <= C (A^kappa B^(kappa s+lambda) + A^(-1) B^(1-s)). $
]

平凡对 $(0,1)$ 与 van der Corput 对 $(1/2,1/2)$ 都是指数对，后者的证明用到离散的 Kusmin–Landau 不等式与二阶导数判别法。指数对的威力在于它对两种过程封闭。

#theorem[A 过程与 B 过程][
设 $(kappa,lambda)$ 为指数对。则
$ A(kappa,lambda)=lr((frac(kappa,2 kappa+2), frac(kappa+lambda+1,2 kappa+2))) $
仍是指数对；若更有 $lambda>1/2$ 或 $kappa=1/2$，则
$ B(kappa,lambda)=lr((lambda-1/2, kappa+1/2)) $
也是指数对。
]

#proof[
A 过程是 Weyl 差分：把相位换成 $g(x+r)-g(x)$，它仍满足同类型的单项式条件而导数阶数增加一阶，再对差分参数用 Cauchy–Schwarz 不等式。B 过程先作截断的 Poisson 求和，再作定常相位变换：令 $x(y)$ 由 $g'(x(y))=-y$ 确定并令 $psi(y)=g(x(y))+y x(y)$，则 $psi'(y)=x(y)$ 且 $psi^((p+1))=x^((p))$，对偶相位仍为单项式相位，最后用 Abel 分部求和收尾。
]

由此得到一串显式的指数对：$A(1/2,1/2)=(1/6,2/3)$，$B A^2(1/2,1/2)=(2/7,4/7)$，$B A^2 B A^2(1/2,1/2)=(13/40,11/20)$，$B A B A^2 B A^2(1/2,1/2)=(11/53,33/53)$。Bourgain 的解耦结果给出更强的指数对 $(13/84+epsilon,55/84+epsilon)$，其中 $0<epsilon<=29/84$；两端都是锐的，$epsilon>29/84$ 时第一分量超过 $1/2$，$epsilon<=-13/84$ 时第一分量为负。与之平行，van der Corput 的高阶导数判别法指出：若 $f$ 在 $[N,2N]$ 上 $q+2$ 次可微且 $lambda<=|f^((q+2))|<=alpha lambda$，则指数和被一个只含 $N$、$alpha$、$lambda$ 的三项显式表达式控制，其常数可取为与 $q$ 无关的绝对常数；二次与三次相位分别是 $q=0$ 与 $q=1$ 的特例。

#theorem[Huxley–Nair Padé 逼近][
设 $1<=l<=r$。则存在整系数多项式
$ P_(r,l)(X)=sum_(j=0)^(l-1) binom(r-l+j,j) binom(2l-2-j,l-1-j) X^j, $
$ Q_(r,l)(X)=sum_(m=0)^(l-1) (-1)^m binom(r+l-1,m) binom(2l-2-m,l-1-m) X^m, $
二者的次数恰为 $l-1$，并且
$ X^(2l-1) divides P_(r,l)(X)(1-X)^r-Q_(r,l)(X). $
]

把 $P,Q$ 作 $l-1$ 次齐次化 $P^*(a,b)=b^(l-1)P(a/b)$ 后，步差多项式
$ P^*(a+b,d)Q^*(b,d-a)n_2-P^*(b,d-a)Q^*(a+b,d)n_1 $
的次数不超过 $2l-2$，而 $X^(2l-2)$ 的系数为 $op("lc")(P)op("lc")(Q)(n_2-n_1)$；故当 $n_1!=n_2$ 时它非零，相应的齐次比例方程在任何有限整数集上至多对 $2l-2$ 个 $b$ 成立。在实轴上还有定量误差 $abs(P_(r,l)(x)(1-x)^r-Q_(r,l)(x))<=C abs(x)^(2l-1)$（$abs(x)<=1$）。

#theorem[二次 Fresnel 积分的渐近][
对 $R>0$ 有
$ norm(integral_(-R)^R exp(i pi u^2) dif u - frac(1+i,sqrt(2))) <= frac(1,pi R)+frac(1,pi^2 R^3). $
特别地，当 $R->infinity$ 时该积分趋于 $(1+i)/sqrt(2)$；而对任意 $a<b$ 都有 $norm(integral_a^b exp(i pi u^2) dif u)<=3$。
]

#proof[
作代换 $y=sqrt(pi)u$ 化为未归一化的 Fresnel 尾函数，再用分部积分估计尾项；共轭情形与远离原点的尾积分同理。
]

在同时 Waring 问题中，相应的区域是 $bb(R)^n$ 中的比率锥
$ U(i_0,a,b)=lr({ s in bb(R)^n | s_0>i_0, a_k s_0^(k+2)<s_(k+1)<b_k s_0^(k+2) }). $
它是开集，当 $i_0>=0$ 且 $a_k>0$ 时其中每点坐标全正，并在加权伸缩 $s_n mapsto c^(n+1)s_n$（$c>=1$）下不变；$i_0>=0$ 时它非空当且仅当对所有 $k$ 有 $a_k<b_k$，此时存在显式的多项式映射把 $bb(R)^d_(>=0)$ 送入其中；Newton 幂和映射与对称幂和多项式相容，并把上述锥的成员关系保持到伸缩后的输入上。

现在转向有限域。设 $F$ 为 $q$ 元有限域，$chi$ 为乘法特征，$psi$ 为非平凡加性特征。若 $chi$ 的阶为 $e$，且 $f in F[X]$ 在代数闭包中不是 $e$ 次幂，则 Weil 的界给出
$ norm(sum_(x in F) chi(f(x)))<=(op("deg") f-1) sqrt(q); $
把 $f$ 换成加性相位 $g$（$op("char")F$ 不整除 $op("deg")g$）或混合权 $chi(f(x))psi(g(x))$，同样得到 $sqrt(q)$ 量级的界，Carlitz–Uchiyama 界是前者的多项式形式。对乘法子群 $G subset F^times$，Konyagin 的界用四阶矩正交性与差表示数控制 $norm(sum_(g in G) psi(g))^8$，并可平移到非零乘法平移的特征。

#theorem[Hua 的完全三次指数和界][
设 $S(q;u,v)=sum_(n=1)^q e((u n^3+v n)/q)$。若 $q>=1$ 且 $op("gcd")(q,abs(u))=1$，则对每个 $epsilon>0$ 有
$ norm(S(q;u,v))<=C_(epsilon/3)^3 q^(1/2+epsilon) op("gcd")(q,abs(v)). $
]

#proof[
中国剩余定理给出 $S(q_1 q_2;u,v)=S(q_1;u q_2^2,v) S(q_2;u q_1^2,v)$，故可化为素数幂模。素数模的情形由单变量 Laurent 多项式的 Bombieri–Weil 界给出 $norm(S(p;u,v))<=4sqrt(p)$（$p divides.not u$），素数幂情形用 Hua 的估计 $norm(S(p^l;u,v))<=8 p^(l/2) op("gcd")(p^l,v)$，再按素因子个数吸收 $epsilon$。
]

在函数域 $K/k$ 上，设 $x$ 的极点构成有限集 $S$，极点阶 $m_P$ 与特征互素。Artin–Schreier 覆盖 $E=K(y)$（$y^p-y=x$）的 zeta 多项式分解为
$ L_(E/k)(T)=L_(K/k)(T) product_(a in bb(F)_p^times) L(K,psi_a,T), $
其系数是关于避开 $S$ 的 $n$ 次有效除子的特征和；当 $n>2g(K)-2+sum_(P in S)(m_P+1)op("deg")P$ 时系数消失，由此得到 Bombieri–Weil 型的平方根界。乘法特征一侧则由 Kummer 覆盖承担。

#theorem[混合有理特征和的平方根界][
设 $psi_1,psi_2$ 为 $F^times$ 上的乘法特征。若 $psi_2!=1$，则
$ norm(sum_(x in F^times) psi_1(x) psi_2(x+x^(-1)))<=cases(sqrt(q) & "若" op("char")F=2, 2sqrt(q) & "否则"). $
若更有加性特征 $chi!=1$ 且 $u!=0$，则混合和 $sum_(x in F^times) psi_1(x)psi_2(x+x^(-1))chi(u x+v x^(-1))$ 在 $v=0$ 时不超过 $3sqrt(q)$，在 $v!=0$ 时不超过 $4sqrt(q)$；特征为 $2$ 时这两个界分别降为 $2sqrt(q)$ 与 $3sqrt(q)$。
]

#proof[
取 Kummer 覆盖 $K=F(X)[Y]/(Y^d-X^(c_1-c_2)(X^2+1)^(c_2))$，其中 $d$ 为 $eta$ 的阶，$psi_i=eta^(c_i)$。当 $d divides q-1$ 且 $op("gcd")(d,c_1,c_2)=1$ 时该多项式不可约且常数域恰为 $F$，于是特征和成为覆盖上适当除子的迹和，可用曲线的 Riemann 猜想；混合情形再叠加 Artin–Schreier 扩张。
]

同一类思想也体现在多项式环 $F[X]$ 上的形式 $L$-级数中。记 $cal(M)_n$ 为 $n$ 次首一多项式，权 $w$ 的级数为 $L_w(T)=sum_(n>=0)(sum_(g in cal(M)_n) w(g))T^n$；若 $w$ 完全乘法且 $w(1)=1$，则 $L_w$ 等于其不可约因子迹序列的对数导数展开，即一个形式 Euler 乘积。对混合权
$ w(g)=chi((-1)^(op("deg")g) product_(a in A) g(a)) e_p(-b g_(op("deg")g-1)), $
若 $chi!=1$ 且 $A$ 非空，则 $n>|A|$ 时第 $n$ 个系数为零，$b=0$ 时 $n=|A|$ 的系数亦为零；多个特征的情形与此相同。对更一般的权 $chi((-1)^(op("deg")h)h(0))psi(g(h))$，$n>op("deg")g$ 的系数消失；而对有理权 $psi_1(x)psi_2(x+x^(-1))chi(u x+v x^(-1))$，级数是次数至多 $4$ 的多项式，特征为 $2$ 时至多为 $3$。若 $P(0)=1$、$op("deg")P<=M$，且所有倒数根的模不超过 $B$，则 $norm([T^1]P)<=M B$。

最后，Karatsuba 的对角同余定理断言：若 $k>=1$，素数 $p>=9k^2$，$m>4k log k$，则对任意 $b_0,dots,b_(k-1) in bb(Z)/p bb(Z)$，方程组 $sum_(i=1)^m x_i^(j+1)=b_j$（$0<=j<k$）有解。在分圆类方面，设 $r$ 为 $F^times$ 的原根，$lambda divides q-1$，则 $C_gamma=r^gamma(F^times)^lambda$ 构成 $F^times$ 的分划。Buratti–Pasotti 的界指出：若 $t^2 lambda^(2t)<q$，则对互异的平移 $c_1,dots,c_t$ 与任意类指标，$lr({x in F | x-c_i in C_(gamma_i), 1<=i<=t})$ 非空；若更有 $t>=2$ 或 $lambda>=3$，其基数大于 $2lambda^(t-1)$。
