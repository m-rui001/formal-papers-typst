== 有限域上的 Frobenius 阶与平面函数

#definition[多项式欧拉函数与两种阶][
设 $F=bb(F)_q$ 为有限域，$A$ 为交换 $F$-代数。对非零 $f in F[X]$，令 $phi_q(f)$ 为商环 $F[X]/(f)$ 的单位群基数，并约定 $phi_q(0)=0$。若 $f!=0$ 且 $f(0)!=0$，令 $op("ord")(f)$ 为 $X$ 在该商环中的剩余类的乘法阶，其余情形令其为 $0$。记
$ cal(L)_q(sum_i c_i X^i)=sum_i c_i X^(q^i) $。
设 $Phi_q(a)=a^q$。对 $a in A$，令 $lambda_F(a)$ 为零化理想
$ lr(\{ g in F[X] | g(Phi_q)(a)=0 \}) $
的首一生成元。对多项式 $f$，规定 $f=0$ 时 $lambda_F(f)=0$；若 $f!=0$，则 $lambda_F(f)$ 是 $X$ 在 $F[X]/(f)$ 中的剩余类的 Frobenius 阶，等价地，它是满足 $f divides cal(L)_q(g)$ 的次数最小的首一多项式 $g$。
]

设 $E/F$ 为次数 $n$ 的有限扩张，并以 $phi$ 表示整数欧拉函数。若 $r divides q^n-1$，非零元 $alpha in E$ 称为 $r$-本原的，如果 $op("ord")_E(alpha)=(q^n-1)/r$。若 $k<=n$ 且 $op("deg") lambda_F(alpha)=n-k$，则称 $alpha$ 为 $k$-正规的。若 $m divides q^n-1$，非零元 $alpha$ 称为乘法 $m$-自由的，如果不存在 $d divides m$、$d!=1$ 及 $beta in E$ 使 $beta^d=alpha$。若 $M divides X^n-1$，则加性 $M$-自由元是不存在首一因子 $h divides M$、$h!=1$ 及 $beta in E$ 使 $h(Phi_q)(beta)=alpha$ 的元素。首一不可约多项式 $f$ 的 $k$-正规性 similarly 由 $op("deg") lambda_F(f)=op("deg") f-k$ 定义。

#theorem[阶的运算公式与计数][
对非零 $f$，商环 $F[X]/(f)$ 有 $q^(op("deg") f)$ 个元素。若 $f,g$ 非零且互素，则
$ phi_q(f g)=phi_q(f)phi_q(g) $；若 $p$ 不可约且 $e>=1$，则
$ phi_q(p^e)=q^(e thin op("deg") p)-q^((e-1) thin op("deg") p) $。
对 $f$ 的全部首一因子 $h$ 求和，有
$ sum_(h) phi_q(h)=q^(op("deg") f) $。
当 $f(0)!=0$ 时，
$ f divides X^r-1 <=> op("ord")(f) divides r $。
对非零 $f$，
$ f divides cal(L)_q(g) <=> lambda_F(f) divides g $。
若 $p$ 不可约且 $alpha$ 是其根，则 $lambda_F(p)=lambda_F(alpha)$，并且 $lambda_F(p) divides X^(op("deg") p)-1$。若 $t$ 是满足 $e<=q^t$ 的最小整数，则
$ lambda_F(p^e)=lambda_F(p)X^t $；对互素多项式有
$ lambda_F(f g)=op("lcm")(lambda_F(f),lambda_F(g)) $。
若 $f$ 是 $X^n-1$ 的首一因子，则
$ abs(lr(\{ alpha in E | lambda_F(alpha)=f \}))=phi_q(f) $。
$r$-本原元的个数为 $phi((q^n-1)/r)$，乘法 $m$-自由元的个数为 $phi(m)(q^n-1)/m$，加性 $M$-自由元的个数为 $phi_q(M)q^(n-op("deg") M)$。次数为 $n$ 的首一不可约多项式 $g$ 中满足 $lambda_F(g)=f$ 的个数，在 $f$ 首一且 $op("ord")(f)=n$ 时为 $phi_q(f)/n$，否则为 $0$。此外，$alpha$ 为正规元当且仅当 $lambda_F(alpha)=X^n-1$；正次数 $n$ 的正规多项式也由 $lambda_F(f)=X^n-1$ 刻画。
]

#proof[
以次数小于 $op("deg") f$ 的多项式作代表可得商环基数；中国剩余定理给出 $phi_q$ 的乘法性，不可约幂公式与除数和恒等式则按不可约因子分解得到。阶的整除刻画来自把 $g(Phi_q)$ 作用于剩余类，而不可约幂与互素乘积公式分别由线性化提升的核及中国剩余定理得到。正规基定理使 $E$ 成为循环的 $F[X]$-模，从而阶纤维计数为 $phi_q(f)$；乘法群的循环性给出两类乘法计数，线性算子 $M(Phi_q)$ 的核与像给出加性计数。最后除以不可约多项式的 $n$ 个共轭根，即得给定 Frobenius 阶的不可约多项式个数。
]

#definition[平面函数][
设 $E$ 为加法交换群。称 $f:E->E$ 为平面函数，如果对每个 $epsilon!=0$，差映射
$ D_epsilon f(x)=f(x+epsilon)-f(x) $
均为双射；等价地，规范化差映射 $D_epsilon f(x)-f(epsilon)$ 为双射。多项式称为平面多项式，如果其求值映射为平面函数。
]

平面性对加上常数、加上加法同态以及单位伸缩保持；在有限群上，双射条件可换成单射条件。回到有限扩张 $E/F$，对 $c=(c_0,dots,c_(n-1)) in E^n$ 写
$ L_c(X)=sum_(i=0)^(n-1)c_i X^(q^i) $，
并定义 Dickson 矩阵
$ D(c)=lr((c_(j-i)^(q^i))_(i,j)) $，
其中下标按模 $n$ 计算。若各 $c_i in F$，则 $D(c)$ 退化为循环矩阵。形如
$ f(X)=sum_(0<=i<=j<=n-1)a_(i j)X^(q^i+q^j) $
的多项式称为 $q$-Dembowski–Ostrom 多项式；Frobenius 恒等式给出
$ f(X+epsilon)-f(X)-f(epsilon)=sum_(0<=i<=j<=n-1)a_(i j)(epsilon^(q^j)X^(q^i)+epsilon^(q^i)X^(q^j)) $，
故右端唯一地写成 $L_(c(epsilon))(X)$。

#theorem[Dickson 行列式判别法][
设 $E/F$ 的次数为 $n$。线性化多项式 $L_c$ 置换 $E$ 当且仅当 $op("det") D(c)!=0$。因此，$q$-Dembowski–Ostrom 多项式 $f$ 为平面多项式，当且仅当对每个 $epsilon!=0$ 都有 $op("det") D(c(epsilon))!=0$。当 $n=3$ 且 $a,b,c in F$ 时，三项式 $a x^(q^2)+b x^q+c x$ 在 $E$ 中无非零根，当且仅当
$ a^3+b^3+c^3-3a b c!=0 $。
]

#proof[
取 $F$-基 $alpha_0,dots,alpha_(n-1)$，其 Moore 矩阵非奇异。交织恒等式表明，$D(c)$ 右乘该矩阵后得到以 $L_c(alpha_j)$ 为列的 Moore 矩阵，故 $L_c$ 置换 $E$ 恰对应于 $D(c)$ 非奇异。将此判别法用于每个规范化差映射即得平面性判据；三次情形则是循环矩阵行列式公式的直接应用。
]

特别地，在特征不为 $2$ 的域上，$X^2$ 以及所有首项系数非零的二次多项式均为平面多项式；特征为 $2$ 的域上不存在平面函数。
