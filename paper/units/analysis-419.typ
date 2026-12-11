== 超几何函数：级数、变换与求和

对 $a in bb(C)$ 与 $n in bb(N)$，记上升阶乘 $(a)_n = product_(k=0)^(n-1) (a+k)$，并约定 $(a)_0 = 1$。它满足分裂公式 $(a)_(m+n) = (a)_m (a+m)_n$、递推公式 $(a)_(n+1) = a (a+1)_n$ 与反射公式 $(1-a-n)_n = (-1)^n (a)_n$；在特征零的域中还有 $(-m)_k / k! = (-1)^k binom(m, k)$。以 $theta = z dif/(dif z)$ 记 Euler 微分算子，则多项式算子 $P(theta)$ 可逐项作用于幂级数：若 $g(z) = sum_(n>=0) c_n z^n$，则 $P(theta) g = sum_(n>=0) P(n) c_n z^n$，并且 $P(theta)(z^c g) = z^c P(theta+c) g$。

#definition[广义超几何级数][设 $p, q in bb(N)$，上参数 $a_1, dots, a_p$ 与下参数 $b_1, dots, b_q$ 为复数，且每个 $b_j$ 都不是非正整数。称
$ sum_(n=0)^infinity frac(product_(i=1)^p (a_i)_n, product_(j=1)^q (b_j)_n n!) z^n $
为广义超几何级数，记作 $""_p F_q (a_1, dots, a_p; b_1, dots, b_q; z)$。当 $p=2$、$q=1$ 时即 Gauss 超几何函数 $""_2 F_1$。]

收敛性由参数的个数决定：若 $p < q+1$，级数在整个复平面上收敛；若 $p = q+1$，收敛半径为 $1$，且当 $op("Re")(sum_j b_j - sum_i a_i) > 0$ 时在 $z=1$ 处绝对收敛；若 $p > q+1$ 且没有上参数是非正整数，则在任何 $z != 0$ 处发散。若某个上参数等于 $-m$，级数退化为次数不超过 $m$ 的多项式并且是整函数；上下参数相同且相应 Pochhammer 因子非零时可以约去。超几何级数满足微分方程 $product_(j=1)^q (theta+b_j-1) y = z product_(i=1)^p (theta+a_i) y$。在 $z=0$ 附近，相应于指数 $1-b_j$ 的局部解形如 $z^(1-b_j)$ 乘以一个参数平移后的超几何级数；当各指数两两之差都不是整数时这些局部解线性无关。相应的单值化特征多项式以 $exp(2 pi i a_i)$ 为根，两个这样的多项式互素当且仅当没有差 $a_i - b_j$ 是整数。

#theorem[Euler 积分表示与解析延拓][设 $op("Re") b > 0$ 且 $op("Re")(c-b) > 0$。则
$ F(a,b;c;z) = frac(Gamma(c), Gamma(b) Gamma(c-b)) integral_0^1 t^(b-1) (1-t)^(c-b-1) (1-z t)^(-a) dif t $
在割平面 $bb(C) without [1, infinity)$ 上全纯，在单位圆盘上与 $""_2 F_1$ 的幂级数一致；特别地，它在实轴上把 $""_2 F_1$ 延拓到 $x<1$，并满足求导公式 $dif/(dif x) _2 F_1 (a,b;c;x) = frac(a b, c) _2 F_1 (a+1,b+1;c+1;x)$。]

#proof[在 $|z|<1$ 上把 $(1-z t)^(-a)$ 展开成二项级数并逐项积分，利用 Beta 函数的递推 $B(b+n, c-b) = frac((b)_n, (c)_n) B(b,c-b)$ 即得幂级数。全纯性由被积函数对 $z$ 的局部一致可微性给出，恒等定理保证它与幂级数在整个割平面上相等。]

#theorem[Gauss 函数的变换与求和][设对一切 $n in bb(N)$ 有 $c+n != 0$。在 $|z|<1$ 上有 Euler 变换
$ ""_2 F_1 (a,b;c;z) = (1-z)^(c-a-b) _2 F_1 (c-a, c-b; c; z) $，
而当 $abs(z/(z-1)) < 1$ 时有 Pfaff 变换
$ ""_2 F_1 (a,b;c;z) = (1-z)^(-a) _2 F_1 (a, c-b; c; z/(z-1)) $。
若此外 $op("Re")(c-a-b) > 0$，则
$ ""_2 F_1 (a,b;c;1) = frac(Gamma(c) Gamma(c-a-b), Gamma(c-a) Gamma(c-b)) $。]

#proof[Euler 变换由积分表示中的变量替换得到，Pfaff 变换是 Euler 变换与上下参数对称性的组合。Gauss 求和是 Euler 积分在 $z=1$ 处的 Beta 积分值；条件 $op("Re")(c-a-b)>0$ 是精确的，在边界情形 $(a,b,c)=(1,1,2)$ 级数退化为调和级数而发散。在 $x in (0,1)$ 上，若 $c-a-b$ 不是整数，同一积分表示还给出 $""_2 F_1$ 在 $z=1$ 附近的两支局部解之间的连接公式。]

#definition[Appell 函数][设 $alpha, beta, beta', gamma in bb(C)$。Appell 第一函数为
$ F_1 (alpha; beta, beta'; gamma; x, y) = sum_(m,n>=0) frac((alpha)_(m+n) (beta)_m (beta')_n, (gamma)_(m+n) m! n!) x^m y^n $，
它在双单位圆盘 $abs(x)<1$、$abs(y)<1$ 上绝对收敛。Appell 第四函数为
$ F_4 (a,b; c_1,c_2; x,y) = sum_(m,n>=0) frac((a)_(m+n) (b)_(m+n), (c_1)_m (c_2)_n m! n!) x^m y^n $，
其绝对收敛域为 $sqrt(abs(x)) + sqrt(abs(y)) < 1$。两者都是 Kampé de Fériet 双变量级数的特例。]

#theorem[$F_1$ 的积分表示、约化与边界值][设 $0 < op("Re") alpha < op("Re") gamma$，且 $abs(x)<1$、$abs(y)<1$。则
$ F_1 (alpha; beta, beta'; gamma; x, y) = frac(Gamma(gamma), Gamma(alpha) Gamma(gamma-alpha)) integral_0^1 t^(alpha-1) (1-t)^(gamma-alpha-1) (1-x t)^(-beta) (1-y t)^(-beta') dif t $。
当 $y=0$ 时它化为 $""_2 F_1 (alpha, beta; gamma; x)$；沿对角线 $y=x$ 时化为 $""_2 F_1 (alpha, beta+beta'; gamma; x)$，特别地在 $gamma = beta+beta'$ 时等于 $(1-x)^(-alpha)$。若 $op("Re")(gamma-alpha-beta') > 0$，则
$ F_1 (alpha; beta, beta'; gamma; x, 1) = frac(Gamma(gamma) Gamma(gamma-alpha-beta'), Gamma(gamma-alpha) Gamma(gamma-beta')) _2 F_1 (alpha, beta; gamma-beta'; x) $。]

#proof[积分表示由二项级数展开后交换求和与积分得到，约化公式来自 Pochhammer 符号的分裂公式。边界值由控制收敛定理令 $y -> 1$ 得到，再在 $x=1$ 处使用 Gauss 求和即得 $F_1$ 在 $(1,1)$ 处的闭式。]

#theorem[经典求和公式][在特征零的域上，Pfaff–Saalschütz 公式给出
$ ""_3 F_2 (-n, A, B; E, 1+A+B-E-n; 1) = frac((E-A)_n (E-B)_n, (E)_n (E-A-B)_n) $。
若 $op("Re")(1+a-b-c-d) > 0$ 且下参数都不是非正整数，Dougall 的非终止 $""_5 F_4 (1)$ 求和把该级数表示为 $Gamma(1+a-b-c-d)$ 与若干 $Gamma$ 因子之比的闭式。设 $q != 0$，基本超几何级数的终止 q-Chu–Vandermonde 公式为
$ ""_2 phi_1 (q^(-m), a; c; q, q) = a^m frac((c/a; q)_m, (c; q)_m) $。]

#proof[Pfaff–Saalschütz 公式由相邻参数递推逐次降低上参数 $-n$ 并归纳得到。Dougall 公式先对 Gamma 正则化的级数作绝对收敛估计，再利用有界右半平面上的全纯函数唯一性定理取极限。q-Chu–Vandermonde 公式是对 $m$ 的归纳，其经典极限 $q -> 1^-$ 由 $frac((q^Y; q)_j, (1-q)^j) -> (Y)_j$ 给出。]

在上述框架之外，还有若干结构性结论。终止的 $""_2 F_1$ 可以去掉分母写成无奇点的多项式，在下参数取非正整数时仍然有定义，并可表示为两个二项级数乘积的系数。复 Gamma 配对 $frac(Gamma((n+i x)/2), Gamma(1+(n-i x)/2))$ 满足指标反号、变量反射与差分方程，其留数与 Stirling 型估计是 de Branges–Wilson 型积分求值的基础。合流超几何函数 $""_0 F_1$ 与 Bessel 函数、$""_1 F_1$ 与 Tricomi 函数 $U$ 分别满足相应的二阶微分方程，并具有大参数渐近 $z^a U(a,b,z) -> 1$。最后，Wendland 径向基函数所对应的 $""_1 F_2$ 级数可展开为 Bessel 函数平方的正系数级数，因而在整条实轴上非负。
