== 渐近分析：拉普拉斯方法、正则变化与陶伯型定理

设 $0 < A <= 1 <= B$，$c > 1$。记 $S(A,B,c)$ 为所有在 $[0,infinity)$ 上非负、并对一切 $x >= 0$ 与 $x/c <= y <= x$ 满足 $A f(x) <= f(y) <= B f(x)$ 的函数 $f : bb(R) -> bb(R)$ 所成的类。

#definition[O-正则变化][若 $f$ 在 $[x_0,infinity)$ 上非负，且存在上述 $A,B,c$ 使不等式对一切 $x > x_0$ 与 $x/c <= t <= x$ 成立，则称 $f$ 在 $[x_0,infinity)$ 上 O-正则变化；若 $f$ 最终为正且在某个 $[x_0,infinity)$ 上 O-正则变化，则称 $f$ 在 $+infinity$ 处 O-正则变化。]

窗口类对窗口比单调：$1 < c <= d$ 时 $S(A,B,d) subset S(A,B,c)$；反之，任何 $f in S(A,B,c)$ 对预先给定的 $d > 1$ 都属于某个 $S(A',B',d)$。平方及其迭代给出 $S(A,B,c) subset S(A^(2^n),B^(2^n),c^(2^n))$。O-正则变化函数在 $(x_0,infinity)$ 上要么恒正、要么恒为零；可测时，它在任意紧区间上与 $t^q$ 的乘积可积。幂函数 $x |-> x^rho$ 与 $x |-> log x$ 都是 O-正则变化的，而 $x |-> e^x$ 不是。

#theorem[O-正则变化的等价刻画][设 $f$ 最终为正。则以下条件等价：(i) $f$ 在 $+infinity$ 处 O-正则变化；(ii) 存在 $alpha < beta$ 与 $A,B,X > 0$，使 $X <= x <= y$ 时 $B (y/x)^alpha <= f(y)/f(x) <= A (y/x)^beta$；(iii) 对任意 $c_0,c_1 >= 1$ 且其中至少一个大于 $1$，存在 $0 < C_0 <= C_1$ 与 $X > 0$，使 $x > X$ 且 $x/c_0 <= y <= c_1 x$ 时 $C_0 <= f(y)/f(x) <= C_1$；(iv) 上缩放指标 $f^*(lambda) = "limsup"_(x -> infinity) f(lambda x)/f(x)$ 在某个正测度集上有限。若 $f$ 还是 Borel 可测的，则它们还等价于：对一切 $lambda >= 1$，下缩放指标为正而上缩放指标有限。]

#proof[由 Steinhaus 型的尾部有限性定理，$f^*$ 在正测度集上有限即可推出它在某条尾射线上有限；再利用比值不等式的传递性得到多项式界与全体比值的一致界，最后由窗口伸缩回到 O-正则变化。]

阿贝尔方向的情形如下：设 $L$ 为 Borel 可测的慢变化函数，$rho > -1$，$f$ 在 $[0,infinity)$ 上局部可积，且 $f(t) tilde.equiv C t^rho L(t)$。则对每个 $s > 0$ 积分 $integral_0^infinity e^(-s t) f(t) dif t$ 收敛，且当 $s -> 0^+$ 时它渐近等价于 $C Gamma(rho+1) s^(-rho-1) L(s^(-1))$。

#theorem[Hardy–Littlewood–Karamata 定理][设 $f$ 在 $[0,infinity)$ 上局部可积且非负，$t |-> e^(-s t) f(t)$ 对每个 $s > 0$ 可积；设 $L$ 为 Borel 可测的慢变化函数，$rho >= 0$，$C > 0$。则 $integral_0^infinity e^(-s t) f(t) dif t tilde.equiv C Gamma(rho+1) s^(-rho-1) L(s^(-1))$（$s -> 0^+$）当且仅当 $integral_0^t f(u) dif u tilde.equiv C/(rho+1) t^(rho+1) L(t)$（$t -> infinity$）。]

#proof[逆向用阶梯核 $bold(1)_([e^(-1),1])$ 的单侧多项式逼近，其系数和可任意逼近 $sum_j c_j (j+1)^(-rho)$；逼近多项式把积分渐近化为有限和的渐近，再取极限。]

对非负序列 $(a_n)$ 有离散版本：若幂级数在 $(0,1)$ 上收敛且在 $r -> 1^-$ 时与 $C Gamma(rho+1) (1-r)^(-rho-1) L((1-r)^(-1))$ 渐近等价，则 $sum_(n <= N) a_n tilde.equiv C/(rho+1) N^(rho+1) L(N)$。若 $w$ 在 $(0,infinity)$ 上单调或反单调、局部可积且 $beta > 0$，则由 $integral_0^t w tilde.equiv C t^beta L(t)$ 可推出 $w(t) tilde.equiv C beta t^(beta-1) L(t)$，在 $0^+$ 处有以 $L(t^(-1))$ 代替 $L(t)$ 的对偶形式；单调性假设下，拉普拉斯变换的渐近与积分的渐近互为充要条件，$s -> 0^+$ 与 $s -> +infinity$ 两种情形皆然。单调性不可省：存在非负连续函数 $w$，其拉普拉斯变换与 $s^(-1)$ 渐近等价，但 $w(t)$ 不渐近等价于 $1$。

Ingham 定理需要复平面上的信息。记 $Sigma_Delta = lr(\{ z in bb(C) | 0 < "Re" z and abs("Im" z) <= Delta "Re" z \})$。Fejér 核 $K(u) = (sin(u/2)/(u/2))^2$（$K(0)=1$）为偶函数，满足 $0 <= K(u) <= 1$ 与 $K(u) <= 4/u^2$，从而可积，且 $integral_(-infinity)^infinity K(u) dif u = 2 pi$；它有表示 $K(u) = integral_(-1)^1 (1 - abs(v)) e^(i v u) dif v$，并在有界区间上按步长趋于零的黎曼和收敛。

#theorem[Ingham 陶伯型定理][设 $R : bb(N) -> bb(R)$ 非负且单调，$sum_(n=0)^infinity R(n) e^(-n y) < infinity$ 对一切 $y > 0$ 成立。设 $rho,xi > 0$，$tau in bb(R)$，并且对每个 $Delta > 0$，当 $z -> 0$ 时在 $Sigma_Delta$ 中一致地有 $sum_(n=0)^infinity R(n) e^(-n z) tilde.equiv rho z^tau e^(xi/z)$。则 $R(N) tilde.equiv rho xi^((2tau+1)/4)/(2 sqrt(pi)) N^(-(2tau+3)/4) e^(2 sqrt(xi N))$。]

#proof[取 $y_N$ 使指数在 $N$ 附近达到峰值，对 Fejér 平滑后的级数用控制收敛；扇形上的一致渐近保证余项可忽略，而平滑核的黎曼和趋于高斯积分。]

仅在实轴上的渐近不够。序列 $R(n) = e^(2 floor(sqrt(n))) + 1 - 2^(-n)$ 非负且严格递增，其幂级数在 $abs(r) < 1$ 时收敛、在 $abs(r) >= 1$ 时发散，并且 $sum_(n=0)^infinity R(n) e^(-n y) tilde.equiv (1 - e^(-2)) sqrt(pi) y^(-3/2) e^(1/y)$（$y -> 0^+$），但它不具有定理中的渐近等价。

#theorem[Wright 圆法][设 $F(q) = sum_(n=0)^infinity c_n q^n$ 在 $abs(q) < 1$ 内收敛，且在 $z = 0$ 附近的 Stolz 扇形内有 $F(e^(-z)) = z^(-1) e^(A/z) L(z)$，其中 $A > 0$，$L$ 在该扇形内具有渐近展开 $L(z) tilde.equiv sum_j a_j z^j$。则 $c_n$ 具有按 $n^(-r/2)$ 展开的渐近级数，其主项为 $c_n = a_0/(2 sqrt(pi) A^(1/4)) n^(-1/4) e^(2 sqrt(A n)) + O(n^(-3/4) e^(2 sqrt(A n)))$。]

#proof[在主弧上，积分 $integral_(-Delta)^Delta (1 + i u)^(j-1) exp(M((1 + i u) + (1 + i u)^(-1))) dif u$ 按 $M^(-r/2)$ 展开，其系数为 $w_(j,r)(A) = (-1/(4 sqrt(A)))^r (sqrt(A))^(j - 1/2) Gamma(j + 1/2 + r)/(2 sqrt(pi) r! Gamma(j + 1/2 - r))$；$n^(-r/2)$ 的组合系数为 $sum_(j=0)^r a_j w_(j,r-j)(A)$。]

最后考虑多元拉普拉斯方法。

#theorem[非退化内部极小点处的拉普拉斯方法][设 $A subset bb(R)^d$ 可测，$t_0$ 为其内点；设 $f$ 在 $t_0$ 处二阶连续可微，在 $A$ 上于 $t_0$ 取严格极小，Hessian 算子 $H$ 正定，$g$ 在 $t_0$ 处连续，并满足相应的尾部可积条件。则当 $M -> infinity$ 时，$integral_A e^(-M f(t)) g(t) dif t tilde.equiv (2 pi/M)^(d/2) e^(-M f(t_0)) g(t_0)/sqrt(op("det") H)$。若 $A$ 紧，则只需 $f$ 在 $A$ 上连续、于内点 $t_0$ 达到严格全局极小并在 $t_0$ 处二阶连续可微且 $H$ 正定，以及 $g$ 在 $A$ 上连续。]

#proof[二阶 Peano 展开给出 $f(t_0 + h) = f(t_0) + 1/2 lr(chevron.l H h, h chevron.r) + o(norm(h)^2)$；正定对称算子可正交谱对角化且 $op("det") H > 0$，于是局部贡献化为高斯积分，紧情形下其余部分由严格极小性压成指数小量。]

两个反例说明条件不可省。取 $f(t) = 1 - e^(-t^2)$，$g = 1$，则 $f$ 在 $bb(R)$ 上于 $0$ 取严格非退化全局极小，但 $f <= 1$ 使被积函数在无穷远处不衰减。又若在单位闭球上取 $f(t) = norm(t)^2$，而 $g$ 在 $0$ 处取值 $2$、在其余点取值 $1$，则关于 $A$ 与 $f$ 的全部正则性条件成立而渐近常数改变。作为基准，$bb(R)^2$ 中单位闭球上有 $integral e^(-M norm(t)^2) dif t tilde.equiv pi/M$。
