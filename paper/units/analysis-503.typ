== $q$-微积分与基本超几何级数

设 $R$ 为交换环，$q in R$。$q$-整数定义为 $[n]_q = 1 + q + ... + q^(n-1)$，$q$-阶乘为 $[n]_q! = product_(k=1)^n [k]_q$，有限 $q$-Pochhammer 记号为 $(a; q)_n = product_(k=0)^(n-1)(1 - a q^k)$；当 $norm(q) < 1$ 时其无穷乘积记作 $(a; q)_infinity$。在域中若 $q != 1$，则 $[n]_q = (1 - q^n)/(1 - q)$。在赋范域上，$norm(q) < 1$ 保证 $(q; q)_n != 0$，而在实数域上当 $q >= 0$、$n > 0$ 时 $[n]_q$ 与 $[n]_q!$ 均为严格正数。在任意交换环中恒有桥接恒等式 $(q; q)_n = (1 - q)^n [n]_q!$；若 $K$ 为域且 $q != 0$，则对 $n < k$ 有截断消失 $(q^(-n); q)_k = 0$。

Jackson $q$-导数是 $q$-微积分的基本算子，它以差商代替导数。

#definition[Jackson $q$-导数与 $q$-积分][设 $bb(K)$ 为赋范域，$f : bb(K) -> bb(K)$。当 $x != 0$ 时令
$ (D_q f)(x) = (f(x) - f(q x))/((1 - q) x) $，
并令 $(D_q f)(0) = f'(0)$；以 $D_(q^(-1))$ 记基取 $q^(-1)$ 的相应算子。若 $a != 0$，Jackson 定积分定义为
$ integral_0^a f(t) dif t = (1 - q) a sum_(n=0)^infinity q^n f(a q^n) $。]

在 $x != 0$、$q != 0$ 处有对偶关系 $(D_(q^(-1)) f)(x) = (D_q f)(x/q)$ 与交换律 $D_q D_(q^(-1)) f = q^(-1) D_(q^(-1)) D_q f$。若 $D_q F = f$ 在某集合上成立，则称 $F$ 为 $f$ 的不定 $q$-积分。对无穷 $q$-Pochhammer 乘积求导是线性的：例如当 $norm(q) < 1$ 时
$ D_q (t |-> (c t; q)_infinity)(x) = -c/(1 - q) (c q x; q)_infinity $。
微积分基本定理在此框架下仍然成立。

#theorem[$q$-微积分基本定理][设 $a != 0$，$q != 1$，且定义 $integral_0^a$ 的级数可和。则
$ D_q (integral_0^x f(t) dif t)(a) = f(a) $；
若此外 $f(a q^N) -> L$，则
$ integral_0^a (D_q f)(t) dif t = f(a) - L $。]

#proof[把 $q$-积分的级数代入 $q$-差商并逐项相消，得到有限和的望远镜恒等式；取极限即得第二式。端点情形 $a = 0$ 由 $f$ 在 $0$ 处的连续性或可微性单独处理。]

基本超几何级数 ${}_r phi_s$ 的第 $k$ 项由上下参数的 $q$-Pochhammer 乘积除以 $(q; q)_k$，再乘以 $(-1)^k q^(binom(k, 2))^(1 + s - r) z^k$ 给出。其收敛性由 $q$-二项式定理控制：若 $bb(K)$ 为完备赋范域、$norm(q) < 1$ 且 $norm(z) < 1$，则
$ sum_(k=0)^infinity (a; q)_k/(q; q)_k z^k = (a z; q)_infinity/(z; q)_infinity $。
当上参数为 $q^(-n)$ 时，级数终止为 $n$ 次多项式；圆盘条件 $norm(z) < 1$ 是尖锐的，$norm(z) >= 1$ 时级数的一般项不趋于零。

基本超几何级数的两个经典特例是 $q$-Airy 函数 $"Ai"_q(x) = {}_1 phi_1(0; -q; q, -x)$ 与 Ramanujan 整函数 $A_q(x) = {}_0 phi_1(-; 0; q, -q x)$。当 $norm(q) < 1$ 时二者的定义级数在每一点收敛并给出整函数，分别满足三项移位关系
$ "Ai"_q(q^2 x) + x "Ai"_q(q x) - "Ai"_q(x) = 0 $
与
$ A_q(x) - A_q(q x) = -q x A_q(q^2 x) $，
同时各自满足一个二阶 $q$-差分方程。Jackson 的三类 $q$-Bessel 函数则由带参数 $q^(nu + 1)$ 的超几何级数定义，其二阶 $q$-差分方程与权函数由 $q$-Pochhammer 无穷乘积给出。

$q$-二项式系数 $binom(n, r)_q$ 在非交换代数中有一类由二次换位关系支配的推广。设 $A$ 为结合 $R$-代数，$R S = q S R + h S^2$。Benaoum 的 $(q, h)$-二项式系数定义为
$ binom(n, r)_(q, h) = binom(n, r)_q product_(i=0)^(r-1)(1 + h [i]_q) $，
其齐次双参数版本为 $binom(n, r)_(q; a, b) = binom(n, r)_q product_(i=0)^(r-1)(a + b [i]_q)$。二者都满足变形的 Pascal 递推，并在 $h = 0$ 时退化为 Schützenberger 的 $q$-二项式系数、在 $q = 1$ 时退化为下降阶乘变形。

#theorem[Benaoum 非交换二项式定理][若 $R S = q S R + h S^2$，则对每个自然数 $n$ 成立
$ (R + S)^n = sum_(k=0)^n binom(n, n - k)_(q, h) S^(n - k) R^k $。]

#proof[先由换位关系归纳出右幂换位律 $R S^m = q^m S^m R + h [m]_q S^(m+1)$，再对 $n$ 归纳并用变形 Pascal 递推合并同类项。]

在多项式环 $R[X]$ 上，无因子 Chen–Liu 算子由 $X D_q p = p(X) - p(q X)$ 刻画，它满足非对称乘积法则与精确的迭代 $q$-Leibniz 公式；形式幂级数与标量函数上同样成立，并与 Jackson 导数相差因子 $1 - q$。$q$-Appell 多项式列由 $P_0 = 1$ 与 $D_q P_(n+1) = [n + 1]_q P_n$ 刻画，在每个正 $q$-整数均非零因子的环上由其在原点的取值唯一确定，并可写成 $sum_(k<=n) binom(n, k)_q a_k X^(n-k)$。系数序列在 $q$-二项式卷积下构成交换群，其群运算与 $q$-umbral 复合一致；相应的形式 $q$-指数生成级数在所有 $[n]_q!$ 可逆时把卷积映为乘积。

最后，当 $q$ 沿实轴趋于 $1$ 时，$q$-记号退化为经典对象：$[n]_q -> n$，$binom(n, k)_q -> binom(n, k)$，$(q; q)_n/(1 - q)^n -> n!$，$(q^a; q)_k/(1 - q)^k -> (a)_k$；在开单位圆盘内
$ (q^a t; q)_infinity/(t; q)_infinity -> (1 - t)^(-a) $，
而适当缩放的基本超几何级数则收敛到经典的广义超几何级数。
