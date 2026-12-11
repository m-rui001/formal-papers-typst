== 形式 q-级数、theta 乘积与多重求和恒等式

设 $R$ 为交换环，形式幂级数环 $R[[X]]$ 赋予逐系数拓扑。记 $(a;q)_n = product_(i=0)^(n-1) (1 - a q^i)$；当 $q$ 的常数项为零时，$(a;q)_infinity$ 是这些有限乘积的系数稳定极限。取 $q = X$ 得 Euler 乘积 $E(X) = (X; X)_infinity$。Ramanujan 的 theta 级数满足 $phi(X) = sum_(m in bb(Z)) X^(m^2) = 1 + 2 sum_(m >= 1) X^(m^2)$，并记 $psi(X) = sum_(m >= 0) X^(m(m+1)/2)$。以下恒等式都在任意交换环上成立，因而不含特征假设。

#definition[剖分与 theta 括号][
设 $d >= 1$，$r in bb(Z)$，$f = sum_(k in bb(Z)) a_k X^k in R((X))$。$f$ 的 $(d,r)$-剖分是 $D_(d,r) f = sum_(k in bb(Z)) a_(d k + r) X^k$，而 $r mod d$ 分量是 $sum_k a_(d k + r) X^(d k + r)$。对可逆元 $u$、整数 $x$ 与正整数 $y$，定义双边 theta 括号
$ lr(chevron.l u X^x, X^y chevron.r)_infinity = sum_(k in bb(Z)) (-u)^k X^(k x + y k(k-1)/2) . $
]

#proof[指数 $k x + y k(k-1)/2$ 关于 $k$ 有下界，故对每个次数 $n$ 只有有限多个 $k$ 贡献，括号与剖分都在 $R((X))$ 中良定。]

#lemma[投影公式][
对 $d >= 1$ 与 $0 <= r < d$ 有 $D_(d,r)(f(X^d) g(X)) = f(X) D_(d,r) g(X)$，并且
$ f(X) = sum_(r=0)^(d-1) X^r (D_(d,r) f)(X^d) . $
]

#proof[两式均逐系数比较即得；第一个等式说明代入 $X mapsto X^d$ 与剖分可交换。]

#theorem[Jacobi 三重积恒等式][
双边 theta 级数 $Theta(z,q) = sum_(r in bb(Z)) z^r q^(r(r+1)/2)$ 在 $R[z, z^(-1)][[X]]$ 中满足
$ Theta(z,q) = (q;q)_infinity (-z q; q)_infinity (-z^(-1); q)_infinity . $
等价地，在完备赋范域上，当 $norm(q) < 1$ 且 $z != 0$ 时，
$ sum_(k in bb(Z)) (-z)^k q^(k(k-1)/2) = (z;q)_infinity (frac(q, z); q)_infinity (q;q)_infinity . $
]

#proof[取 $N >= 2n + 2$，则有限乘积 $product_(i=0)^(N-1) (1 - q^(i+1))(1 + z q^(i+1))(1 + z^(-1) q^i)$ 的 $q^n$ 次系数已与 $Theta(z,q)$ 的相同；用有限 Gauss 二项式定理展开该乘积，再令 $N$ 趋于无穷即得。]

#theorem[五重积与 Liu–Yang 恒等式][
五重积级数满足
$ Q(X^x, X^y) = lr(chevron.l -X^(3x+y), X^(3y) chevron.r)_infinity - X^x lr(chevron.l -X^(3x+2y), X^(3y) chevron.r)_infinity = sum_(k in bb(Z)) X^(y k(3k-1)/2 + 3 k x) (1 - X^(x + k y)) . $
又设 $p = m^2 + n^2$ 且 $m$ 与 $n$ 互素。若 $u,v$ 为可逆元，$A,B in bb(Z)$，$c >= 1$，并令 $S = 2A - c$、$T = 2B - c$，则乘积 $lr(chevron.l -u X^A, X^c chevron.r)_infinity lr(chevron.l -v X^B, X^c chevron.r)_infinity$ 等于一个按 $k = 0, dots, p-1$ 编号的有限和，其中每一项是 theta 括号与 $X$ 的幂的乘积。
]

#proof[第一式把两个 theta 括号的展开按指数整理即可。后一式的关键是格点双射 $(k, r, s) mapsto (k + m r + n s, n r - m s)$，它把 $bb(Z)^3$ 一一对应到 $bb(Z)^2$；代入三重积的展开并按模 $p$ 的剩余类归并，即得所述有限和。]

#theorem[Andrews–Gordon 恒等式][
设 $1 <= i <= r$，令 $C_(r,i)$ 为满足 $j equiv 0$、$j equiv i$ 或 $j equiv -i$ 模 $2r+1$ 的正整数 $j$ 之集。则无穷乘积 $product_(j in C_(r,i)) (1 - X^j)$ 等于 Andrews 的 $(r-1)$ 重级数在 $x = 1$ 处的特化；特别地，它是把 $n$ 分拆成互异部分且各部分属于 $C_(r,i)$ 的分拆数的生成函数。
]

#proof[对 Andrews 的双变量级数逐次使用 $q$-差分递推
$ H_(r,i)(x,q) - H_(r,i-1)(x,q) = (x q)^(i-1) (1 - x q) H_(r,r-i+1)(x q, q) , $
归纳得到乘积形式，再取 $x = 1$。]

#corollary[Borwein 三次 theta 恒等式][
记 $a(q) = sum_(m,n in bb(Z)) q^(m^2 + m n + n^2)$，$c_0(q) = sum_(m,n in bb(Z)) q^(m^2 + m n + n^2 + m + n)$。则
$ a(q) = a(q^3) + 2 q c_0(q^3) , quad c_0(q) E(q) = 3 E(q^3)^3 , quad E(q)^3 = a(q^3) E(q^3) - 3 q E(q^9)^3 , $
并且 $Theta(z,q)^3 = a(q) Theta(z^3,q^3) + c_0(q)(S_1(z,q) + S_2(z,q))$，其中 $S_1,S_2$ 是 $Theta^3$ 按 $z$ 的指数模 $3$ 分类所得的两个非零分量；清除分母后有 $a(q)^3 E(q)^3 E(q^3)^3 = E(q)^(12) + 27 q E(q^3)^(12)$。
]

#proof[把 $Theta(z,q)^3$ 按 $z$ 的指数模 $3$ 分组，再用三重积把各分量写成 $a$ 与 $c_0$ 的倍数；其余等式由同一分解比较系数得到。]

五重积级数还满足位移律 $Q(X^(x + t y), X^y) = X^(-(3 t x + y t(3t-1)/2)) Q(X^x, X^y)$ 与反射对称 $Q(X^(y-x), X^y) = -X^(2x-y) Q(X^x, X^y)$，并在 $y$ 整除 $x$ 时为零。由三重积取常数项可得 Jacobi 恒等式 $E(q)^3 = sum_(k >= 0) (-1)^k (2k+1) q^(k(k+1)/2)$，以及平方公式 $Theta(z,q)^2 = phi(q) Theta(z^2, q^2) + 2 psi(q^2) sum_r z^(2r+1) q^((r+1)^2)$。剖分引理给出 $phi(X) = phi(X^9) + 2 X xi(X^3)$，其中 $xi(q) = sum_(k in bb(Z)) q^(3k^2+2k)$；配合 Gauss 恒等式 $phi(-X)(X^2; X^2)_infinity = (X; X)_infinity^2$ 与倍角律 $phi(-X) phi(X) = phi(-X^2)^2$，可得无穷二进乘积 $phi(-X)^(-1) = product_(i >= 0) phi(X^(2^i))^(2^i)$。

Borwein 商多项式 $B_(n,k)(X) = product_(j=1)^(k-1) (X^j; X^k)_n$ 满足 $(X^k; X^k)_n B_(n,k)(X) = (X; X)_(k n)$，其常数项为 $1$，次数为 $frac(k(k-1), 2) n^2$，且当 $k$ 为奇数时是回文多项式。围绕它的符号分节有若干猜想；其中模 $7$ 的符号模式猜想在 $n = 2$ 处被反例推翻，因为 $[X^43] B_(2,7)(X) = 1$。

在域 $K$ 上设 $q != 0$ 且对一切 $n$ 有 $1 - q^(n+1) != 0$。由有限 $q$-Chu–Vandermonde 恒等式与一个三重和恒等式出发，沿 Bailey 树归纳可得 Warnaar 的有理 $A_2^((1))$ 型 Rogers–Ramanujan 多重和恒等式：对深度 $k$、残差 $epsilon.alt in {-1, 0, 1}$ 及满足 $c_0 + c_1 + c_2 = 3(k+1) + epsilon.alt$、$0 <= c_1, c_2 <= k+1$ 的秩 $3$ 柱形分拆轮廓，辅助的 $3 times 3$ 行列式和等于一个多重和，其被加项由相邻高斯 $q$-二项式系数之积、修正因子与 $q$-Pochhammer 倒数组成。迭代的双边 Bailey 引理给出同一变换的无穷长度极限。

形式恒等式可通过绝对收敛求值桥接到解析情形：在完备赋范域上当 $norm(q) < 1$ 时，形式 theta 括号与五重积级数分别收敛到 $(z;q)_infinity (frac(q,z); q)_infinity (q;q)_infinity$ 与解析五重积，而在复平面的去心单位圆盘上，由取值处处相等可推出形式 Laurent 级数相等。算术方面，对 $n >= 1$ 与 $r,s < n$ 有 $binom(a n + r, b n + s)_X equiv binom(a, b) binom(r, s)_X$ 模 $Phi_n(X)$，并有模 $Phi_n(X)^2$ 的二次加强以及 Liu 的中心 $q$-二项式同余；Dedekind eta 函数的模反演恒等式及其在 Stolz 角内的渐近则给出另一条解析线索。
