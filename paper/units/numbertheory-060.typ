== 函数域算术：多项式环、完备化与特征 L 函数

设 $F$ 为 $q$ 元有限域，$A = F[T]$，其分式域为有理函数域 $F(T)$。以 $T^(-1)$ 为局部参数，无穷位处的完备化是洛朗级数域 $F_infinity = F((T^(-1)))$，其上的赋值给出绝对值 $abs(x)_infinity = q^(deg_infinity x)$。

#definition[多项式算术函数][对 $f in A$，令 $abs(f) = q^("deg" f)$（$f = 0$ 时取 $0$），称为多项式范数；再定义欧拉函数 $phi(f) = abs((A/(f))^times)$、范数型因子和 $D_1(f) = sum_(g | f, g "monic") abs(g)$ 与首一因子数 $tau(f)$。它们在非零元上对互素乘积满足乘法性，且 $phi(P^k) = abs(P)^k - abs(P)^(k-1)$。]

范数同时是商环的基数。高斯恒等式 $sum_(g | f, g "monic") phi(g) = abs(f)$ 与逐点不等式 $phi(f) D_1(f) <= abs(f)^2$ 是两个基本关系；把它们限制在次数为 $m$ 的多项式上求和，可得 $sum_("deg" f = m) phi(f) = (q-1) q^(2m-1)$ 一类的精确公式。

#theorem[素多项式定理][记 $pi_q(n)$ 为 $A$ 中次数为 $n$ 的首一不可约多项式的个数，$Lambda_q$ 为函数域的 von Mangoldt 函数。则对每个 $n >= 1$，
$ abs(pi_q(n) - q^n / n) <= 2 q^(n/2) / n $，
且 $sum_("deg" f = n) Lambda_q(f) = q^n$。]
#proof[把 $zeta_q(s) = (1 - q^(1-s))^(-1)$ 展开成按次数分层的 Dirichlet 级数，取对数导数后比较系数，再对 $n$ 作 Möbius 反演；误差项来自次数不超过 $n/2$ 的因子。]

幂剩余符号把这套算术与互反律联系起来。对 $d divides q-1$ 与首一不可约 $P$，记 $lr((frac(f, P)))_d in F$ 为 $d$ 次幂剩余符号，它在上、下两个变元上都是乘法的，并满足欧拉判别法：符号等于 $1$ 当且仅当 $f$ 模 $P$ 是 $d$ 次幂。符号可由 Sylvester 结式表示，这给出 Schmidt–Carlitz 公式。

#theorem[多项式互反律][设 $d divides q-1$，$A_1, B_1 in F[T]$ 首一。则
$ lr((frac(A_1, B_1)))_d = (-1)^(frac(q-1, d) "deg" A_1 "deg" B_1) lr((frac(B_1, A_1)))_d $。
取 $d = 2$ 即得 Dedekind–Artin 二次互反律。]
#proof[将两个符号都写成结式，再用结式在首一变元上的乘法性与行列式的转置不变性比较。]

Carlitz 模给出 $A$ 在任意交换 $F$-代数上的扭曲作用：$Phi(T)(x) = T x + x^q$。相应的泛 Carlitz 多项式 $C_a(Y) in A[Y]$ 是 $q$-线性化的，满足符号复合 $C_a (C_b (Y)) = C_(a b)(Y)$、$"deg" C_a = q^("deg" a)$，且形式导数为常数 $a$。若 $C_a$ 在域 $L$ 上完全分裂，则 $a$-挠点 $L[a]_C$ 作为 $A$-模同构于 $A/(a)$。

在解析一侧，$F_infinity^times$ 典范地分解为 $F^times times bb(Z) times U^((1))$，其中 $U^((1))$ 是常数项为 $1$ 的主单位群；每个级数唯一地写成 $w = [w] + {w}$，多项式部分 $[w]$ 是离 $w$ 最近的元。借助 $T^(-1)$ 项的系数定义无穷位处的留数，再模去 $F[T]$ 得到环面 $bb(T)_F = F((T^(-1)))/F[T]$，其上的加法特征 $e_F$ 给出首一 $n$ 次多项式层上的离散 Fourier 变换，并满足反演公式与 Parseval 恒等式。

Hayes 特征同时记录模 $M$ 的剩余类与前 $l$ 个次高次系数。相应的同余类幺半群在 $M != 0$ 时同构于 $F^l times A/(M)$，其上的复乘法特征分解为短区间特征与 Dirichlet 特征之积。

#theorem[Hayes 特征的黎曼假设][设 $M != 0$，$chi$ 为模 $(l, M)$ 的非平凡复 Hayes 特征，$L(T, chi) in bb(C)[T]$ 为其 $L$-多项式。则 $L(T, chi)$ 的每个零点的倒数都落在圆周 $abs(z) = sqrt(q)$ 上。]
#proof[由精确的 Euler 因子分解以及伴随的 idelic Hecke 特征上的 Weil 黎曼假设得到。]

转到整体函数域。设 $F'/k$ 为亏格 $g$ 的一元代数函数域，$k$ 为其精确常数域；记 $N_1$ 为有理位个数，$a_d$ 为次数为 $d$ 的位个数。

#theorem[Serre 改进的 Hasse–Weil 界][$ abs(N_1 - (q+1)) <= g floor(2 sqrt(q)) $。当上界取等时，$L$-多项式分裂为 $lr((1 + floor(2 sqrt(q)) T + q T^2))^g$。]
#proof[Frobenius 特征多项式是首一、$q$-回文的整系数 Weil 多项式；把它化归为实根位于 $[-2 sqrt(q), 2 sqrt(q)]$ 内的整系数多项式，再用算术—几何平均不等式估计其根之和。]

位计数由 $N_r = sum_(d divides r) d a_d$ 与 Möbius 反演互相确定；结合 Riemann–Roch 可得 $g >= 2$ 时 gonality 满足 $gamma <= g+1$，以及 $4 g^2 <= q$ 时必有有理位。

#theorem[Mason–Stothers 不等式][设 $k$ 完全且为精确常数域，$u + v = 1$，$u$ 为分离元，$S$ 为包含 $u$ 与 $v$ 的零点与极点的有限位集。则 $H(u) <= 2g - 2 + "deg" S$。]
#proof[对分离元 $u$ 的 Weil 微分 $dif u$ 的除子作局部赋值估计，再对 $S$-单位方程应用 Riemann–Roch。]

常数域扩张方面，$q$ 次 Frobenius 的不动域给出有限常数的 $bb(Z)_p$-塔 $F_infinity = union.big_n F_n$；若 $L_(F/k)(T) = product_(alpha)(1 - alpha T)$，则次数为 $r$ 的常数扩张的类数是 $product_(alpha)(1 - alpha^r)$，由此得到模 $p$ 的类数同余以及素于 $p$ 的挠子群的一致有界性。

最后，$F((T^(-1)))$ 上的丢番图逼近包含 Mahler 的奇偶下降法、$t$-进 Littlewood 猜想的函数域类比及其在多项式代入下的等变性 $inf_p(Theta(p)) = inf_T(Theta)^("deg" p)$；对多项式 Möbius 函数的指数和，有 Porritt–Bienvenu–Lê 的界 $norm(hat(mu)_(F,n)(xi)) <= 24^n q^(3n/4)$。
