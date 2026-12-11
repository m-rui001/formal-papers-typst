== Gabor 分析：时频移位、Zak 变换与框架判别

设 $g in L^2(bb(R), bb(C))$。平移与调制由 $(T_a g)(x) = g(x - a)$ 与 $(M_b g)(x) = e^(2 pi i b x) g(x)$ 给出；二者是酉算子，满足 Weyl 交换关系 $T_a M_b = e^(-2 pi i a b) M_b T_a$，并在傅里叶变换下互换为 $cal(F)(M_b T_a g) = e^(2 pi i a b) M_(-a) T_b cal(F) g$。在任意有限维实内积空间上以 $lr(chevron.l t, omega chevron.r)$ 代替乘积，同样的关系成立。

称可测函数 $g$ 属于 Wiener 移位空间 $W(L^infinity, ell^1)$，若存在可求和的非负序列 $(w_k)_(k in bb(Z))$，使在每个区间 $[k, k + 1]$ 上有 $norm(g(x)) <= w_k$。该空间含于 $L^1(bb(R)) inter L^2(bb(R))$，对加法、数乘、平移、调制、复共轭、反射与非零伸缩封闭；Schwartz 函数属于其连续部分 $W_0(bb(R))$，而 $cal(S)(bb(R)) subset W_0(bb(R)) subset C(bb(R)) inter L^1(bb(R)) inter L^2(bb(R))$ 中的两个包含均为严格包含。

#definition[Gabor 系统与框架][对 $alpha, beta > 0$，族 ${M_(beta m) T_(alpha k) g}_((k, m) in bb(Z) times bb(Z))$ 称为 $g$ 的 Gabor 系统。若存在 $0 < A <= B$，使对一切 $f in L^2(bb(R))$ 有
$ A norm(f)^2 <= sum_((k, m) in bb(Z) times bb(Z)) abs(lr(chevron.l M_(beta m) T_(alpha k) g, f chevron.r))^2 <= B norm(f)^2 , $
则称它是 $(A, B)$-框架。]

框架性对窗的非零数乘与反射不变，并满足伸缩归一化与傅里叶对偶：$cal(G)(g, alpha, beta) arrow.l.r.double cal(G)(g(dot.c slash beta), alpha beta, 1)$，以及在 $g in L^1(bb(R)) inter L^2(bb(R))$ 时 $cal(G)(g, alpha, beta) arrow.l.r.double cal(G)(cal(F) g, beta, alpha)$。

#lemma[Zak 变换][若 $g in W(L^infinity, ell^1)$，则级数 $(Z g)(t, x) = sum_(m in bb(Z)) g(t - m) e^(2 pi i m x)$ 处处收敛且联合连续，并满足 $(Z g)(t, x + 1) = (Z g)(t, x)$ 与 $(Z g)(t + 1, x) = e^(2 pi i x) (Z g)(t, x)$。它延拓为从 $L^2(bb(R))$ 到单位正方形上平方可积函数空间的酉算子，并把整数时频移位变为乘以 $e^(2 pi i (m t - k x))$。]

#theorem[密度定理][若 $g in L^2(bb(R))$ 的 Gabor 系统在格 $alpha bb(Z) times beta bb(Z)$ 上是框架，则 $alpha beta <= 1$。若 $abs(alpha beta) < 1$，则不存在正交的 Gabor 系统、Riesz 序列或双正交的 Bessel 窗对。]
#proof[将内积级数按周期 $1 slash beta$ 分片，在基本区间上用 Parseval 恒等式把纤维上的 $ell^2$ 范数化为 $L^2$ 范数，再与框架下界比较。]

在临界密度 $alpha beta = 1$ 下，框架条件化为 Zak 变换的逐点界：系统是 $(A, B)$-框架当且仅当几乎处处 $A <= abs((Z_alpha g)(t, omega))^2 <= B$；正交系统在临界密度自动是 Parseval 框架，且 $abs(Z g) = 1$ 几乎处处。由此得到 Balian–Low 定理：临界采样下生成框架的窗不属于 $W_0(bb(R))$，正交情形下其二阶矩不能同时有限。

Zak 变换的零点性质同样制约框架：若连续函数 $F$ 在平面上满足 $F(t, omega + 1) = F(t, omega)$ 与 $F(t + 1, omega) = e^(2 pi i omega) F(t, omega)$，则 $F$ 在基本正方形内必有零点；特别地，$W_0(bb(R))$ 中每个窗的 Zak 变换都有零点，而这一结论中的连续性不能去掉。对称的模糊度函数 $A(g, f)(x, omega) = e^(pi i x omega) V_g f(x, omega)$ 满足雷达峰值不等式 $abs(A(f, f)(x, omega)) <= A(f, f)(0, 0)$，并且由自模糊度函数可以唯一确定信号至多相差一个模为 $1$ 的整体相位。

#proposition[框架的充分判据][设 $h in W(L^infinity, ell^1)$，$a > 0$。若 Ron–Shen 预 Gram 矩阵 $(P_xi c)_j = sum_(k in bb(Z)) h(xi + a j - k) c_k$ 对一切 $c in ell^2(bb(Z))$ 满足一致下界 $C norm(c)^2 <= norm(P_xi c)^2$（$C > 0$），则 Gabor 系统在 $(a, 1)$ 处是框架；该下界可由对角占优的行选取验证，所需的 $ell^2$ 界由 Schur 判别法给出。另一类判据是 Walnut 对角占优：若相关级数 $G_k(x) = sum_(n in bb(Z)) h(x - n a) overline(h(x - n a - k slash b))$ 收敛，且对一切 $x$ 有 $sum_(k != 0) abs(G_k(x)) < G_0(x)$，则系统在 $(a, b)$ 处是框架。又若 $g$ 支撑在长度不超过 $1 slash beta$ 的区间内，且周期化平方模 $G(x) = sum_(n in bb(Z)) norm(g(x - n alpha))^2$ 几乎处处有正下界，则框架算子是乘以 $G slash beta$ 的逐点乘法，典范对偶窗为 $(beta slash G) g$。]

对偶窗可以整体刻画：若 $g$ 是框架窗而 $"gd"$ 是它的一个对偶窗，则全部对偶窗为 $h = "gd" + u - S_(g, u) "gd"$，其中 $u$ 遍历 Bessel 窗。短时傅里叶变换 $V_g f(x, omega) = lr(chevron.l M_omega T_x g, f chevron.r)$ 满足 Moyal 恒等式 $integral_(bb(R)^2) abs(V_g f)^2 = norm(f)^2 norm(g)^2$ 及其极化形式，并对 $2 <= p < infinity$ 满足 Lieb 不等式 $norm(V_g f)_(L^p) <= (2 slash p)^(1 slash p) norm(g)_2 norm(f)_2$；分数阶傅里叶变换把相平面的旋转与短时傅里叶变换的旋转等变性联系起来。非零窗在竖直线、共线点集或整数格点上的时频移位族线性无关，一般有限点集的情形则是 HRT 猜想。

#example[典型窗][区间 $[0, 1]$ 的特征函数在 $(1, 1)$ 生成 Parseval 框架且自对偶，在 $(2, 1)$ 与 $(3 slash 2, 1)$ 处不是框架；高斯窗 $phi(x) = 2^(1 slash 4) e^(-pi x^2)$ 属于 $W_0(bb(R))$ 且是傅里叶变换的不动点；阶数 $n >= 2$ 的基数 B 样条在 $a b$ 为有理数且 $b$ 的带符号小数部分充分小时不生成框架。]
