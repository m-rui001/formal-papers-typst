== Bhargava 阶乘、二元型与素数间隙

设 $R$ 为 Dedekind 整环，$S$ 为 $R$ 的子集，$frak(p)$ 为高度一素理想，$v_frak(p)$ 为相应的赋值。称序列 $a_0, a_1, dots$ 为 $S$ 的 $frak(p)$-排序，若每个 $a_n in S$，且对任意 $x in S$ 都有
$ v_frak(p)(product_(j<n)(x - a_j)) <= v_frak(p)(product_(j<n)(a_n - a_j)) $。
无限子集对每个高度一素理想都存在这样的排序。

#definition[Bhargava 赋值][对无限集 $S$ 与 $n in bb(N)$，令
$ nu_(S,frak(p))(n) = v_frak(p)(product_(j<n)(a_n - a_j)) $，
其中 $a$ 为任一 $frak(p)$-排序。此值与排序的选取无关，关于 $n$ 单调不减，且只有有限多个 $frak(p)$ 使其非零。]

#theorem[首一多项式的赋值上界][若 $S$ 无限，$P$ 为 $n$ 次首一多项式，则存在 $x in S$ 使 $P(x) != 0$ 且 $v_frak(p)(P(x)) <= nu_(S,frak(p))(n)$。]

#proof[贪心乘积 $product_(j<n)(X - a_j)$ 在 $S$ 上的取值都落在 $frak(p)^(nu_(S,frak(p))(n))$ 中；若 $P$ 的全部取值都落入更高次幂，以首一性比较两者之差即得矛盾。]

第 $n$ 个 Bhargava 阶乘理想为 $lr([n])!_(S,R) = product_frak(p) frak(p)^(nu_(S,frak(p))(n))$，局部递推上同调 $a_(S,frak(p))(n) = nu_(S,frak(p))(n) - nu_(S,frak(p))(n-1)$ 给出相应的递推理想。在仿射变换 $x mapsto a x + b$（$a != 0$）下有 $lr([n])!_(a S + b, R) = (a^n) lr([n])!_(S,R)$。对整数环，$lr([n])!_(bb(Z)) = n!$，而公差为 $a$ 的算术级数给出 $a^n n!$。

若 $R$ 的剩余类域都有限，记 $q_frak(p)$ 为 $R slash frak(p)$ 的元素个数，并令 $w_q(n) = sum_(j=1)^n floor(n / q^j)$。Pólya–Ostrowski 定理给出 $nu_(R,frak(p))(n) = w_(q_frak(p))(n)$。引入 Ostrowski 理想 $Pi_q(R) = product_(q_frak(p) = q) frak(p)$，则
$ lr([n])!_(R,R) = product_(q=2)^n Pi_q(R)^(w_q(n)) $。
全部阶乘理想均为主理想，当且仅当所有 $Pi_q(R)$（$q >= 2$）均为主理想；这些理想类生成的类群子群称为 Pólya–Ostrowski 群。对数域 $K$，令 $b_K(n) = log "Nm"(lr([n])!_(cal(O)_K) slash lr([n-1])!_(cal(O)_K))$，则 $b_K(n) = sum_(d divides n) Lambda_K(d)$，且
$ sum_(n >= 1) b_K(n) n^(-s) = zeta(s) lr((- frac(zeta_K'(s), zeta_K(s)))) quad (op("Re") s > 1) $。
右端在 $s = 1$ 处展开为 $(s-1)^(-2) + (gamma - gamma_K)(s-1)^(-1) + O(1)$，其中 $gamma_K$ 是 $K$ 的 Euler–Kronecker 常数，$gamma_bb(Q) = gamma$。

二元二次型 $f = (a, b, c)$ 的极化型 $B_f(u,v) = 2 a u_1 v_1 + b(u_1 v_2 + u_2 v_1) + 2 c u_2 v_2$ 给出它与二次映射、二元二次齐次多项式之间的典范线性同构，这些同构不要求 $2$ 可逆。加倍 Gram 矩阵的行列式等于 $-"disc"(f)$。$2 times 2$ 矩阵通过伴随矩阵作变量替换作用于二元二次型，使判别式乘以 $("det" M)^2$；限制到 $"SL"_2(R)$ 即通常的作用，而乘以 $("det" g)^(-1)$ 的扭转作用保持判别式。$"GL"_2(bb(Z))$ 的轨道恰好是 $"SL"_2(bb(Z))$ 的轨道与反射轨道的并。

对 $n$ 次齐次二元型 $F$，经典判别式满足 $D_n(c F) = c^(2(n-1)) D_n(F)$；若以可逆矩阵 $M$ 作线性变量替换，则判别式变为 $("det" M)^(n(n-1)) D_n(F)$。线性因子之积的判别式为 $product_(i<j)(a_i b_j - a_j b_i)^2$。基本区域 $cal(R)_F = lr(\{ (x, y) in bb(R)^2 | abs(F(x,y)) <= 1 \})$ 的面积记为 $A_F$，Bean 不变量 $Q_n(F) = abs(D_n(F))^(1/(n(n-1))) A_F$ 在数乘与 $"GL"_2(bb(R))$ 变换下不变。Mahler 定理断言，当 $n >= 3$ 且 $D_n(F) != 0$ 时 $A_F$ 有限，并等于 $integral_(-infinity)^(infinity) abs(F(x,1))^(-2/n) dif x$。

#theorem[Bean 极值型][对 $n >= 3$，令 $F_n^* = product_(k=1)^n (sin(k pi / n) X_0 - cos(k pi / n) X_1)$。则
$ D_n(F_n^*) = 2^(-n(n-1)) n^n, quad A_(F_n^*) = 2^(2 - 2/n) B(1/2 - 1/n, 1/2), $
故 $Q_n(F_n^*) = 2^(1 - 2/n) n^(1/(n-1)) B(1/2 - 1/n, 1/2)$，且当 $n -> infinity$ 时趋于 $2 pi$。Bean 猜想断言：在判别式非零的 $n$ 次齐次二元型中，$Q_n$ 的最大值由 $F_n^*$ 及其数乘与实线性变换取得。]

正定整二元二次型在 $"SL"_2(bb(Z))$ 下等价于唯一的约化型，构造性 Gauss 约化给出终止算法，并可显式读出主型本原表示的坐标。若判别式 $-D$ 只有一个本原约化型，则不整除 $D$ 的素数 $p$ 被主型表示，当且仅当 $-D$ 是模 $p$ 的平方；这对九个 Heegner 判别式均成立。判别式 $D > 0$ 非平方时，约化步骤是本原约化型有限集上的置换，两个约化型真等价当且仅当同属一个循环，而循环与二次序的窄 Picard 群一一对应。负判别式的本原约化型 $f = (a, b, c)$ 所给的 Picard 类满足平方等于 $1$，当且仅当 $b = 0$、$a = b$ 或 $a = c$。因此二次序的 Picard 群是初等 $2$-群，当且仅当每个本原约化型都满足这一条件；若此时共有 $2^k$ 个本原约化型，则该群同构于 $(bb(Z) slash 2 bb(Z))^k$。

#definition[素数可容许集][有限集 $H subset bb(N)$ 称为素数可容许的，若对每个素数 $p$，$H$ 模 $p$ 所占的剩余类少于 $p$ 个。]

这正是局部障碍：若 $H$ 不可容许，则对充分大的 $n$，$n + H$ 不能全为素数；反之，$n + H$ 中的素数个数不超过 $abs(H)$。映射 $n mapsto (n+2)!$ 的任意有限像总是素数可容许的。

#theorem[Maynard–Tao 素数簇定理][对每个 $m$，存在 $k >= m$，使每个基数不小于 $k$ 的素数可容许有限集 $H$ 都满足：存在任意大的 $n$，使 $n + H$ 含有至少 $m$ 个素数。]

这一结论是算术级数情形在模数 $1$、剩余类 $0$ 时的特例。

特别地，存在 $B$ 使任意长的区间中都含有长度为 $B$、含 $m$ 个素数的区间，从而相邻素数的间隙有界；还存在 $r$，使每个 $r$ 元自然数子集都含有两个元素，其差是两个素数之差。

在数域 $K$ 的整数环 $cal(O)_K$ 中，有限集 $H$ 称为理想可容许的，若模每个非零素理想 $P$ 所占的剩余类数严格小于 $P$ 的绝对范数；素数可容许的整数集在任意数域中都提升为理想可容许集，而非理想可容许集存在局部障碍：某个素理想整除每个平移 $alpha + H$ 中的至少一个元素。相异元素之差的绝对范数的最大值称为 $H$ 的范数直径。Sierpiński 定理断言：对任意间隙参数 $H$ 与界 $B$，存在素数 $q > B$，使闭区间 $lr([ q - H, q + H ])$ 中除 $q$ 外再无素数。

称 $k$-元组 $h_1, dots, h_k$ 为素数产生的，若有无穷多个 $n$ 使所有 $n + h_i$ 同时为素数。Tao–Ziegler 定理给出严格递增序列 $h_1 < h_2 < dots$，其每个初始段都是素数产生的；特别地，对每个 $k$ 都存在严格递增的素数产生 $k$-元组。
