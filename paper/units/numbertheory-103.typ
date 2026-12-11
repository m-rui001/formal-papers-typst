== p 进对数、数字展开与赋值树

设 $p$ 为素数，$bb(Q)_p$ 为 p 进数域，$bb(Z)_p$ 为其整数环。本节汇集 p 进分析中几类相互呼应的构造：对数与指数的插值、规范数字展开、Haar 测度、Morita 的 Gamma 函数以及整多项式的赋值树。

#definition[p 进对数的收敛盘][
称 $a in bb(Q)_p$ 位于对数—指数收敛盘中，若 $norm(a) <= p^(-1)$（$p$ 为奇素数），或 $norm(a) <= 4^(-1)$（$p = 2$）。此时对数级数
$ L(a) = sum_(n=1)^infinity (-1)^(n-1) a^n / n $
收敛，并且 $norm(L(a)) = norm(a)$；指数级数在同一点与它互为逆映射。
]

#theorem[Cassels 插值定理][
设 $a$ 位于上述收敛盘中，令
$ f_a (X) = sum_(k=0)^infinity L(a)^k / k! X^k $。
则 $f_a$ 是半径 $1$ 的受限幂级数，在闭单位圆盘 $norm(s) <= 1$ 上满足加法函数方程 $f_a (s + t) = f_a (s) f_a (t)$，且对每个整数 $s$ 有 $f_a (s) = (1 + a)^s$。
]
#proof[由 $norm(L(a)^k / k!)$ 的一致几何衰减得到受限性；函数方程先在稠密的自然数子环上由二项型恒等式验证，再取连续延拓。相应的唯一性由 Strassmann 判别给出：若 $norm(1 - c) <= norm(a)$，则方程 $f_a (s) = c$ 在单位圆盘中至多有一个解。]

每个 $x in bb(Z)_p$ 有唯一的规范数字展开 $x = sum_(n=0)^infinity d_n (x) p^n$，其中 $d_n (x) in lr(\{0, dots, p - 1\})$，而移位算子 $T_p (x) = (x - d_0 (x)) / p$ 使数字的下标整体平移。

#theorem[数字展开的有理性判别][
设 $x in bb(Z)_p$。其规范数字序列最终周期，当且仅当 $x$ 属于 $bb(Q)$ 在 $bb(Q)_p$ 中的像；纯周期当且仅当 $x$ 表示一个满足 $-1 <= q <= 0$ 且分母不被 $p$ 整除的有理数 $q$。同样的判别对 $bb(Q)_p$ 上的规范 Laurent 数字展开也成立。
]
#proof[数字与移位算子的一一对应把周期性化为 $(p^T - 1) x$ 为整数的条件，再与有理数的有限位展开比较。对 Laurent 展开，先提取单位部分 $x p^(-v_p (x))$，即可化归到整数环上的论证。作为反例，三角型稀疏级数 $sum_k p^(k (k+1) / 2)$ 的数字不最终周期，因而是无理数。]

在 $bb(Q)_p^n$ 上取使闭单位球测度为 $1$ 的加法 Haar 测度 $mu$。闭球 $B_k (a) = lr(\{ x in bb(Q)_p^n | norm(x - a) <= p^k \})$ 的测度为 $p^(n k)$，闭球同时是半径 $p^(k+1)$ 的开球，而非零向量空间可数地分解为各球面 $S_k (0)$ 的不交并。

#theorem[随机 p 进矩阵的满射概率][
按 Haar 测度随机取 $a times c$ 矩阵 $M in M_(a times c)(bb(Z)_p)$，它作为线性映射 $bb(Z)_p^c -> bb(Z)_p^a$ 满射的概率为
$ product_(i = c - a + 1)^c (1 - p^(-i)) $。
特别地，$n times n$ 奇异矩阵构成的集合测度为零。
]
#proof[满射当且仅当模 $p$ 的约化满射，这由 Nakayama 判别给出；于是问题化为有限域上逐列选取的行线性无关计数，取极限即得乘积公式。]

Morita 的 p 进 Gamma 函数是符号阶乘序列 $g_p (n) = (-1)^n product_(1 <= j < n, p divides.not j) j$ 在 $bb(Z)_p$ 上的唯一连续延拓，其值恒为 $bb(Z)_p$ 中的单位。

#theorem[Morita Gamma 函数的函数方程与反射公式][
对任意 $x in bb(Z)_p$，有 $Gamma_p (x + 1) = -x Gamma_p (x)$（当 $x$ 为单位）与 $Gamma_p (x + 1) = -Gamma_p (x)$（当 $p divides x$）。若 $p$ 为奇素数，则
$ Gamma_p (x) Gamma_p (1 - x) = (-1)^a $，
其中 $a$ 是 $x$ 模 $p$ 在 $lr(\{1, dots, p\})$ 中的代表。
]
#proof[两条关系先对自然数由阶乘的定义直接验证，再利用连续性与 $bb(N)$ 在 $bb(Z)_p$ 中的稠密性延拓；反射公式是 Gauss 的素数幂 Wilson 定理在连续延拓下的形式。乘积公式与上升 Pochhammer 公式 $(a)_n Gamma_p (a) = (-1)^n Gamma_p (a + n)$ 由同一函数方程反复迭代得到。]

对整系数多项式 $Q$ 可定义其 p 进赋值树：第 $ell$ 层的顶点是模 $p^ell$ 的代表元 $r$，若 $v_p (Q(x))$ 在同余类 $r + p^ell bb(Z)$ 上恒定且 $Q$ 在其上不取零，则称该顶点终结；非终结顶点分裂为 $p$ 个子顶点。

#theorem[赋值树与 p 进根][
设 $Q$ 为整系数多项式，$p$ 为素数。则 $Q$ 的 p 进赋值树的顶点集无限，当且仅当 $Q$ 在 $bb(Z)_p$ 中有根；等价地，$Q$ 在 $bb(Z)_p$ 中有根当且仅当对每个 $N$ 都有整数 $x$ 使 $p^N divides Q(x)$。对二元整多项式，其赋值树中的无限非终结分支与 $bb(Z)_p^2$ 中的零点一一对应。
]
#proof[每层的非终结顶点有限，树上的一条无限分支给出模 $p^ell$ 的相容解系，由紧致性收敛为 $bb(Z)_p$ 中的根；反之，一个根的各级截断给出这样的分支。]

其余结果处于同一图景之中。Cassels 嵌入定理断言：特征零的有限生成域扩张可嵌入 $bb(Q)_p$，且这样的素数有无穷多个，并可把预先指定的有限集分别送入 $bb(Z)_p$ 及其单位群。二阶差商有界时的 Newton 迭代在 $bb(Z)_p$ 上收敛到唯一的根。Mazur 的正则化 Bernoulli 测度给出 Kummer 同余与 Kubota–Leopoldt zeta 伪测度，而 Kim 的费米 q 积分给出 Carlitz q-Euler 多项式的积分表示。
