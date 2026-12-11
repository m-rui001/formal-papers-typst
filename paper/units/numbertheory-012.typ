== 除数链分拆、Cohen–Ramanujan 和与超丰数

设 $p$ 是 $n$ 的一个分拆，把它的部件按递减次序排成 $a_1 >= a_2 >= dots >= a_r$。若对每个 $i$ 都有 $a_(i+1) divides a_i$，则称 $p$ 为#emph[除数链分拆]；若部件两两不同，则称为#emph[互异除数链分拆]；互异除数链分拆若不含部件 $1$，则称为#emph[严格除数链分拆]。记 $f(n)$、$a(n)$、$b(n)$ 分别为 $n$ 的这三类分拆的个数，并记 $A(x) = sum_(1 <= n <= floor(x)) a(n)$，$B(x) = sum_(1 <= n <= floor(x)) b(n)$。单部件分拆总是除数链分拆，故 $f(n) >= 1$；对素数 $p$ 有 $b(p) = 1$。

#proposition[除数链分拆的递推][对每个 $n >= 1$，
$ f(n) = sum_(d divides n) f(n/d - 1), quad b(n) = sum_(d divides n, d > 1) b(n/d - 1), quad a(n) = sum_(d divides n) b(n/d - 1), $
并且 $a(n) = b(n) + b(n - 1)$，$A(x) = B(x) + B(x - 1) + 1$。]

#proof[按最小部件 $d$ 分类：把各部件除以 $d$ 得到最小部件为 $1$ 的链，再删去一个 $1$，即得 $n/d - 1$ 的除数链分拆；反之，在链上添加一个 $1$ 再乘以 $d$ 即还原。后两个等式按是否含有部件 $1$ 分类。]

特别地，$f$ 在 $n >= 1$ 上严格递增。解析上令 $F(z) = sum_(n >= 0) f(n) z^n$（$norm(z) < 1$）。把递推按 $d = 1$、$d = 2$ 与 $d >= 3$ 拆开，得到函数方程 $(1 - z) F(z) = 1 + z^2 F(z^2) + G(z)$，其中 $G(z) = sum_(d >= 0) z^(d+3) F(z^(d+3))$。又有精确分解 $z^2 F(z) = B(z) R(z)$，其中 $B$ 是二元分拆的生成函数；比值级数 $R$ 在主弧上一致收敛到一个两侧乘性 $2$-周期因子，而在次弧上的积分贡献相对主项可以忽略。控制 $f(n)$ 增长的主项是
$ M(x) = frac(("log" x - "log"("log" x))^2, 2 "log" 2) + lr(( -frac(1, 2) + frac(1 + "log"("log" 2), "log" 2) )) "log" x - frac("log"("log" 2), "log" 2) "log"("log" x). $

#theorem[Erdős–Loxton 渐近公式][存在连续的 $1$-周期函数 $V : bb(R) -> bb(R)$，使得
$ "log" f(n) = M(n) + V(frac("log" n - "log"("log" n), "log" 2)) + o(1) quad (n -> infinity). $]

#proof[用 Cauchy 公式在圆周 $norm(z) = exp(-t)$ 上提取系数：主弧上的周期因子给出 $V$，次弧积分由上述衰减估计控制；再取 $t$ 为 $n$ 的函数并作半步匹配，即得所需误差。]

无条件地有 $"log" f(n) - M(n) = O(("log"("log" n))^2)$，因而 $"log" f(n) tilde.eq ("log" n)^2 / (2 "log" 2)$。此外不存在非零的线性漂移：对任何 $c_1 != 0$ 与 $1$-周期函数 $V_0$，$"log" f(n)$ 不可能等于 $M(n) + c_1 ("log" n - "log"("log" n)) + V_0(("log" n - "log"("log" n)) / "log" 2) + o(1)$。对于互异链，Erdős–Loxton 的 $Omega$ 定理断言：对每个实数 $c$，都不存在 $epsilon > 0$ 使 $A(x) - c x^rho = O(x^(rho - epsilon))$，对 $B(x)$ 亦然，其中 $rho$ 是 Kalmár 常数。猜想 $b(n)$ 在合数上与 $n^(rho-1)$ 同阶、$a(n)$ 对所有 $n$ 与 $n^(rho-1)$ 同阶；但合数限制不能去掉，因为 $b(p) = 1$ 而 $p^(rho-1) -> infinity$。

设 $s >= 1$，记 $(m, n)_s$ 为同时整除 $m$ 与 $n$ 的最大 $s$ 次幂 $l^s$。它由 $l^s divides (m, n)_s <=> l^s divides m and l^s divides n$ 刻画，并满足 $(m^s, n^s)_s = op("gcd")(m, n)^s$ 与 $(m^s, n^s)_s [m^s, n^s] = m^s n^s$。Klee 的广义欧拉函数 $Phi_s(n)$ 是满足 $1 <= m <= n$ 且 $(m, n)_s = 1$ 的整数 $m$ 的个数，它满足 $sum_(d divides n) Phi_s(d^s) = n^s$、$Phi_s(r^s) = J_s(r)$ 以及 $Phi_s(n) = sum_(d^s divides n) mu(d) floor(n / d^s)$，并且是乘法函数。$s$ 次幂除数的个数 $tau_s(n)$ 同样是乘法函数，且 $tau_s(r^s) = sigma_0(r)$。

#definition[Cohen–Ramanujan 和][设 $s >= 1$，$r >= 1$，$n in bb(Z)$，并记 $e(x) = op("exp")(2 pi upright("i") x)$。定义
$ c_r^s(n) = sum_(1 <= h <= r^s, (h, r^s)_s = 1) e(frac(n h, r^s)) = sum_(d divides r, d^s divides n) mu(r / d) d^s. $]

#theorem[Cohen–Kluyver 恒等式][设 $s >= 1$，$r >= 1$，$n in bb(Z)$，则
$ sum_(d divides r) c_d^s(n) = cases(r^s & "若" r^s divides n, 0 & "否则"). $]

#proof[把指数和按 $s$ 次幂除数分组，再用 Möbius 函数反演；第二个和式表明该值是实整数。]

和 $c_r^s(n)$ 关于 $n$ 是偶函数并以 $r^s$ 为周期，$c_r^s(0) = Phi_s(r^s)$，$s = 1$ 时回到经典的 Ramanujan 和。它对互素的模数相乘；当 $r = p^k$ 时，若 $p^(k s) divides n$ 则取 $p^((k-1) s) (p^s - 1)$，若 $p^((k-1) s) divides n$ 而 $p^(k s) divides.not n$ 则取 $-p^((k-1) s)$，其余情形为 $0$。此外 $abs(c_r^s(n)) <= Phi_s(r^s)$，并且对 $d, t divides r$ 有正交关系 $sum_(m=1)^(r^s) c_d^s(m) c_t^s(m) = delta_(d, t) r^s Phi_s(d^s)$。

#theorem[关于模数的 Dirichlet 级数][设 $s >= 1$，$n >= 1$，$w in bb(C)$ 且 $op("Re")(w s) > 1$，则
$ sum_(r=1)^infinity frac(c_r^s(n), r^(w s)) = frac(sigma_(1 - w, s)(n), op("zeta")(w s)), quad sigma_(x, s)(n) = sum_(d^s divides n) d^(s x). $]

#proof[代入除数和表达式并交换求和次序，绝对收敛性由 $abs(c_r^s(n)) <= sigma_(1, s)(n)$ 保证。]

最后考虑超丰数。称正整数 $n$ 为超丰数，若存在 $epsilon > 0$ 使 $sigma_1(n) / n^epsilon >= sigma_1(m) / m^epsilon$ 对一切正整数 $m$ 成立，并记 $G(n) = sigma_1(n) / (n "log"("log" n))$。

#theorem[Robin 判别准则与 Wu 定理][黎曼猜想成立，当且仅当对每个整数 $n > 5040$ 有 $G(n) < e^gamma$；当且仅当该不等式对每个大于 $5040$ 的超丰数成立；也当且仅当它对 Wu 分类中第二类的每个 $n > 5040$ 成立。]

#proof[若黎曼猜想不成立，Robin 的振荡定理给出任意大的超丰数 $n$ 使 $G(n) > e^gamma$；反向则借助 Littlewood 关于 Chebyshev 函数 $theta(x)$ 的振荡定理，把问题归结到超丰数中的第二类。]

阈值 $5040$ 是精确的，因为该不等式在 $n = 5040$ 处不成立；无条件地，每个素数 $p >= 29$ 都满足 $G(p) < e^gamma$。Wu 分类中的第二类以及第一、二类的并都是无限集；从第三类中的每个 $N$ 出发，令 $q$ 为大于 $N$ 的最大素因子的最小素数，则相应的素数进入跃变 $M_1(q)$ 满足 $N < M_1(q)$。在黎曼猜想下，Ramanujan 的归一化量在充分大的超丰数上被夹在两个常数 $c_1$ 与 $c_2$ 之间，偏差可以任意小。
