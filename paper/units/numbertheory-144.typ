== Kloosterman zeta 级数的亚凸延拓与指数的最优性

设 $N$ 为正整数，$a : bb(N) -> bb(C)$ 为复数列。Kloosterman zeta 级数定义为
$ Z(s; N, a) = sum_(j=0)^infinity ((j+1) N)^(-2 s) a(j+1) $，
其 $M$ 阶部分和记作 $Z_M(s; N, a)$。令 $A(j) = sum_(m=0)^(j-1) a(m+1)$，与之相伴的 Abel 差分级数为
$ Z_"Abel"(s; N, a) = N^(-2 s) sum_(j=0)^infinity A(j+1) ((j+1)^(-2 s) - (j+2)^(-2 s)) $。

#definition[线性模增长与亚凸相消][称 $a$ 具有线性模增长，若存在 $B >= 0$ 使 $norm(a(j)) <= B j$ 对一切 $j >= 1$ 成立。称 $a$ 具有亚凸 Kloosterman 相消，若存在 $delta in (0, 3/2)$ 与 $C > 0$，使 $norm(sum_(j=0)^(M-1) a(j+1)) <= C M^(3/2 - delta)$ 对一切 $M$ 成立。]

这些条件在实际的 Kloosterman 序列上成立。设 $h divides op("gcd")(N, 24)$，定义 $Gamma_0(N)$ 的级扭曲乘子 $psi_(N,h,c)(d) = e_(N h)(-c d)$；当 $op("gcd")(abs(d), N) = 1$ 时有 $d^2 equiv 1 mod h$。再令
$ a_(k,N,h)(j) = S_(eta^(-3))(k, j N; psi_(N,h,j N)) $。

#lemma[$eta^(-3)$ 乘子 Kloosterman 和的界][若乘子 $psi$ 在模 $c$ 的既约剩余系上满足 $norm(psi(d)) <= 1$，则 $norm(S_(eta^(-3))(k, c; psi)) <= phi(c)$，特别地不超过 $c$。]
#proof[把和式按既约剩余系展开，逐项用乘子的模不超过一来估计；按模数本身估计则得到第二个界。]

于是 $norm(a_(k,N,h)(j)) <= N j$，即该序列具有线性模增长，且常数与频率 $k$ 无关。

#theorem[亚凸 Abel 延拓][设 $N > 0$，且 $a$ 具有线性模增长与亚凸 Kloosterman 相消，相消指数为 $delta$。则 $Z(s; N, a)$ 在 $op("Re") s > 1$ 上绝对收敛并全纯；$Z_"Abel"(s; N, a)$ 在 $op("Re") s > 3/4 - delta/2$ 上绝对收敛并全纯，且部分和 $Z_M(s; N, a)$ 在该区域上收敛到 $Z_"Abel"(s; N, a)$，两者在 $op("Re") s > 1$ 上相等。因此存在 $sigma_0 < 3/4$ 与 $op("Re") s > sigma_0$ 上的全纯函数 $F$，使 $F$ 在 $op("Re") s > 1$ 上等于 $Z$，并且 $lim_(M -> infinity) Z_M(3/4; N, a) = F(3/4)$。]
#proof[线性模增长给出 $op("Re") s > 1$ 上的绝对收敛。对部分和作 Abel 分部求和，相消界把部分和的贡献压缩为相邻幂之差，从而把收敛区域推进到 $op("Re") s > 3/4 - delta/2$；在 $op("Re") s > 1$ 上两种表示由绝对收敛的级数重排给出相等。]

若序列族 $a_k$ 一致地满足 $norm(a_k(j)) <= B (1 + abs(k))^(A_0) j$ 以及带因子 $(1 + abs(k))^A$ 的相消界，则上述延拓对 $k$ 一致：全纯函数 $F_k$、阈值 $sigma_0 < 3/4$ 与常数可以统一选取。

延拓中的阈值是精确的。

#theorem[阈值的精确性][取 $N = 1$。序列 $a(j) = j$ 具有线性模增长，但不具有亚凸相消，其部分和在 $s = 3/4$ 处发散，故不能越过 $3/4$ 延拓；序列 $a(j) = j^2$ 不具有线性模增长。另一方面，对每个 $k in bb(Z)$，$a_k^"exp"(j) = 2^abs(k) (-1)^j$ 具有亚凸相消并在 $N = 1$ 时逐点可延拓，但该族不满足多项式一致的模增长、相消与延拓；而 $a_k^"poly"(j) = (k+1)(-1)^j$ 同时满足这三项一致条件。]
#proof[无相消时部分和的实部主项增长过快，交错序列的部分和则有界；指数权使模增长随 $k$ 指数增长，而多项式权只带来多项式依赖。]

指数 $(k-1)/2$ 在超 Kloosterman 和的界中同样是最优的。设 $E$ 为有限域，$psi$ 为其上的加性特征，记
$ M_k(E, psi) = op("max")_(a in E^times) norm("Kl"_k(psi; a)) $。

#theorem[Plancherel 最优性][设 $abs(E) >= 3$，$k >= 1$，且 $psi != 1$。则
$ sqrt(((abs(E) - 2) abs(E)^k + 1) / (abs(E) - 1)^2) <= M_k(E, psi) $，
并且 $ (sqrt(3) / 2) abs(E)^((k - 1)/2) < M_k(E, psi) $。Deligne 界 $norm("Kl"_k(psi; a)) <= k abs(E)^((k - 1)/2)$ 对一切 $a in E^times$ 成立，当且仅当它对最大模 $M_k(E, psi)$ 成立。进一步，对任意 $k >= 1$、$theta < (k - 1)/2$ 与 $C in bb(R)$，存在素数 $p$ 使 $M_k(bb(F)_p, psi_p) > C p^theta$。]
#proof[对 $a$ 求和并用特征的正交性得到均方根下界，再与初等代数不等式比较得到严格形式；在素域上令 $p$ 增大，严格下界即排除了任何低于 $(k-1)/2$ 的指数。]

最后考虑合数模数与不完全和。

#theorem[平方自由模数的 Weil 界与不完全逆和][对素数 $p$ 有 $norm(S(u, v; p)) <= 2 sqrt(p) sqrt(op("gcd")(abs(u), abs(v), p))$。若 $c$ 平方自由，且每个素因子 $p divides c$ 都满足 $k = 2$ 的 Deligne 界，则模 $c$ 的 Kloosterman 和满足相应的 Weil 型界。又设素数 $p$ 满足 $k = 2$ 的 Deligne 界，$p divides.not a$，则不完全模逆和 $sum_x psi_p(a x^(-1))$，其中 $x$ 遍历区间 $[M+1, M+H]$ 中不被 $p$ 整除的整数，可写成该区间的离散 Fourier 系数与 Kloosterman 和 $S(a, h; p)$ 的线性组合，从而满足 Pólya–Vinogradov 型界。]
#proof[素数情形由非退化 Weil 界与退化情形合并得到；合数情形用中国剩余定理分解，并配以平方逆扭曲。Fourier 展开后逐项代入 Weil 界，再用区间 Fourier 系数的几何级数估计求和。]

#example[模 $3$ 的见证][在 $bb(F)_3$ 上，$k = 2$ 时 Deligne 界成立，这激活了 $c = 3$ 的合数 Weil 界与 $p = 3$ 的 Pólya–Vinogradov 界；而 $k = 0$ 时 $"Kl"_0(psi_3; 1) = 1 > 0$，Deligne 界不成立。]
