== 多重 zeta 值及其变体

设 $s = (s_1, dots, s_r)$ 为正整数的指标。

#definition[多重 zeta 值与星值][
$ zeta(s_1, dots, s_r) = sum_(n_1 > n_2 > dots > n_r >= 1) frac(1, n_1^(s_1) dots n_r^(s_r)) $
把严格不等号换成弱不等号 $n_1 >= n_2 >= dots >= n_r >= 1$ 所得的和记作 $zeta^ast(s_1, dots, s_r)$，称为多重 zeta 星值。
]

深度一的情形与黎曼 zeta 函数一致：$s >= 2$ 时 $zeta(s) > 0$，且它就是黎曼 zeta 函数在 $s$ 处的值。按首指标分层，可引入有界反序元组的嵌套调和和
$ S(n, r) = frac(1, n+1) sum_(n >= m_1 >= dots >= m_r >= 0) product_(i=1)^r frac(1, m_i + 1) . $

由平方根望远镜求和可得增长界 $S(n, r) <= frac(2^r, sqrt(n+1))$；因此对 $k >= 1$ 级数 $sum_(n=0)^infinity frac(S(n, r), (n+1)^k)$ 收敛，并且
$ zeta^ast(k+1, 1, dots, 1) = sum_(n=0)^infinity frac(S(n, r), (n+1)^k) , $
其中指标末尾的 $1$ 重复 $r$ 次。

#proof[把反序元组按首指标分层，对每一层用平方根望远镜求和即得增长界；收敛性与求和公式随即由分层展开得到。]

#theorem[深度二的调和 stuffle 关系][
若 $s_1 >= 2$、$s_2 >= 1$，则
$ zeta^ast(s_1, s_2) = zeta(s_1, s_2) + zeta(s_1 + s_2) . $
]
#proof[将反序对 $(n_1, n_2)$ 分成 $n_1 > n_2$ 与 $n_1 = n_2$ 两类：前者给出 $zeta(s_1, s_2)$，后者给出 $zeta(s_1 + s_2)$。]

特别地 $zeta^ast(s_1, s_2)$ 严格不同于 $zeta(s_1, s_2)$。在积分一侧，沿直线的迭代积分 $integral_a^b f_p(t) dif t dots f_1(t) dif t$ 由单步积分递推定义；它对各个形式是线性的，可以与级数交换，并满足路径反演对称。单项式核与对数幂核的积分可以精确求出，由此得到多重 polylogarithm 的迭代积分表示，例如
$ integral_0^z frac(dif t, 1 - t) dots frac(dif t, 1 - t) = frac((-log(1 - z))^r, r!) . $
实 polylogarithm $"Li"_k(z) = sum_(n=1)^infinity frac(z^n, n^k)$ 在 $k >= 2$ 时于 $[-1, 1]$ 上连续，$"Li"_2(1) = pi^2 / 6$，并满足欧拉反射恒等式。Arakawa–Kaneko zeta 函数定义为
$ zeta_k(s) = frac(1, Gamma(s)) integral_0^infinity frac(t^(s-1), e^t - 1) "Li"_k(1 - e^(-t)) dif t , $
其两变量 Hurwitz 型扩张只需在被积函数中乘上 $e^(-w t)$。

#theorem[Arakawa–Kaneko 函数在正整数处的值][
对 $k >= 1$ 与 $m >= 1$，有 $zeta_k(m) = zeta^ast(k+1, 1, dots, 1)$，其中末尾的 $1$ 重复 $m-1$ 次。特别地 $zeta_k(1) = zeta(k+1)$，而 $zeta_k(2) = zeta^ast(k+1, 1) != zeta(k+1, 1)$。
]
#proof[展开 $"Li"_k(1 - e^(-t))$ 后逐项积分，展开项的积分恰为某个 $S(n, r)$，再与上面的分层展开比较。]

带符号指标取自 $bb(N)_+ union overline(bb(N)_+)$，相应的交错欧拉和与星和定义为有限交错多重调和和的极限；当首项权的绝对值不小于 $2$ 时级数绝对收敛。深度一的情形可以完全求出：$zeta(overline(1)) = -log 2$，$zeta(overline(s)) = (2^(1-s) - 1) zeta(s)$，其中 $s >= 2$。

#theorem[全二指标的生成乘积][
对 $|z| < 1$，
$ sum_(l=0)^infinity zeta^ast(2, dots, 2) z^(2l) = product_(k=1)^infinity lr((1 - frac(z^2, k^2)))^(-1) = frac(pi z, sin(pi z)) , $
其中指标由 $l$ 个 $2$ 组成。
]
#proof[有限区间上的生成函数是乘积 $product_(k=m)^n (1 - z^2 / k^2)^(-1)$，令 $n$ 趋于无穷再代入欧拉正弦乘积公式。]

同一乘积给出 $zeta(2, dots, 2) = pi^(2m) / (2m+1)!$（$m$ 个 $2$）以及 $zeta^ast(2, dots, 2) = -2 zeta(overline(2m))$。另一方面，Nielsen 型值有积分表示
$ zeta(k+2, 1, dots, 1) = integral_0^1 frac((-log t)^k, k!) frac((-log(1-t))^(n+1), (n+1)!) frac(dif t, t) , $
其中末尾的 $1$ 重复 $n$ 次；分部积分给出对偶 $zeta(k+2, 1, dots, 1) = zeta(n+2, 1, dots, 1)$，其特例为欧拉恒等式 $zeta(2, 1) = zeta(3)$。

#definition[有限多重 zeta 值][
设 $cal(A)$ 是环族 $product_p bb(Z) / p bb(Z)$ 对有限支撑理想作商所得的 Kontsevich–Kaneko–Zagier 环。对半域 $K$ 令
$ H_M^(K)(k_1, dots, k_r) = sum_(1 <= n_1 < dots < n_r <= M) product_(j=1)^r n_j^(-k_j) , $
则 $zeta_(cal(A))(k_1, dots, k_r)$ 是由 $H_(p-1)^(bb(Z) / p bb(Z))(k_1, dots, k_r)$ 逐素数表示的元；把上界换成 $(p-1)/2$ 即得二阶版本 $zeta_(cal(A))^(2)$。
]

#theorem[有限多重 zeta 值的双 shuffle 关系][
在 Hoffman 代数 $frak(H) = bb(Q) chevron.l x, y chevron.r$ 的子代数 $frak(H)^1 = bb(Q) + y frak(H)$ 上，
$ zeta_(cal(A))(f * g) = zeta_(cal(A))(f) zeta_(cal(A))(g), quad zeta_(cal(A))(f "sh" g) = zeta_(cal(A))(f rho(g)) , $
其中 $*$ 是调和 stuffle 积，$"sh"$ 是 shuffle 积，$rho$ 是带符号的指标反演；stuffle 关系对二阶版本同样成立。
]
#proof[对截断多重调和和在半域中逐项展开乘积与 shuffle 和，再对素数逐个作商。]

深度一的经典有限值满足 $zeta_(cal(A))(k) = 0$（$k >= 1$）；二阶版本在偶数权处消失，并满足 $zeta_(cal(A))^(2)(k) = (2 - 2^k) Z_(cal(A))(k)$，其中 $Z_(cal(A))(n)$ 由伯努利数 $B_(p-n) / n$ 逐素数给出，而 $zeta_(cal(A))(1, n-1) = n Z_(cal(A))(n)$。在由若干个 $2$ 夹着一个 $1$ 的块指标上，二阶有限值有显式的二项式闭式。

在 Hoffman 代数的形式幂级数环上，shuffle 积与 stuffle 积按系数延拓，并有 Ihara–Kaneko–Zagier 自同构 $Phi_(c t)^("sh")$ 与 $Phi_(c t)^(*)$，满足
$ F "sh" (1 - c y t)^(-1) = Phi_(c t)^("sh")(F) (1 - c y t)^(-1), quad F * (1 - c y t)^(-1) = Phi_(c t)^(*)(F) (1 - c y t)^(-1) . $

分圆多重 $q$-调和和有精确闭式
$ z_n(2, dots, 2; zeta) = frac((-1)^r, n(r+1)) binom(n+r, 2r+1) (1 - zeta)^(2r) , $
指标由 $r$ 个 $2$ 组成；全三的情形由类似的二项式系数给出。当所有指数至少为 $2$ 时，$n -> infinity$ 的极限是多重 zeta 值的显式双线性组合。最后，重复三次指标的生成函数 $sum_(l=0)^infinity zeta(3, dots, 3) t^l = product_(j=1)^infinity (1 + t / j^3)$ 的零点恰为负立方数 $-m^3$，且都是单零点；而在动机欧拉和代数中，若 $overline(1)$ 不出现在指标中，则一阶无穷小余作用为零，并且有 Zhao 的交错求值 $8^ell zeta(\{1, overline(2)\}_ell) = zeta(\{3\}_ell)$，其首例为 $8 zeta(1, overline(2)) = zeta(3)$。
