== 多重 Eisenstein 级数与多重除数生成级数

设 $q$ 为满足 $abs(q) < 1$ 的复数，$tau$ 为上半平面中的复数。指标组 $(k_1, dots, k_r)$ 中的指标均取正整数，$r = 0$ 时视为空指标组。

#definition[多重除数生成级数][
$ g_(k_1, dots, k_r)(q) = sum_(m_1 > dots > m_r > 0, n_1, dots, n_r > 0) product_(i=1)^r frac(n_i^(k_i - 1), (k_i - 1)!) q^(m_i n_i), $
其中 $m_i$ 严格递减，而 $n_i$ 各自独立地取遍正整数；空指标组给出 $g_emptyset(q) = 1$。
]

深度一与深度二的级数分别记作 $g_k(q)$ 与 $g_(a,b)(q)$，其中
$ g_k(q) = sum_(m, n > 0) frac(n^(k-1), (k-1)!) q^(m n). $
归一化系数 $A_r(q) = r! g_(r+1)(q)$ 与 $A_(r,s)(q) = r! s! g_(r+1,s+1)(q)$ 是下文双变量恒等式的基本系数；把 $T(X)$ 中的 $X$ 换成 $X + Y$ 时，其系数由 $g_(n+1)(q)$ 乘以二项式系数给出。

#definition[多重 Eisenstein 级数][
正锥 $bb(H) union bb(R)_(>0)$ 由虚部为正、或虚部为零而实部为正的复数组成；记 $lambda_1 succ lambda_2$ 当且仅当 $lambda_1 - lambda_2$ 属于该正锥。对 $tau in bb(H)$，把 $(m, n) in bb(Z) times bb(Z)$ 送到 $m tau + n$，并令
$ G_(k_1, dots, k_r)(tau) = sum_(lambda_1 succ dots succ lambda_r succ 0, lambda_i in bb(Z) tau + bb(Z)) product_(i=1)^r lambda_i^(-k_i). $
深度一与深度二的情形分别记作 $G_k(tau)$ 与 $G_(a,b)(tau)$。这一定义采取下降约定：格点按正锥给出的严格序排列，最外层指标对应最大的格点。当 $r = 0$ 时级数恒等于 $1$。
]

格点序的选取同时决定了与多重 zeta 值及多重除数级数相联系的方式。绝对收敛的权重条件 $k_1 >= 3$、$k_2, dots, k_r >= 2$ 保证了逐项运算与重排的合法性。

#theorem[绝对收敛与除数和展开][
若 $k_1 >= 3$ 且 $k_2, dots, k_r >= 2$，则定义多重 Eisenstein 级数的多重和在 $tau in bb(H)$ 上无条件绝对收敛。对任意深度与任意正整数指标组，多重除数生成级数在 $abs(q) < 1$ 内无条件绝对收敛；特别地
$ g_k(q) = frac(1, (k-1)!) sum_(n=1)^infinity sigma_(k-1)(n) q^n, quad sigma_(k-1)(n) = sum_(d divides n) d^(k-1). $
]

#proof[正锥中的格点按虚部与实部的大小分别估计，各重求和的绝对值由首项指数 $k_1 >= 3$ 与其余指数 $k_i >= 2$ 控制。除数级数的绝对收敛来自 $abs(q)^(m n)$ 的几何估计，展开式则把 $q^(m n)$ 的同类项按乘积 $m n$ 合并。]

#theorem[Fourier 展开][
对 $k >= 3$ 与 $tau in bb(H)$，令 $q = e^(2 pi i tau)$，则 $abs(q) < 1$ 且
$ G_k(tau) = "zeta"(k) + (-2 pi i)^k g_k(q). $
对 $a >= 3$ 与 $b >= 2$，$G_(a,b)(tau)$ 展开为常数项 $"zeta"(a,b)$ 与一个 $q$-幂级数之和，该幂级数的系数由二重除数生成级数及其变体给出。
]

#proof[把格点按 $m tau + n$ 中 $m$ 的符号分成两部分：$m = 0$ 的部分给出 zeta 值，其余部分按 $q$ 的幂次逐项比较。深度二的情形对两层格点重复同一分解，其中用到 $"zeta"(2) = pi^2 / 6$。]

在形式幂级数环 $bb(C)[[X, Y]]$ 中令
$ T(X) = sum_(r >= 0) g_(r+1)(q) X^r, quad T(X, Y) = sum_(r, s >= 0) g_(r+1, s+1)(q) X^r Y^s, $
并记
$ Delta(X, Y) = sum_(u, v_1, v_2 > 0) e^(v_1 X + v_2 Y) q^(u (v_1 + v_2)), quad R_0(X + Y) = sum_(m > 0) e^(m (X + Y)) frac(q^m, (1 - q^m)^2). $
其中 $R_0$ 是 shuffle 型恒等式的余项级数，深度一的相应余项为 $frac(1, r!) sum_(m, u >= 1) u m^r q^(u m)$。这些级数在 $abs(q) < 1$ 时绝对收敛，因而可以看成 $bb(C)[[X, Y]]$ 中的元素；$T(X + Y)$ 的系数由 $T(X)$ 的系数经二项式展开得到。

#proposition[Bachmann–Kühn 恒等式][
对 $abs(q) < 1$，在 $bb(C)[[X, Y]]$ 中有
$ T(X) T(Y) = T(X, Y) + T(Y, X) + Delta(X, Y). $
]

#proof[比较两侧 $X^r Y^s$ 的系数。左侧的和按 $m_1$ 与 $m_2$ 的大小关系分成三种情形：$m_1 > m_2$ 与 $m_2 > m_1$ 分别给出 $T(X, Y)$ 与 $T(Y, X)$，而 $m_1 = m_2$ 给出对角项 $Delta$。]

最后在两个字母生成的有理自由结合代数 $frak(H) = bb(Q) chevron.l x, y chevron.r$ 中采用下降约定：$z_k = x^(k-1) y$，指标列 $(k_1, dots, k_r)$ 对应字 $x^(k_1-1) y dots x^(k_r-1) y$，相应的下降多重 zeta 值为
$ "zeta"(k_1, dots, k_r) = sum_(m_1 > dots > m_r > 0) m_1^(-k_1) dots m_r^(-k_r). $
字母反转 $w mapsto w^("rev")$ 给出 $frak(H)$ 上的对合线性映射。子代数 $frak(H)^(>=2) = bb(Q) chevron.l z_2, z_3, dots chevron.r$ 由指标不小于二的生成元张成，而 $frak(H)^1_("desc") = bb(Q) + frak(H) y$。任意定义在指标列上的函数都唯一延拓为线性映射，它把 $1$ 送到空指标组上的值、把下降字送到相应指标列上的值。深度一的 shuffle 乘积可以显式算出：对 $a, b >= 1$，
$ z_a op("sh") z_b = sum_(j=0)^(a-1) binom(b-1+j, j) z_(b+j) z_(a-j) + sum_(j=0)^(b-1) binom(a-1+j, j) z_(a+j) z_(b-j). $

#theorem[双 shuffle 关系][
记 $u * v$ 与 $u op("sh") v$ 分别为下降的 stuffle 乘积与 shuffle 乘积，并令 $op("ds")(u, v) = u * v - u op("sh") v$。则对 $u, v in frak(H)^(>=2)$ 有 $"zeta"(op("ds")(u, v)) = 0$，更一般的下降子空间中的元素满足同一关系。
]

#proof[把 $u$ 与 $v$ 展开为下降字的线性组合。stuffle 乘积由级数中求和指标的重合与分离得到，shuffle 乘积由同一多重 zeta 值的另一种分解得到，两者在可容许指标上逐项相等。]
