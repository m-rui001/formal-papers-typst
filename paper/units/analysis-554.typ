== 最小 Toeplitz 核与模型空间上的乘子

设 $bb(T)$ 为单位圆周，$m$ 为其上的归一化 Haar 测度，$H^2(bb(T))$ 是 $L^2(bb(T))$ 中负 Fourier 系数全为零的函数构成的闭子空间。记 $e_n(t) = e^(2 pi integral)$，则 $H^2(bb(T))^perp$ 恰由形如 $e_(-1) overline(g)$（$g in H^2(bb(T))$）的函数组成。对 $h in L^infinity(bb(T))$，Toeplitz 算子 $T_h$ 是先乘以 $h$ 再正交投影回 $H^2(bb(T))$ 所得到的算子。

#definition[内乘子、外函数与 Toeplitz 核][
称 $I in L^infinity(bb(T))$ 为内乘子，若它几乎处处模为 $1$ 且把某个外函数映入 $H^2(bb(T))$。称 $O in H^2(bb(T))$ 为外函数，若它不含非平凡的内因子。每个非零的 $f in H^2(bb(T))$ 均可写成 $f = T_I O$，其中 $I$ 为内乘子而 $O$ 为外函数。
]

#lemma[Smirnov 外除法][
设 $O in H^2(bb(T))$ 为外函数，$r in L^2(bb(T))$。若对所有 $n < 0$ 有 $hat(r O)(n) = 0$，则 $r in H^2(bb(T))$；等价的积分形式给出同样的结论。又若 $h in L^infinity(bb(T))$，$p, q in H^2(bb(T))$，$q$ 为外函数，且 $h q = p$ 几乎处处成立，则 $h in H^infinity(bb(T))$；若 $h$ 几乎处处模为 $1$，则它是内乘子，而当 $overline(h) in H^infinity(bb(T))$ 时 $h$ 是模为 $1$ 的常数。
]

外性对乘积稳定：若 $p O_0 = w O_F$ 几乎处处成立，且 $w$ 与 $O_F$ 均为外函数，则 $p$ 为外函数；外函数乘以 $H^infinity(bb(T))$ 中的外乘子仍为外函数，可逆的 $H^infinity$ 乘子本身也是外函数。反过来，若 $I$ 为内乘子而 $T_I w$ 是外函数，则 $I$ 必为模为 $1$ 的常数，且 $w$ 本身是外函数。

#theorem[最小 Toeplitz 核][
对 $f in H^2(bb(T))$，令 $K_"min" (f)$ 为所有包含 $f$ 的 Toeplitz 核的交。则 $K_"min" (f)$ 是包含 $f$ 的最小 Toeplitz 核，它是 $H^2(bb(T))$ 的闭子空间，且 $K_"min" (0) = \{0\}$。设 $f = T_I O$ 是非零 $f$ 的内–外分解，则
$ u = overline(z) overline(I) overline(O) / O in L^infinity(bb(T)) $
几乎处处模为 $1$，并且
$ K_"min" (f) = ker T_u. $
特别地，$K_"min" (f)$ 与内–外分解的选取无关，并总等于某个模为 $1$ 的符号的 Toeplitz 核。
]
#proof[
符号 $u$ 的有界性与模 $1$ 性来自外函数的边界性质，而 $f in ker T_u$ 由定义直接验证。若 $f in ker T_h$，则 Smirnov 外除法连同“$T_I g in ker T_h$ 蕴含 $g in ker T_h$”给出 $ker T_u subset.eq ker T_h$，这正是所需的最小性。
]

#definition[Carleson 乘子与外 Smirnov 商][
设 $X$ 为 $H^2(bb(T))$ 的子空间。称可测函数 $k : bb(T) -> bb(C)$ 为 $X$ 的 Carleson 乘子，若对每个 $f in X$ 都有 $k f in H^2(bb(T))$；这一性质对较小的子空间遗传，且 $L^infinity(bb(T))$ 中的函数是任意子空间的 Carleson 乘子。称 $k$ 为外 Smirnov 商，若它几乎处处等于两个外函数之商 $w / O$。外 Smirnov 商在零测集之外可测、几乎处处非零，逐点取倒数仍为外 Smirnov 商；非零常数与可逆的 $H^infinity$ 乘子都是外 Smirnov 商。
]

#theorem[Toeplitz 核之间的乘子与 Crofoot 定理][
设 $g, h in L^infinity(bb(T))$ 的 Toeplitz 核均非零。若 $k : bb(T) -> bb(C)$ 使乘法把 $ker T_g$ 映满 $ker T_h$，则 $k$ 是外 Smirnov 商；反之，对外 Smirnov 商 $k$，何时有 $k ker T_g = ker T_h$ 由符号 $g$ 与 $h$ 之间的相容条件刻画。取 $g = theta$、$h = psi$ 为内乘子，并设模型空间 $K_theta$ 与 $K_psi$ 均非零，即得 Crofoot 定理：把 $K_theta$ 映满 $K_psi$ 的乘子必为外 Smirnov 商；把符号乘以模为 $1$ 的常数不改变模型空间。
]

对 $u in S^1$ 与开单位圆盘中的 $a$，圆盘自同构 $psi_(u,a)(z) = u (a - z)/(1 - overline(a) z)$ 把闭单位圆盘映为自身，在圆周上模为 $1$，其逆为 $psi_(u,a)^(-1)(w) = (a - overline(u) w)/(1 - overline(a) overline(u) w)$。它在圆周上诱导同胚 $tilde(psi)_(u,a)$，而 $t mapsto psi_(u,a)(e^(2 pi i t))$ 是 $H^infinity(bb(T))$ 中的内乘子。拉回 $f mapsto f compose tilde(psi)_(u,a)$ 是 $L^infinity(bb(T))$ 上保持乘法、共轭与单位元的等距代数自同构，并保持 $H^infinity(bb(T))$ 与内乘子；其 Poisson 密度 $(1 - abs(a)^2) / abs(1 - overline(a) e^(2 pi i t))^2$ 给出 Haar 测度的变量替换公式。

#theorem[圆盘自同构与模型空间的酉等价][
复合算子 $C_psi : f mapsto f compose psi_(u,a)$ 是 $H^2(bb(T))$ 上的可逆算子，并与移位算子 $S$ 交织：$C_psi S C_psi^(-1) = T_psi$。由 Szegő 权得到的算子
$ U_psi f (z) = sqrt(1 - abs(a)^2) / (1 - overline(a) z) F_f (psi_(u,a)(z)) $
是 $H^2(bb(T))$ 上的酉算子，且满足 $U_psi (T_theta f) = T_(theta compose psi) (U_psi f)$。因此对任意内乘子 $theta$，$U_psi$ 限制为模型空间 $K_theta$ 到 $K_(theta compose psi)$ 的酉同构。
]

例如，$K_"min" (1) = ker T_(overline(z)) = bb(C) dot 1$ 是一维的，而 $z in.not K_"min" (1)$；常数函数是外 Smirnov 商而零函数不是；不属于 $L^2(bb(T))$ 的函数不是整个 $H^2(bb(T))$ 的 Carleson 乘子；非平凡的圆盘自同构确实存在，如 $psi_(1, 1/2) != "id"$。
