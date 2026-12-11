== 中心 Cantor 集、中心 Hausdorff 测度与函数图形的维数

设 $0 <= alpha < 1$，在 $bb(R)$ 上反复作用两个相似映射 $phi_0 (x) = frac(1-alpha, 2) x$ 与 $phi_1 (x) = frac(1+alpha, 2) + frac(1-alpha, 2) x$，并记 $C_0 (alpha) = [0, 1]$。

#definition[中心 Cantor 集][
第 $n$ 层预 Cantor 集由 $C_n (alpha) = phi_0 (C_(n-1)(alpha)) union phi_1 (C_(n-1)(alpha))$ 给出，中心 Cantor 集定义为 $C_alpha = inter.big_(n >= 0) C_n (alpha)$。
]

序列 $C_n (alpha)$ 递减，每个 $C_n (alpha)$ 恰为 $2^n$ 个长为 $((1-alpha)/2)^n$ 的闭区间之并，而 $[0, 1] without C_alpha$ 恰是各层挖去的开间隙之并。因此 $C_alpha$ 紧且自相似，$alpha = 1/3$ 时它就是经典的三进 Cantor 集。在任一分支区间上，$C_alpha$ 的最小元与最大元是分支端点，任意两个有界间隙彼此分离。所用的一般工具是：紧集乘积的可数递降交在连续映射下的像等于各层像之交。

中心 Hausdorff 测度要求覆盖球的球心落在被覆盖的集合中，球形 Hausdorff 测度则只限制球的直径。

#definition[中心与球形 Hausdorff 测度][
设 $X$ 为伪度量空间。对 $S subset X$ 与 $delta > 0$，令 $C_delta^s (S)$ 为一切满足 $S subset union.big_n overline(B)(x_n, r_n)$、$0 < r_n$、$2 r_n <= delta$ 的可数覆盖上 $sum_n (2 r_n)^s$ 的下确界，其中中心覆盖要求 $x_n in S$，球形覆盖不作此要求。令 $C_0^s (S) = sup_(delta > 0) C_delta^s (S)$，并令 $C^s (A) = sup_(E subset A) C_0^s (E)$；球形外测度 $cal(H)_"sph"^s$ 由相应的 $delta$-尺度预测度对 $delta$ 取上确界得到。
]

#theorem[中心测度、球形测度与经典测度的比较][
对 $s >= 0$，$C_0^s$ 可数次可加且对闭包单调，$C^s$ 与 $cal(H)_"sph"^s$ 在度量空间上都是度量外测度，并限制为 Borel 测度。它们与经典 Hausdorff 测度满足
$ cal(H)^s (S) <= C_0^s (S) <= 2^s cal(H)^s (S), quad cal(H)^s (S) <= cal(H)_"sph"^s (S) <= 2^s cal(H)^s (S). $
$K$-Lipschitz 映射给出 $K^s$ 倍的估计，而比为 $r > 0$ 的双射相似给出精确等式 $C^s (h(S)) = r^s C^s (S)$。零维球形测度是计数测度，且 $C_0^1 ([0, 1]) = cal(H)_"sph"^1 ([0, 1]) = 1$。
]

若在 $A$ 的每点处有任意小的闭球满足 $c (2 r)^s <= mu(overline(B)(x, r))$，则 $mu(A)$ 由 $c$ 与 $C^s (A)$ 控制，这是中心 Vitali 上密度定理的内容。

#theorem[Newhouse 厚度与和集][
设 $K subset bb(R)$ 紧，$tau >= 0$。若对 $K$ 的每个有界间隙 $(u, v)$，其左右两侧的桥长都至少为 $tau (v-u)$，则称 $K$ 的 Newhouse 厚度至少为 $tau$。若非空紧集 $F_0, dots, F_(k-1)$ 的厚度为正且其间隙尺度逐层分离，则 $F_0 + dots + F_(k-1)$ 是闭区间。特别地，若两个紧集的厚度之积不小于 $1$，且互不落在对方的无界间隙中，则其和集含有区间。
]

当 $0 < alpha < 1$ 时，$C_alpha$ 的厚度至少为 $frac(1-alpha, 2 alpha)$；经典三进 Cantor 集的厚度至少为 $1$ 但达不到 $2$，两点集则没有正厚度。在分支限制上，厚度沿严格单调的双 Lipschitz 映射保持。

设 $(f_i)_(i in iota)$ 是 $bb(R)^n$ 上有限个压缩相似映射，压缩比 $r_i in (0, 1)$，$|iota| >= 2$，相似维数 $s$ 由 $sum_i r_i^s = 1$ 确定。在符号空间 $iota^bb(N)$ 上取概率为 $r_i^s$ 的 Bernoulli 乘积测度，经编码映射推前得到支撑在吸引子 $E$ 上的自然自相似概率测度 $mu^*$。它满足 $mu^* = sum_i r_i^s (f_i)_* mu^*$，并且是满足这一等式的概率测度中唯一的一个。

#theorem[自相似测度的密度公式][
记闭球密度为 $theta_mu^s (x, d) = mu(overline(B)(x, d)) / (2 d)^s$。在开集条件下，$cal(H)^s (E)$ 严格为正且有限，$mu^*$ 与限制在 $E$ 上且具有相似伸缩性的测度成比例，并且
$ C^s (E) = lr(( sup_(x in E, d > 0) theta_(mu^*)^s (x, d) ))^(-1). $
对球形测度有 $cal(H)_"sph"^s (E) <= theta_(mu^*)^s (x, d)^(-1)$，并有相应的密度刻画。
]

更精细的尺度由规范函数给出。对规范函数 $f$，令 $cal(H)^f_delta (E)$ 为直径不超过 $delta$ 的可数覆盖上 $sum_n w_f (op("diam")(t_n))$ 的下确界，并令 $cal(H)^f (E) = sup_(delta > 0) cal(H)^f_delta (E)$。取对数规范函数 $h_s (r) = (log(1/r))^(-s)$（$0 < r < e^(-1)$），则 $h_s (lambda r) / h_s (r) -> 1$，故 $cal(H)^(h_s)$ 在相似变换下不变。定义对数 Hausdorff 维数为
$ "dim"_("log") (E) = inf lr(\{ s > 0 | cal(H)^(h_s) (E) = 0 \}). $
若 $0 < cal(H)^(h_s) (E) < infinity$，则 $"dim"_("log") (E) = s$；可数集的对数维数为 $0$，而具有正 $alpha$ 维 Hausdorff 测度的集合对数维数为 $infinity$。

最后考虑函数图形，记 $f$ 在 $s$ 上的图形为 $Gamma_f (s)$。投影给出 $"dim"_H (s) <= "dim"_H (Gamma_f (s))$，反 Lipschitz 映射不减维数，而 Lipschitz 函数的图形与定义域双 Lipschitz 等价，故各种维数相同。若 $f$ 的其余坐标在 $s$ 上 Lipschitz，则坐标投影与剪切映射都是图形之间的双 Lipschitz 映射，各坐标图形的 Hausdorff 维数因而相等。

#theorem[有界变差与 Hölder 图形的维数][
设 $a < b$，$f : [a, b] -> E$ 取值于度量空间。若 $f$ 有界变差或绝对连续，则 $Gamma_f ([a, b])$ 的 Hausdorff 维数、packing 维数与上下盒维数都等于 $1$。若 $f$ 为 $sigma$-Hölder 函数，则实值情形 $overline("dim")_B Gamma_f ([a, b]) <= 2 - sigma$，取值于 $bb(R)^M$ 时上界为 $1 + M (1 - sigma)$。
]

若 $f$ 在 $[a, b]$ 上连续且 $sup_n 2^(n(alpha-1)) sum_k "osc"(f, I_(n, k)) < infinity$，则 $overline("dim")_B Gamma_f ([a, b]) <= 2 - alpha$；反之，$overline("dim")_B Gamma_f ([a, b]) <= 1 + beta$ 当且仅当对每个 $alpha < 1 - beta$ 上述加权和有界，即 $f$ 属于每个二进振荡空间 $V_alpha ([a, b])$。若对每个 $t_1$ 与 $0 < delta <= delta_0$ 都存在 $t_2$ 使 $abs(t_1 - t_2) <= delta$ 且 $abs(f(t_1) - f(t_2)) >= c delta^sigma$，则 $2 - sigma$ 是其图形盒维数的下界。
