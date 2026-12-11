== 有界秩 Bohr 集与紧群上的和集定理

设 $G$ 为拓扑交换群，采用加法记号，其连续特征指取值于单位圆周群的连续同态。

#definition[Bohr 集][
设 $Lambda$ 为 $G$ 的有限连续特征族，$eta > 0$。令
$ B(Lambda; eta) = lr(\{ x in G | forall gamma in Lambda, norm(gamma(x) - 1) < eta \}) $。
若 $B = B(Lambda; eta)$ 且 $Lambda$ 的基数不超过 $k$，则称 $B$ 为秩 $k$、半径 $eta$ 的 Bohr 集；若集合 $S$ 包含这样的 $B$，则称 $S$ 包含一个 Bohr 集。秩 $k$ 的 Bohr 集等价于由 $k$ 个带指标的连续特征截出的集合；特征足够多时，“不超过 $k$”可换成“恰为 $k$”。
]

#theorem[基本性质][
对任意有限特征族 $Lambda$ 与正半径：$B(Lambda; eta)$ 是 $G$ 中含零元的开对称集，并且
$ B(Lambda; eta_1) + B(Lambda; eta_2) subset B(Lambda; eta_1 + eta_2) $，特别地
$ B(Lambda; eta / 4) - B(Lambda; eta / 4) + B(Lambda; eta / 4) - B(Lambda; eta / 4) subset B(Lambda; eta) $。
此外，对任意秩 $k$、半径 $eta$ 的 Bohr 集 $B$，存在基数不超过 $(2 floor(2 / eta) + 3)^(2k)$ 的有限集 $F subset G$，使 $G = union.big_(t in F) (t + B)$。
]

#proof[前几条由特征是连续同态及三角不等式直接得到。覆盖结论只需在每个特征坐标上取圆周的 $eta$-网，再对各坐标组合选取代表元。]

Bohr 集对连续同态的原像稳定：若 $phi : G -> H$ 连续，则 $H$ 中秩 $k$、半径 $eta$ 的 Bohr 集的原像仍是 $G$ 中秩 $k$、半径 $eta$ 的 Bohr 集；拓扑同构则把 Bohr 集映为同秩同半径的 Bohr 集。空集不是 Bohr 集，因为 Bohr 集总含零元。

下面转向紧群。设 $K$ 为紧 Hausdorff Borel 交换群，$mu_K$ 为其归一化 Haar 概率测度，也是 $K$ 上唯一的不变概率测度。对 $f in L^2(K)$ 记
$ hat(f)(gamma) = integral f(x) overline(gamma(x)) dif mu_K $。
特征族构成 $L^2(K)$ 的标准正交基，因而有极化 Parseval 恒等式
$ sum_gamma overline(hat(f)(gamma)) hat(g)(gamma) = integral overline(f(x)) g(x) dif mu_K $；
特别地，模不小于 $theta$ 的 Fourier 系数的个数不超过 $floor(1 / theta^2)$。卷积
$ (f * g)(x) = integral f(y) g(x - y) dif mu_K $
把两个 $L^2$ 函数映为连续函数，且支集含于两个因子支集的和集。

将圆周等分为 $M$ 段半开弧，以各 $gamma(x)$ 所在弧段的编号为指标，得到 $(Lambda, M)$ 截出的有限分片；其上的条件期望即分片平均 $cal(E)_(Lambda, M) f$。

#lemma[分片平均的增量][
若 $Lambda_1 subset Lambda_2$ 且 $M_1 divides M_2$，则
$ integral (cal(E)_(Lambda_2, M_2) f - cal(E)_(Lambda_1, M_1) f)^2 dif mu_K = integral (cal(E)_(Lambda_2, M_2) f)^2 dif mu_K - integral (cal(E)_(Lambda_1, M_1) f)^2 dif mu_K $。
若残差 $f - cal(E)_(Lambda, M) f$ 在特征 $chi$ 处的 Fourier 系数的模不小于 $theta > 0$，则把 $(Lambda, M)$ 细化为 $(Lambda union \{chi\}, M ceil(16 / theta))$ 后，$integral (cal(E) f)^2 dif mu_K$ 的增量严格大于 $theta^2 / 4$。
]

#proof[第一条是条件期望在嵌套分片上的正交性。第二条中，新增特征把 $chi$ 所在的弧段切得更细，弧段长度与 $theta$ 的比较给出严格增量。]

若 $y in B(Lambda; eta)$，平移 $y$ 使分片平均的 $L^1$ 范数改变至多 $2 abs(Lambda) M eta$。反复使用增量引理，至多加入 $ceil(4 / theta^2) + 1$ 个特征即可使残差的所有 Fourier 系数小于 $theta$；结合 $L^2$ 范数的单调性，对任意 $epsilon > 0$ 与递减的正阈值函数 $F$，即得正则分解，其特征数与弧段数的界只依赖于 $epsilon$ 与 $F$。

#theorem[紧群 Bogolyubov 定理][
设 $K$ 为紧交换群，$f : K -> [0, 1]$ 可测且 $integral f dif mu_K >= delta > 0$。则 $(f * f^*) * (f * f^*)$ 的支集包含一个秩不超过 $floor(2 / delta^2)$、半径 $sqrt(2)$ 的 Bohr 集，其中 $f^*(x) = f(-x)$。特别地，若 $A subset K$ 的 Haar 概率不小于 $delta$，则 $A - A + A - A$ 包含这样的 Bohr 集。
]

#proof[该卷积的 Fourier 系数是 $abs(hat(f)(gamma))^4$，在 $f$ 的大谱之外为零；取大谱为特征族、半径 $sqrt(2)$ 即得结论。]

同一方法还可处理像与三重和集：若 $phi : K -> L$ 的像指数不超过 $m$，则秩 $k$、半径 $eta$ 的 Bohr 集的像包含一个半径 $sqrt(2)$ 的 Bohr 集，秩由 $k, eta, m$ 显式给出；若 $f, g$ 的平均不小于 $delta_1, delta_2$，而 $h_1, dots, h_r$ 几乎处处满足 $sum_i h_i >= 1$，则某个 $(f * g) * h_i$ 的支集包含一个 Bohr 集。

组合 Brauer 引理是分割型结论的组合核心：对交换群、正整数 $r$ 与可交换的自同态 $phi_1, phi_2$，存在只依赖于 $r$ 的维数阈值（由多维 Hales-Jewett 定理递归给出），使任意 $r$-染色与足够长的元组中都含单色的 Brauer 组态。

#theorem[紧群分割 Brauer 定理][
存在只依赖于正整数 $r, m_1, m_2$ 的 $k$ 与 $eta > 0$，使下述成立：设 $K$ 为紧 Hausdorff Borel 交换群，$phi_1, phi_2 : K -> K$ 为可交换的连续自同态，其像的指数分别不超过 $m_1, m_2$；又设可测函数 $rho_1, dots, rho_r : K -> [0, 1]$ 几乎处处满足 $sum_i rho_i >= 1$。则存在 $i$，使
$ lr(\{ w in K | integral integral rho_i(phi_2 v) rho_i(w + u) rho_i(u + phi_1 v) dif mu_K dif mu_K > 0 \}) $
包含一个秩 $k$、半径 $eta$ 的 Bohr 集。
]

#proof[先用代数 Brauer 引理找到单色的 Brauer 组态，再用相关积分的 Fourier 稳定性把零元处的正性沿 Bohr 集平移出去；所得秩与半径只依赖 $r, m_1, m_2$。]

取示性函数即得：存在某个 $i$ 使 $phi_1(A_i) + phi_2(A_i) - phi_2(A_i)$ 包含 Bohr 集。存在性不可加强为对每个 $i$ 成立：在 $bb(Z) / 2 bb(Z)$ 上取恒等自同态与单点集 $\{1\}$，所得集合仍为 $\{1\}$，不含任何 Bohr 集。

#theorem[Roth 型三重相关定理][
存在只依赖于 $delta > 0$ 与正整数 $m_1, m_2, m_3$ 的 $k$ 与 $eta > 0$，使下述成立：设 $K$ 为紧 Hausdorff Borel 交换群，$phi_1, phi_2, phi_3 : K -> K$ 为两两可交换的连续自同态，满足 $phi_1 + phi_2 + phi_3 = 0$ 且像的指数分别不超过 $m_1, m_2, m_3$；又设 $f : K -> [0, 1]$ 可测且 $integral f dif mu_K >= delta$。则
$ lr(\{ w in K | integral integral f(z) f(z + phi_3 t) f(z + w - phi_2 t) dif mu_K dif mu_K > 0 \}) $
包含一个秩 $k$、半径 $eta$ 的 Bohr 集。特别地，对 Haar 概率不小于 $delta$ 的可测集 $A$，$phi_1(A) + phi_2(A) + phi_3(A)$ 包含一个 Bohr 集。
]

#proof[用算术正则性把 $f$ 分解为分片平均与 Fourier 均匀的残差；残差由三线性均匀性估计控制，其界只依赖像指数，主项的正性由 Bohr 稳定性给出。]

条件 $phi_1 + phi_2 + phi_3 = 0$ 不可去除：在 $bb(Z) / 2 bb(Z)$ 上取 $phi_1 = phi_2 = 0$、$phi_3$ 为恒等自同态、$A = \{1\}$，三重和集即为 $\{1\}$。

最后记下一组未解决问题。对离散交换群 $G$ 的子集 $A$，定义不变平均上 Banach 密度为 $m(1_A)$ 对左不变平均 $m$ 的上确界。Katznelson-Ruzsa 问题问：若 $G = union_i A_i$ 为有限覆盖，是否必有某个 $i$ 使 $A_i - A_i$ 包含 Bohr 集。单集合情形显然；在有限循环群上答案肯定，因为零元单点集本身是秩 $1$ 的 Bohr 集。其余问题包括 $d >= 3$ 项自同态和的密度与有限染色版本、非交换三元组情形，以及三重和集 $B + C + A_i$ 的线性秩界。把 $d >= 4$ 直接归约到 $d = 3$ 的朴素做法并不可行：在 $bb(Z)$ 上取 $(id, -id, id, -id)$ 即给出障碍。
