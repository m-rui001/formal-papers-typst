== 正规上半连续模糊集上的上确界、Skorokhod 与 Billingsley 度量

设 $X$ 为拓扑空间。称 $u : X -> [0, 1]$ 为 $X$ 上的一个#emph[正规模糊集]，如果 $u$ 上半连续，支集 $op("cl") lr(\{ x in X | u(x) > 0 \})$ 紧，并且存在 $x_0 in X$ 使 $u(x_0) = 1$。这类对象按点相等即为相等。

#definition[水平截集][对正规模糊集 $u$ 与 $alpha in [0, 1]$，令 $u_0 = op("cl") lr(\{ x in X | u(x) > 0 \})$，而当 $alpha > 0$ 时令 $u_alpha = lr(\{ x in X | alpha <= u(x) \})$。每个 $u_alpha$ 非空且紧，因而可视为非空紧子集空间中的元素。]

#theorem[截集刻画与 Zadeh 扩张][零水平截集等于所有正水平截集之并的闭包；两个正规模糊集相等当且仅当它们的正水平截集全部重合。设 $X$ 为 Hausdorff 空间，$f : X -> X$ 连续，并令 $hat(f)(u)$ 为逐点取 $f$ 的各纤维上 $u$ 的上确界所得的 Zadeh 扩张。则对一切 $alpha in [0, 1]$ 有 $lr((hat(f)(u))_alpha) = f(u_alpha)$，其中 $f(A)$ 表示 $A$ 的像；紧截集同样交换。]
#proof[上半连续性、紧支集与取到 $1$ 这三条性质在逐纤维取上确界后仍被继承；纤维上的上确界达到给定阈值当且仅当该纤维与相应水平截集相交，由此得到截集等式。]

特别地，Zadeh 扩张把非空紧集 $K$ 的特征模糊集 $chi_K$ 送到像紧集的特征模糊集，并满足恒等律与复合律。特征模糊集以 $K$ 为其全部水平截集；对有限多个非空紧集 $K_i$ 与正权重 $alpha_i$（其中至少一个等于 $1$），$max_i alpha_i chi_(K_i)$ 仍是正规模糊集，其水平截集可由权重与阈值的大小关系显式写出。

设 $X$ 为度量空间，$d_H$ 为非空紧集间的 Hausdorff 距离。令
$ d_infinity(u, v) = op("sup")_(alpha in [0, 1]) d_H(u_alpha, v_alpha) $，
被取上确界的各项有界，故该式有限。

#theorem[上确界度量][按 $d_infinity$，正规模糊集全体成为度量空间。特征嵌入 $K mapsto chi_K$ 是从非空紧子集空间到该空间的等距映射；连续自映射 $f$ 的 Zadeh 扩张关于 $d_infinity$ 连续；反之，若连续映射 $g$ 在特征单点上与 $f$ 一致，则 $f$ 连续。若 $X$ 完备，则该空间完备；若 $X$ 至少含两个不同的点，则该空间不可分。]
#proof[三角不等式由 Hausdorff 距离的三角不等式逐层取上确界得到，正定性由截集刻画推出；连续性借助有限 $epsilon$-逼近分割：对给定 $u$ 与 $epsilon > 0$，可取 $0 = alpha_0 < dots < alpha_N = 1$，使各层截集之间的 Hausdorff 距离均被控制。其余断言由定义与逐层逼近直接验证。]

#definition[Skorokhod 度量与 Billingsley 度量][$[0, 1]$ 的每个保序自同构 $xi$ 都连续，因而是严格递增的自同胚。记 $(xi * u)(x) = xi(u(x))$，其水平截集满足 $lr((xi * u)_alpha) = u_(xi^(-1)(alpha))$。令
$ d_0(u, v) = op("inf")_xi max lr(( op("sup")_alpha abs(xi(alpha) - alpha), d_infinity(u, xi * v) )) $，
下确界取遍 $[0, 1]$ 的全部保序自同构。再令 $cal(G)$ 为 $[0, 1]$ 的双 Lipschitz 保序自同构群，赋以对数斜率范数
$ norm(xi) = op("sup")_(s < t) abs(op("log") lr(( frac(xi(t) - xi(s), t - s) ))) $，
并定义 $d_1(u, v) = op("inf")_(xi in cal(G)) max(norm(xi), d_infinity(u, xi * v))$。]

后复合 $u mapsto xi * u$ 保持 $d_infinity$，固定特征模糊集，并与 Zadeh 扩张交换。度量 $d_0$ 满足 $d_0 <= d_infinity$，在特征模糊集上与 $d_infinity$ 重合，并控制两个 $1$-核之间的 Hausdorff 距离；特征嵌入仍为等距，从上确界度量空间到 Skorokhod 度量空间的恒等映射连续，Zadeh 扩张关于 $d_0$ 连续，其逆命题亦成立：若 $g$ 在特征单点上与 $f$ 一致且关于 $d_0$ 连续，则 $f$ 连续。把严格递增的节点组逐段线性地映到另一组节点，可得保序自同构，其一致偏差不超过节点位移的最大值；借助这类分段线性自同构可知，当 $X$ 可分时 Skorokhod 空间可分。

#theorem[波兰性][度量 $d_1$ 满足 $d_1 <= d_infinity$，并且 $d_0(u, v) <= op("exp")(d_1(u, v)) - 1$。若 $X$ 完备，则 $d_1$ 完备，从而 Skorokhod 空间可完全度量化；当 $X$ 为完备可分度量空间时，这两个空间都是 Polish 空间。]
#proof[由对数斜率范数的一致偏差估计 $abs(xi(t) - t) <= op("exp")(norm(xi)) - 1$，可把 $d_1$ 的运输代价转化为 $d_0$ 的代价，得到所述比较；完备性则由逐层构造极限截集得到。]

#example[实直线上的例子][在 $bb(R)$ 上，帐篷函数 $x mapsto max(0, 1 - abs(x))$ 给出非平凡的正规模糊集。开区间 $(0, 1)$ 的特征函数虽有紧的支集闭包与非空的 $1$-核，却不上半连续；常值函数 $1$ 上半连续且 $1$-核非空，但支集闭包不紧；$frac(1, 2) chi_([0, 1])$ 上半连续且支集闭包为 $[0, 1]$，却不正规。两个阶梯模糊集在阈值 $1/4$ 与 $3/4$ 处给出相同的水平集，却满足 $0 < d_0(u, v) < d_infinity(u, v)$；平移 $x mapsto x + 1$ 所诱导的 Zadeh 扩张在上述两个空间中都连续，并能分离不同的点。]
