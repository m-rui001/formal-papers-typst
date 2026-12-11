== 达成集、组合 Tsirelson 空间与双重序列

设 $u = (u_n)_(n in bb(N))$ 为实数列，记第 $n$ 项之后的严格尾项为 $r_n = sum_(k > n) u_k$。对每个只取 $0$、$1$ 两值的指标列 $epsilon = (epsilon_n)$，令 $Phi_u (epsilon) = sum_n epsilon_n u_n$。

#definition[达成集][序列 $u$ 的达成集（或子列和集）是 $A(u) = lr(\{ Phi_u (epsilon) | epsilon : bb(N) -> \{0, 1\} \})$。]

数列可和时，$Phi_u$ 关于指标列的乘积拓扑连续，故 $A(u)$ 紧；逐坐标取补把子列和关于中点 $(sum_n u_n)/2$ 反射，因而 $A(u)$ 关于该中点对称，沿任意双射重排也不改变 $A(u)$。对每个 $N$，$A(u)$ 是 $2^N$ 个尾列达成集 $A((u_(N+k))_k)$ 的平移之并，这一分解是后面全部论证的基础。正可和数列可经重排化为非增；若各项严格为正，则 $A(u)$ 没有孤立点。

#theorem[Kakeya–Hornich–Menon 分类][设 $u$ 为正、非增、可和数列。若对一切 $n$ 有 $u_n <= r_n$，则 $A(u) = [0, sum_n u_n]$；若该不等式最终成立，则 $A(u)$ 是有限个有界闭区间之并；若 $r_n < u_n$ 最终成立，则 $A(u)$ 同胚于三分 Cantor 集。]

#proof[间隙引理断言开区间 $(r_n, u_n)$ 与 $A(u)$ 不交。$u_n <= r_n$ 时逐项贪心选取子列和即可填满区间；该不等式最终成立时由平移分解得到有限个闭区间；反向不等式最终成立时 $A(u)$ 内部为空，而内部为空的正可和达成集是无孤立点的紧全不连通集。]

模型 M-Cantorval 由三分 Cantor 集并上偶数步挖去的全部中间三分之一开区间得到；它紧、内部非空、等于其内部的闭包，并有无穷多个连通分支。称 $S subset.eq bb(R)$ 为 M-Cantorval，若它与该模型同胚。Nymann–Sáenz 的内在刻画指出：非空紧集 $K$ 若等于其内部的闭包、内部非空，且 $K$ 中每一点附近都不含以该点为端点而整体落在 $K$ 中的单侧闭区间，则 $K$ 是 M-Cantorval，并有严格递增同胚把 $K$ 映到模型。

#theorem[Guthrie–Nymann–Sáenz 三分定理][对每个各项严格为正的可和数列 $u$，$A(u)$ 恰为下列三者之一：有限个有界闭区间之并、同胚于三分 Cantor 集、M-Cantorval。]

#proof[内部非空时各尾列达成集的内部也非空，由平移分解得 $A(u)$ 等于其内部的闭包，再引用内在刻画；内部为空时由无孤立点性落入 Cantor 型。]

特别地，若非增正可和数列不满足 Kakeya 条件，即 $u_n <= r_n$ 与 $r_n < u_n$ 都对无穷多个 $n$ 成立，则 $A(u)$ 同胚于 Cantor 集或为 M-Cantorval。

#definition[正则族与 Schreier 运算][正整数的有限子集族 $cal(F)$ 称为正则的，若它对取子集封闭、对逐坐标增大封闭，且其特征函数像在 $bb(N)_+ -> \{0, 1\}$ 的乘积拓扑中紧。$cal(F)$ 的 Schreier 后继由 $F = emptyset$ 以及 $F = S_1 union ... union S_d$ 给出，其中 $d >= 1$，各 $S_i$ 非空、属于 $cal(F)$、依次严格有序，且 $S_1$ 的最小元不小于 $d$。对族列 $(cal(G)_n)$，对角极限由 $F = emptyset$ 以及 $F in cal(G)_n$ 且 $F$ 的最小元不小于 $n$（对某个 $n$）给出。]

基数有界族 $cal(A)_n = lr(\{ F | abs(F) <= n \})$ 正则；第一 Schreier 族 $cal(S)_1$ 是 $cal(A)_1$ 的 Schreier 后继，它满足 $F in cal(S)_1$ 当且仅当 $F = emptyset$，或对每个 $a in F$ 有 $abs(F) <= a$。后继与对角极限都保持正则性。

基本序列系统给每个可数极限序数 $alpha < omega_1$ 指定一列严格递增的后继序数 $(alpha_n)_n$，其上确界为 $alpha$。超限递归给出高阶 Schreier 族：$cal(S)_0 = cal(A)_1$，$cal(S)_(beta+1)$ 为 $cal(S)_beta$ 的 Schreier 后继，$cal(S)_alpha$ 为 $(cal(S)_(alpha_n))_n$ 的对角极限。对任何这样的系统与 $alpha < omega_1$，$cal(S)_alpha$ 正则，包含所有单点，凡含 $1$ 的成员只有 $\{1\}$，并且沿任一严格递增子列存在唯一的极大初始段。还有一个嵌套的基本序列系统，使 $xi < eta < omega_1$ 时 $cal(S)_xi subset.eq cal(S)_(eta + k)$ 对某个自然数 $k$ 成立。

给定 $0 < theta <= 1$ 与族 $cal(F)$，组合 Tsirelson 空间 $T[theta, cal(F)]$ 是使隐式方程 $norm(x) = op("max")(op("sup")_n abs(x_n), op("sup")_E theta sum_(i=1)^d norm(E_i x))$ 成立的序列空间，其中上确界取遍所有 $cal(F)$-容许的块组 $E_1 < ... < E_d$，即各块非空且其最小元之集属于 $cal(F)$。当 $cal(S)_1 subset.eq cal(F)$ 时，标准单位向量构成无条件 Schauder 基。

#theorem[基的弱零性][设 $alpha < omega_1$，$0 < theta < 1$。则 $T[theta, cal(S)_alpha]$ 的标准单位向量基 $(e_n)_(n >= 1)$ 弱收敛于零；更一般地，对任何连续线性算子 $U$ 与连续线性泛函 $f$，有 $f(U e_n) -> 0$。]

#proof[先由 Fatou 型截断把向量逼近到有限区间，再用重复凸平均在严格递增子列上构造有限支撑概率测度，使最小元低于给定阈值的每个 Schreier 集所得权重任意小；与块下界结合即得所需的消失性。]

双重序列 $x(m, n)$ 沿乘积上射线滤子收敛到 $l$，称为 Pringsheim 收敛。在 Hausdorff 空间中极限唯一；沿两个严格递增子列取子列、取对角线以及和、差、积运算都保持收敛；若各列极限最终存在，则迭代极限等于 $l$。两个迭代极限相等并不蕴含 Pringsheim 收敛，例如 $x(m, n) = (m n)/(m^2 + n^2 + 1)$。

#definition[双重密度与统计收敛][对 $K subset.eq bb(N) times bb(N)$，令 $d_(m, n)(K) = abs(K inter ([1, m] times [1, n]))/(m n)$。若 $d_(m, n)(K)$ 按 Pringsheim 意义收敛到 $d$，则称 $K$ 有双重自然密度 $d$；上、下双重密度分别定义为 $d_(m, n)(K)$ 沿同一滤子的上、下极限。伪度量空间中的双重序列 $x$ 称为统计收敛到 $l$，若对每个 $epsilon > 0$，集合 $lr(\{ (m, n) | epsilon <= op("dist")(x(m, n), l) \})$ 的双重自然密度为 $0$。]

双重密度为 $0$ 的集合构成强可容许理想：它包含每一行与每一列，从而包含所有有限集与坐标有界的条带，而主对角线说明它严格大于余有限理想。双重密度满足补集公式、单调性、可加性与乘积公式，并存在没有双重密度的集合。统计收敛在度量空间中极限唯一，Pringsheim 收敛蕴含同极限的统计收敛，反之不成立。
