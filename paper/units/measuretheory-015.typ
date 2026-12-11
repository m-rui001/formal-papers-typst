== 群上的 Haar 测度：自同构模、商空间与 Følner 序列

设 $G$ 为局部紧拓扑群，$mu$ 为其正则左 Haar 测度。群自同构把左 Haar 测度推前为另一个左 Haar 测度，因而只产生一个伸缩因子。

#definition[自同构的 Haar 模][设 $G$ 为局部紧拓扑群，$mu$ 为正则左 Haar 测度。拓扑群自同构 $phi$ 的 Haar 模是唯一的正数 $delta(phi)$，使 $phi_* mu = delta(phi) mu$；它不依赖于 $mu$ 的选取。]

映射 $phi mapsto delta(phi)$ 是自同构群（赋 Braconnier 拓扑）到正实数群的连续同态；对内共轭自同构，它与模特征 $Delta$ 重合。因此紧群与局部紧交换群都是幺模群。在 $bb(R)$ 上，每个连续加法自同构都是乘以某个非零常数 $a$，其模为 $abs(a)$；于是乘以 $2$ 的模为 $2$，取负的模为 $1$。更一般地，$"GL"_n(bb(R))$ 中的矩阵 $A$ 作用在 $bb(R)^n$ 上的模为 $abs(op("det") A)$，同一公式对局部紧赋范域成立。四元数体上乘以单位 $c$ 的模为 $norm(c)^4$。

#theorem[正规子群的 Weil 商公式][设 $N$ 为局部紧 Hausdorff 群 $G$ 的闭正规子群，$mu_G$、$mu_N$ 分别为 $G$ 与 $N$ 上的左 Haar 测度，记 $Q$ 为 $G$ 模 $N$ 的商群。则 $Q$ 上存在唯一的正则左 Haar 测度 $bar(mu)$，使对每个 $f in C_c(G, bb(R))$ 有
$ integral_G f(x) dif mu_G(x) = integral_Q lr(( integral_N f(x s) dif mu_N(s) )) dif bar(mu)(x) . $
同一公式对 $L^1(G, E)$ 中的函数成立，其中 $E$ 为实 Banach 空间。]

#proof[右 $N$-不变的函数可下降到 $Q$；对 $C_c(Q, E)$ 中的函数先取轨道平均的原像，再用 $mu_G$ 的左不变性比较两种积分，即得公式与唯一性。零测集沿投影的转移由开集情形的公式推出。]

设 $N$、$G$ 为局部紧拓扑群，$phi : G -> op("Aut")(N)$ 为连续同态，记 $S$ 为相应的半直积，其元素记为 $(n, g)$。

#theorem[半直积的模特征][在上述记号下，
$ Delta_S(n, g) = Delta_N(n) delta(phi(g)) Delta_G(g) . $
特别地，若 $N$ 与 $G$ 幺模，则 $S$ 幺模当且仅当 $delta(phi(g)) = 1$ 对所有 $g$ 成立；若 $N$ 幺模而 $G$ 紧，则 $S$ 自动幺模。]

#proof[Haar 测度可写成乘积测度 $mu_N times (delta(phi(dot))^(-1) mu_G)$，直接比较左右平移的伸缩因子；一般情形由 $C_c(S, bb(R))$ 上正线性泛函的 Riesz–Markov 表示得到。]

作用模对 $phi$-不变的闭正规子群及其商逐点相乘，并且半直积模去该子群所得的 Haar 测度与相应的商半直积的 Haar 测度一致。

#definition[紧 Følner 序列][设 $mu$ 为局部紧群 $G$ 上的左 Haar 测度。紧集序列 $(F_n)$ 称为左 Følner 序列，若每个 $mu(F_n)$ 有限且为正，并且对每个紧集 $K$，
$ lim_(n -> infinity) mu((K F_n) triangle.small F_n) / mu(F_n) = 0 . $]

#theorem[紧 Følner 序列的存在性][局部紧、$sigma$-紧、Hausdorff 的可平均群上存在紧左 Følner 序列；若群还是幺模的，则存在双侧紧 Følner 序列。]

#proof[由紧 Reiter 条件取非负、积分为 $1$ 的 $f in C_c(G)$，使其在 $L^1$ 中对 $K$ 中元素的左平移 $epsilon$-几乎不变；对 $f$ 作卷积光滑后，用 Namioka 的层蛋糕恒等式选取超水平集。]

紧左 Følner 序列经紧邻域 $B$ 平滑得到的 $B F_n$ 是 van Hove 序列，且渐近密度不变；Lindenstrauss 引理保证存在常数为 $2$ 的 tempered 子序列。对称区间在 $bb(Z)$ 与 $bb(R)$ 上给出显式例子。体积增长次指数的适当伪度量群自动幺模，欧氏空间的闭球构成右 Følner 族。

第二可数拓扑群的离散子群有 Borel 可测的严格基本域，每个右陪集恰与它交于一点；相应的可测同构把 $sigma$-有限左不变测度推前为计数测度与商测度的乘积。局部紧群上的左 Haar 测度对右乘作用拟不变，其 Radon–Nikodym 上同调就是模特征。

#theorem[Kemperman 和集不等式][设 $G$ 为紧连通 Hausdorff 交换群，$mu$ 为归一化 Haar 概率测度。若 $A$、$B$ 为非空紧子集，则
$ mu(A + B) >= min(1, mu(A) + mu(B)) . $]

#proof[先对集合卷积函数 $x mapsto mu(B inter (x - A))$ 建立连续型 Pollard 不等式，再用 Dyson 变换对 $mu(A) + mu(B)$ 作归纳。]

有限维环面上，非空开集满足 Macbeath–Kemperman 不等式，迭代和集满足 $mu(k A) >= min(1, k mu(A))$。圆周上的 Raikov 定理不假定可测性，以外测度与内测度给出同样的下界。与之相关，两个正测度集的和集具有非空内部。圆周的二进环分割则给出关于旋转的强 Raimi 分割。
