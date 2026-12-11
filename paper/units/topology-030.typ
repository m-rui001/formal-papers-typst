== 有限 Grassmann 流的坐标图、度量与齐性模型

设 $bb(K)$ 为 $bb(R)$ 或 $bb(C)$。对 $r <= N$，以 $"Gr"_r(bb(K)^N)$ 记 $bb(K)^N$ 中 $r$ 维线性子空间所成的集合。$bb(K)^N$ 中线性无关的 $r$ 元组称为满秩标架，标架 $f = (v_1, dots, v_r)$ 张成的子空间记作 $op("span")(f)$。

#definition[有限 Grassmann 流][$"Gr"_r(bb(K)^N)$ 上的拓扑定义为满秩标架空间经张成映射 $f mapsto op("span")(f)$ 所得的商拓扑，该映射是开映射。当 $N = r + q$ 时，矩阵 $A in M_(r times q)(bb(K))$ 给出图子空间
$ Gamma(A) = lr(\{ (x, A x) | x in bb(K)^r \}) in "Gr"_r(bb(K)^(r+q)) $，
而对坐标作置换 $sigma$ 所得到的图卡 $phi_sigma$ 构成覆盖全空间的坐标图册。]

#theorem[函子性与闭嵌入][线性等价 $e : bb(K)^N arrow.r.squiggly bb(K)^M$ 诱导同胚 $"Gr"_r(e)$；单射线性映射诱导闭拓扑嵌入；固定秩的 Plücker 映射 $V mapsto bb(P)(Lambda^r V)$ 是到射影空间中的闭嵌入。]

#proof[任一 $r$-平面在适当的坐标子集上投影为同构，其逆给出图表示，故置换图卡覆盖全空间；Plücker 坐标唯一确定子空间，闭性由紧性与其像的 Hausdorff 性得到。]

该空间第二可数，实、复情形下可度量化。它至少含两个点当且仅当 $0 < r$ 且 $r < N$；当 $N < r$、$r = 0$ 或 $r = N$ 时它至多含一个点。

#definition[主角度与三种度量][设 $V, W in "Gr"_r(bb(K)^N)$，$0 <= theta_1 <= dots <= theta_r <= pi slash 2$ 为其主角度，$P_V$ 为到 $V$ 的正交投影。定义间隙距离 $d_"gap"(V, W) = norm(P_V - P_W)$，弦距离
$ d_c(V, W) = sqrt(sum_i sin^2 theta_i) $，
Procrustes 距离
$ d_P(V, W) = 2 sqrt(sum_i sin^2(theta_i slash 2)) $，
以及测地距离
$ d_g(V, W) = sqrt(sum_i theta_i^2) $。]

#theorem[度量的比较与不变性][这三种距离都诱导上述商拓扑，并使 $"Gr"_r(bb(K)^N)$ 成为紧度量空间。它们满足
$ d_"gap" <= d_c <= d_P <= d_g $，
$ d_P <= sqrt(2) d_c $，$ d_g <= (pi slash 2) d_c $，$ d_c <= sqrt(r) d_"gap" $。
线性等距、酉变换、取正交补以及坐标零扩张均保持这些距离；$d_c$ 取到最大值 $sqrt(r)$ 当且仅当 $V$ 与 $W$ 正交。]

#proof[把 $V$、$W$ 分别写成标准正交标架的列空间，Procrustes 最优对齐给出 $d_P$ 的三角不等式；其余比较由半角公式与 Jordan 不等式得到。]

正交补给出 $U(N)$-等变的对合同胚 $"Gr"_r(bb(K)^N) arrow.r.squiggly "Gr"_(N-r)(bb(K)^N)$，并把超平面 Grassmann 流等同于射影空间。投影映射的像恰为秩 $r$ 的自伴幂等算子所成的闭轨迹。

#theorem[齐性模型与连通性][当 $r <= N$ 时，$U(N)$ 在 $"Gr"_r(bb(K)^N)$ 上可迁，标准坐标平面的稳定子 $H_(r,N)$ 同胚于 $U(r) times U(N-r)$，且
$ U(N) slash H_(r,N) arrow.r.squiggly "Gr"_r(bb(K)^N) $；
特殊酉群给出同样的齐性商。实 Grassmann 流在 $r <= N$ 时道路连通；复 Stiefel 流形道路连通当且仅当 $r <= N$；定向实 Grassmann 流在 $r < N$ 时道路连通，在 $r = N$ 时是恰含两种定向的离散空间。]

#proof[标准正交标架空间是酉群在满标架上的连续像，其张成映射为商映射；实情形取定向不变的标架即可。]

#theorem[实点集与无穷维情形][坐标共轭 $tau$ 是 $"Gr"_r(bb(C)^N)$ 上的对合同胚；实 Grassmann 流到复 Grassmann 流的自然包含是闭嵌入，其像恰为 $tau$ 的不动点集。无穷 Grassmann 流 $"Gr"_k(bb(K)^infinity)$ 道路连通且正规，其每个紧子集都含于某个有限坐标阶段，相应地，从紧空间出发的连续映射也经由某个有限阶段分解。]

#proof[共轭与坐标图、正交补及间隙距离相容；实像由紧性得闭。无穷情形沿闭的环境稳定化逐阶段应用相对 Tietze 扩张。]

#remark[进一步的结构][定向秩稳定化 $tilde(G)_(N,r) arrow.r.hook tilde(G)_(N+1,r+1)$ 是闭嵌入，其像恰为含首个标准基向量的定向 $(r+1)$-平面。部分旗空间 $W_(r,1)^N$ 同胚于定向正交补丛的单位球丛，也同胚于秩 $r+1$ 定向挠丛的单位球丛。坐标秩轨迹 $Z_(ell, I)$ 的余维为 $(r - ell)(op("card")(I) - ell)$，不稳定对满足相应的余维下界。对实 Grassmann 流上的秩 $r$ 正交投影，Pajor 装填定理给出 Frobenius 范数下的整体与局部装填界。]
