== 迭代函数系统及其吸引子

设 $iota$ 为有限字母表，$m >= 1$。深度 $r$ 的树码层 $Omega_(r+1)(iota,m)$ 是路径集 $("Fin" r -> "Fin" m)$ 到 $iota$ 的函数，记前缀空间
$ P_k(iota,m) = product_(r < k) Omega_(r+1)(iota,m), $
无限树码空间
$ Omega(iota,m) = product_(r in bb(N)) Omega_(r+1)(iota,m). $
当 $m=1$ 时，它们分别等价于 $iota$、$iota^k$ 与 $iota^(bb(N))$。递归乘积 $X_0=X$、$X_(k+1)=("Fin" m -> X_k)$ 在一致伪度量下等距于 $(("Fin" k -> "Fin" m) -> X)$。

#definition[广义迭代函数系统][
设 $f : iota -> ("Fin" m -> X) -> X$。按树码前缀 $alpha in P_k(iota,m)$ 递归定义复合映射 $f_alpha : (("Fin" k -> "Fin" m) -> X) -> X$，其值为逐层代入 $f$。若每个分支 $f_a$ 都是 $r$-Lipschitz（$r<1$），则称 $f$ 为双曲 $m$ 元广义迭代函数系统；更一般地，若每个分支满足 Matkowski 比较函数收缩，则称其为一致 $phi$-系统。对角集合算子定义为
$ cal(U)_f(S) = union.big_(a in iota) f_a(S^m). $
]

#theorem[柱集逼近][
设 $f$ 为有限非空双曲或一致 Matkowski 广义系统，$A in cal(K)(X)$ 满足 $cal(U)_f(A)=A$。对任意深度 $k$，令 $A_alpha=f_alpha(A^k)$（$alpha in P_k(iota,m)$），则
$ A = union.big_(alpha in P_k(iota,m)) A_alpha, quad "diam"(A_alpha) -> 0. $
若 $D subset.eq X$ 非空有界，则柱集图像 $D_alpha=f_alpha(D^k)$ 满足
$ "diam"(D_alpha) -> 0, quad d_H(A, union.big_(alpha in P_k(iota,m)) D_alpha) -> 0. $
当 $m=1$ 时，所得吸引子与经典 Hutchinson 吸引子一致。
]
#proof[
关键是把树的递归分解与不动点方程反复迭代。每个分支的比较收缩经 $k$ 层复合后给出 $f_alpha$ 的 $k$ 次迭代收缩，从 $cal(U)_f(A)=A$ 逐层展开即得柱集分解。又因柱集直径趋于零且 $A$ 紧，任意点可由相应柱集逼近，从而得到 Hausdorff 收敛。将 $m=1$ 的树路径唯一性代入，即化为经典迭代函数系统。
]

#definition[双曲迭代函数系统与开集条件][
设 $X$ 为伪度量空间，$w : iota -> X -> X$。若存在 $r<1$ 使每个 $w_i$ 为 $r$-Lipschitz，则称 $w$ 为双曲迭代函数系统，并记 $cal(H)_w(B)=union.big_(i in iota) w_i(B)$。若存在非空有界开集 $U$ 使 $w_i(U) subset.eq U$ 且各 $w_i(U)$ 两两不交，则称其满足开集条件。对概率权 $p_i >= 0$、$sum_(i in iota) p_i = 1$，编码映射 $pi : (bb(N) -> iota) -> A$ 的 Bernoulli 推前给出不变测度。
]

#theorem[Hutchinson–Barnsley 吸引子与不变测度][
设 $X$ 非空完备，$iota$ 有限非空，$w$ 双曲。则在非空紧子集空间 $cal(K)(X)$ 上，$cal(H)_w$ 是以 $r$ 为压缩因子的严格压缩，因而存在唯一 $A in cal(K)(X)$ 满足
$ A = union.big_(i in iota) w_i(A), $
且任意初始紧集 $B_0$ 的迭代 $cal(H)_w^n(B_0)$ 按 Hausdorff 距离收敛到 $A$，并有几何误差界。每个分支不动点属于 $A$；更一般地，Williams 定理断言 $A$ 是所有非空有限字复合不动点集的闭包。若 $p_i >= 0$、$sum_(i in iota) p_i = 1$，则不变概率测度 $mu$ 唯一，满足
$ mu = sum_(i in iota) p_i (w_i)_* mu, $
其支集包含于 $A$，且当所有 $p_i > 0$ 时支集等于 $A$。
]
#proof[
在 Hausdorff 度量下，每支 $w_i$ 的 $r$-Lipschitz 性给出 $cal(H)_w$ 的 $r$-Lipschitz 估计；紧集空间完备，故 Banach 不动点定理给出唯一性、迭代收敛及误差界。循环展开不动点方程得 $A=union.big_(abs(u)=k) w_u(A)$，再结合柱集直径趋零，可得有限字不动点的稠密性。测度的存在由编码映射推前得到，迭代平移不变性给出自相似方程；由柱集逼近可验证满足该方程的概率测度唯一，而正权使每个柱集具有正测度，故支集充满 $A$。
]

上述论证可沿三条方向扩展。其一为随机迭代：若随机参数 $theta$ 依概率 $p$ 取值且平均压缩因子 $r<1$，则在 Wasserstein–1 空间中存在唯一平稳 Hutchinson 测度；Monge–Kantorovich 对偶把该距离写成 Lipschitz 函数积分之差的上确界。若随机收缩仅以柱集直径趋零表述，则仍可得到连续符号编码、紧吸引子及其像测度。其二为图导向系统：有限有向多重图上，每个顶点至少有一条出边、每条边为压缩映射时，紧集族空间上的图导向 Hutchinson 算子有唯一不动点族 $(D_i)$，并满足
$ D_i = union.big_(w in Gamma_k(i)) Phi_w(D_(T_i(w))); $
关联矩阵的右特征向量给出柱集权与参考测度的一致性。其三为无穷系统：对闭有界子集空间上的有界双曲族，闭包型 Hutchinson 算子有唯一闭有界吸引子，迭代按 Hausdorff 距离收敛；有限情形与紧吸引子一致，混合轨道系统则对每个种子给出点态吸引子，连续符号投影的像在吸引子中稠密并满足前缀压缩估计。

在 Vietoris 拓扑下，有限连续系统的 Hutchinson 算子连续；若某紧集存在开邻域，使所有包含于该邻域的紧集初值均收敛到它，则得严格吸引子，其吸引域为最大吸引开邻域，且双曲情形的紧吸引子具有全吸引域。Hata 判据指出：有限非空双曲系统的一胞腔交叠图连通当且仅当吸引子连通；两支系统若分支在吸引子上单射，则吸引子或连通，或当两胞腔不交时全不连通，中三分 Cantor 集是后者的例子。把“对每个相容度量均拓扑收缩”的有限连续覆盖称为拓扑分形，则 Peano 连续统是否为拓扑分形即 Hata 猜想。

最后，在 $bb(R)^d$ 中，对满足开集条件的有限相似收缩系统，Moran 公式给出吸引子的 Hausdorff 维数与上盒维数均等于由 $sum_i c_i^s = 1$ 确定的 $s$；无开集条件时可用 Hochman 指数分离条件排除精确重叠，并以二元 $L^q$ 维数、Fourier 多项式衰减刻画自相似测度。特别地，Shmerkin–Solomyak 卷积定理表明：若 $mu$ 的 Hausdorff 维数为 $1$，而 $nu$ 具有多项式 Fourier 衰减，则 $mu * nu$ 绝对连续。
