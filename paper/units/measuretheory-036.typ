== 紧 Hausdorff 群上的正则概率测度与卷积

设 $G$ 为紧 Hausdorff 拓扑群，Borel 结构由拓扑生成。正则 Borel 概率测度 $mu$ 由它在连续实函数上的积分唯一确定。其拓扑支撑 $"supp" mu$ 是满足如下条件的点集：$x in "supp" mu$ 当且仅当 $mu$ 在 $x$ 的每个开邻域上取正值。

#theorem[支撑的基本性质][正则概率测度的支撑是紧集、非空且测度为 $1$。若闭集 $K$ 满足 $mu(K) = 1$，则 $"supp" mu subset K$。Dirac 测度 $delta_x$ 的支撑为 ${x}$，且在 $T_1$ 空间中 $x |-> delta_x$ 是单射；支撑含于 ${x}$ 的正则概率测度只能是 $delta_x$。支撑含于有限集 $s$ 的正则概率测度恰是以 $s$ 中点为原子的有限凸组合，而有限凸组合 $sum_i w_i delta_(x_i)$ 的支撑由权严格为正的 $x_i$ 组成。]

#proof[紧性由开覆盖与正则性得到；有限凸组合的刻画则把测度分解到单点上并用连续函数分离这些点。]

紧群上的归一化 Haar 概率测度是一个正则概率测度，其支撑为整个群。

#definition[卷积][两个正则概率测度 $mu, nu$ 的卷积 $mu * nu$ 由 Riesz–Markov–Kakutani 表示定义：它是满足
$ integral f dif (mu * nu) = integral integral f(x y) dif nu dif mu $
对每个 $f in C(G, bb(R))$ 成立的唯一正则概率测度。]

这一运算使正则概率测度构成一个以 $delta_1$ 为单位元的交换幺半群（在群交换时）。Dirac 测度满足 $delta_x * delta_y = delta_(x y)$，有限凸组合的卷积仍由对应系数给出，Haar 测度满足左吸收 $m_G * mu = m_G$。

#theorem[精确的 Borel 卷积公式][对每个 Borel 集 $B$ 有
$ (mu * nu)(B) = integral y, mu(B y^(-1)) dif nu = integral x, nu(x^(-1) B) dif mu $。
当 $G$ 第二可数时，这一卷积与乘积测度沿乘法映射的推前一致。]

#proof[先对开集用连续函数的单调逼近建立公式，再用测度类的单调类定理推广到全部 Borel 集；被积函数的可测性由紧群上正则测度的内正则性得到。]

#theorem[Wendel 定理][对紧 Hausdorff 群上的正则概率测度 $mu, nu$ 有 $"supp" (mu * nu) = "supp" mu * "supp" nu$。一个正则概率测度在卷积幺半群中可逆当且仅当它是 Dirac 测度。Hausdorff 拓扑群的每个非空紧子半群含单位元并对求逆封闭，因而是子群。]

#proof[支撑的乘法律由开邻域上的正测度刻画与紧性推出；可逆性则把 $mu * nu = delta_1$ 的支撑等式与紧子半群的结构定理结合。]

#theorem[Kawada–Ito 定理][设 $mu$ 是紧 Hausdorff 群上的幂等正则概率测度，则其支撑是闭紧子群 $H$，且 $mu$ 是 $H$ 上归一化 Haar 概率测度沿子群包含映射的推前。特别地，支撑为整个群时 $mu = m_G$，支撑为单点时 $mu = delta_1$。]

#proof[由幂等性与 Wendel 定理，$"supp" mu$ 是子群；再证明 $mu$ 在 $H$ 的平移下不变，从而由 Haar 测度的唯一性得到结论。]
