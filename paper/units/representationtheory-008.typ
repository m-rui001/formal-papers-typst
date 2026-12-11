== 连续酉表示与晶体：特征标、Peter–Weyl 理论与 Demazure 算子

设 $G$ 为拓扑群。$G$ 在希尔伯特空间 $H$ 上的酉表示 $pi$ 称为强连续的，若 $(g, v) mapsto pi(g) v$ 在 $G times H$ 上联合连续；称为拓扑不可约，若 $H != 0$ 且每个闭不变子空间只能是 $0$ 或 $H$；强连续性等价于各轨道映射连续。有限维豪斯多夫拓扑向量空间的每个子空间皆闭，故拓扑不可约与代数不可约重合；$ell^2(bb(Z))$ 上由康托尔坐标变号与整数平移构成的置换表示则给出拓扑不可约但非代数不可约的例子。$bb(C)^d$ 上的范数连续酉表示与连续同态 $G -> U_d(bb(C))$ 互相诱导，构成一一对应，圆群与实数乘法群的一维表示是其特例。

#definition[][特征标、迹距离与联合忠实族]

设 $pi$ 为 $G$ 在有限维内积空间 $V$ 上的酉表示，$chi_pi(g) = op("tr")(pi(g))$。称 $chi_pi$ 忠实，若 $chi_pi(g) = chi_pi(1)$ 蕴含 $g = 1$。对紧群 $G$ 的不可约连续酉表示的有限族 $Delta = (Delta_1, dots, Delta_k)$，称其联合忠实，若 $inter.big_(m=1)^k op("ker") Delta_m = {1}$；定义
$ d_Delta(g)^2 = sum_(m=1)^k lr((op("dim") Delta_m - "Re" chi_(Delta_m)(g))) , quad d_Delta(x, y) = d_Delta(x^(-1) y) . $

#theorem[][Hilbert–Schmidt 位移恒等式与特征标忠实性]

设 $(e_i)$ 为 $V$ 的标准正交基，则
$ sum_i norm(pi(g) e_i - e_i)^2 = 2 lr((op("dim") V - "Re" chi_pi(g))) . $
于是 $g$ 作用为恒等当且仅当 $chi_pi(g) = chi_pi(1)$，且 $pi$ 为单射当且仅当其特征标忠实。

#proof[展开位移平方并对标准正交基求和，交叉项化为 $op("tr")(pi(g))$ 的实部。]

#theorem[][算子值 Fourier 分析与 $L^2$ 乘子]

设 $G$ 为紧群，$mu$ 为归一化 Haar 测度，$(Delta_i)_(i in I)$ 为不可约连续酉表示的代表族。对 $f in L^2(G)$ 令 $hat(f)(i) = integral_G f(x) Delta_i(x)^* dif mu(x)$，则 Plancherel 恒等式
$ sum_(i in I) op("dim") Delta_i norm(hat(f)(i))_"HS"^2 = norm(f)_2^2 $
及其极化形式成立；有限支撑的 Fourier 合成与取系数正交并给出逐点反演，系数全为零则 $f$ 在 $L^p$ 中为零。一族符号 $(sigma_i)$ 定义 $L^2$ 乘子当且仅当 $sup_(i in I) norm(sigma_i) < infinity$，此时存在唯一的连续线性算子 $T$ 使 $hat(T f)(i) = sigma_i hat(f)(i)$，且 $norm(T) = sup_(i in I) norm(sigma_i)$；乘子与左平移交换。

#proof[正交关系与 Peter–Weyl 基给出 Plancherel 恒等式。]

#theorem[][紧李群上的光滑性、迹度量与体积估计]

设 $G$ 为紧豪斯多夫光滑李群，建模于 $n$ 维实赋范空间 $E$，$kappa$ 为单位元处的局部坐标。则 $G$ 无小子群，每个范数连续的有限维复表示光滑，且存在不可约酉表示的有限联合忠实族 $Delta$。此时 $d_Delta$ 诱导与原拓扑一致的度量，$v mapsto d_Delta(kappa(v))$ 与 $norm(v)$ 局部双 Lipschitz，平方迹距离的一阶导数为零而 Hessian 严格正定，故
$ c_1 r^n <= mu(lr({ g | d_Delta(g) < r })) <= c_2 r^n , $
即 $(G, d_Delta, mu)$ 为 Ahlfors 正则的倍增度量测度空间。对连续、非负定且局部 Ahlfors 正则的规范 $rho$，可构造积分为 $1$ 的径向光滑磨光子 $phi_r$；它在 $rho$ 对称时满足 $phi_r(g^(-1)) = phi_r(g)$，共轭不变时为类函数，卷积可交换，且 $norm(phi_r)_infinity asymp r^(-1)$、$norm(phi_r)_2 asymp r^(-1/2)$。

#proof[无小子群由局部平方映射在 $0$ 处的导数为倍增得到，可微性来自 Cartan 卷积磨光，联合忠实族与局部双 Lipschitz 性由 $d_Delta$ 的二阶展开给出。]

#theorem[][非阿基米德群上的光滑向量与可容许性]

设 $G$ 为局部紧非阿基米德群，$pi$ 为 $G$ 在 $H$ 上的强连续酉表示。则光滑向量稠密。对紧开子群 $K$，平均算子 $P_K$ 是到 $H^K$ 的幂等投影，压缩算子 $P_K pi(f) P_K$ 给出 Hecke 算子。$pi$ 拓扑不可约当且仅当这些 Hecke 算子没有非平凡闭不变子空间；$pi$ 可容许当且仅当每个 $H^K$ 有限维，此时拓扑不可约蕴含光滑表示代数不可约；$pi$ 可容许又当且仅当每个积分算子 $pi(f)$ 为紧算子。

#proof[光滑向量由紧开子群平均逼近，不可约性判据来自 $K$-不变向量与双陪集指示函数生成的 Hecke 代数。]

在晶体一侧，设 $P$ 为有限约化根数据，$b$ 为其基。正常晶体由载体 $B$、权、升降算子 $tilde(e)_i, tilde(f)_i$ 及 $epsilon_i, phi_i$ 组成并满足串公理。$i$-最高元 $u$ 的 $i$-串纤维与 $lr({0, dots, phi_i(u)})$ 一一对应。沿字反复取串头得到串坐标，权的平衡公式把它们与单根的线性组合联系起来。字晶体 $B^*$ 的定长限制满足 $op("ch")(B^k) = op("ch")(B)^k$，最高权字的前缀仍为最高权。在 Lakshmibai–Seshadri 路径上，Littelmann 算子保持路径，直路径是唯一最高权元，晶体图连通。在 $op("GL")_(n+1)$ 上，有界半标准 Young 表在读字下嵌入字晶体并与 Robinson–Schensted 行插入相容，其特征标重数即 Kostka 数。串锥是路径串坐标生成的凸锥的闭包，与上三角余根半空间相交得串多面体，令尾部坐标为零得 Demazure 串多面体；相似变换把串坐标对角伸缩并把串锥映入另一串锥，辛情形则由 Cleusters–Fourier–Lerner 字与单模仿射等价给出。

#theorem[][Demazure 串性质、Demazure 算子与 Weyl 特征公式]

设 $c$ 为根数据 $P$（基 $b$）上的有限正常晶体。对简单根 $i$ 与 $S subset B$，$S$ 满足 Demazure $i$-串性质（对升算子封闭，且在升算子有定义时对降算子封闭）当且仅当对每个 $i$-最高元 $u$，$S$ 与 $u$ 的串纤维的交为空、仅含 $u$、或为该串的初始段。此时沿 $i$-串向下饱和使形式特征标变为整 Demazure 算子 $D_i$ 作用的结果，逐字迭代即
$ op("ch")(frak(F)_omega(S_0)) = D_(i_1) dots D_(i_r) op("ch")(S_0) . $
若 $B$ 由最高元 $h$ 沿最长元的约化字饱和生成，则 $op("ch")(B) = D_(i_1) dots D_(i_r) e^(op("wt") h)$；对 LS 路径晶体，乘以 Weyl 分母后得到带点作用的交错 Weyl 轨道和。

#proof[单串恒等式把一条 $i$-串上的权单项式之和写成 $D_i e^(op("wt") u)$，串性质使饱和逐纤维分解为单串情形，再对字归纳。]
