== 高阶 Gagliardo–Nirenberg 不等式、分数阶 Sobolev 空间与几何刚性

设 $E$ 为 $d$ 维实内积空间，赋以典范 Lebesgue 测度。对导数阶 $1 <= j < k$、插值权 $theta$ 与指标 $p, q, r$，称六元组 $(j, k, p, q, r, theta)$ 是可容许的，如果 $1 <= q$，$1 < p$，$1 <= r$，$j/k <= theta <= 1$，且标度恒等式
$ 1/p = j/d + theta (1/r - k/d) + (1 - theta)/q $
成立。它正是齐次伸缩律
$ norm(D^j (u(c dot.op x)))_(L^p) = c^(j - d/p) norm(D^j u)_(L^p) $
的指数平衡。端点组 $(1, 2, infinity, 2, infinity, (d+2)/(d+4))$ 在任何正维数下可容许，一致 Kolmogorov–Landau 端点 $theta = j/k$ 亦然；而临界指数 $r = d$ 不可能出现在可容许组中。

#theorem[显式梯度估计][
设 $u : E -> bb(R)$ 为二阶连续可微函数，$u in L^2(E)$，$D^2 u in L^infinity(E)$，并令 $theta = (d+2)/(d+4)$。则对每个 $x_0 in E$，
$ norm(nabla u(x_0)) <= C_d norm(D^2 u)_(L^infinity)^theta norm(u)_(L^2)^(1-theta), quad C_d = lr((256 4^d / abs(B(0, 1))))^(1/(d+4)) > 0, $
且同一常数给出梯度的一致 $L^infinity$ 估计。
]

#proof[
这是高阶 Gagliardo–Nirenberg 插值在端点 $(L^infinity, L^2, L^infinity)$ 的情形；权 $theta$ 由标度平衡唯一确定，常数的显式形式来自以单位球体积所作的归一化。
]

在 $d = 1$ 时，取由光滑截断函数 $chi$ 与正弦函数构成的重伸缩族 $x |-> chi(n x) sin(n x)$，可知当 $theta < 3/5$ 时相应的估计不能成立；即使限于支集落在固定紧区间 $[-2, 2]$ 内的光滑函数，未伸缩的振荡族 $x |-> chi(x) sin(n x)$ 在 $theta < 1/2$ 时也给出同样的反例。

#definition[分数阶空间 $H^s(Omega)$][
设 $Omega subset E$，$s in bb(R)$。$H^s(Omega) = W^{s,2}(Omega)$ 是 $L^2(Omega)$ 中使 Gagliardo 能量
$ integral.double_(Omega times Omega) (u(x) - u(y))^2 / norm(x - y)^(d + 2 s) dif x dif y $
有限的元素所成的实线性空间；相互作用权 $norm(x - y)^(-(d + 2 s))$ 在对角线之外处处有限。
]

借由差分图 $u |-> (u, (x, y) |-> u(x) - u(y))$ 嵌入 $L^2(Omega) times L^2(Omega times Omega)$（第二个因子带权的乘积测度），$H^s(Omega)$ 成为完备的实 Hilbert 空间，且到 $L^2(Omega)$ 的包含是压缩的。其范数与内积分别分解为 $L^2$ 部分与 Gagliardo 半范数部分：
$ norm(u)^2 = norm(u)_(L^2(Omega))^2 + [u]_(H^s(Omega))^2 . $
相应的对称双线性型由 Fubini 定理写成对 $x$ 与 $y$ 的累次积分，一维时核为 $abs(x - y)^(-(1 + 2s))$。在零测集上改变 $Omega$ 只给出满射线性等距；有限测度区域上的常数函数属于该空间；若 $f(0) = 0$ 且 $abs(f(a) - f(b)) <= L abs(a - b)$，则复合 $u |-> f compose u$ 保持 $H^s(Omega)$，特别地绝对值、正部与负部算子均在其中封闭。

设 $Omega$ 有界。其上的每个 $K$-Lipschitz 函数属于 $W^{s,p}(Omega)$，其中 $0 < p$，$s < 1$；全局 Lipschitz 函数在任意有界子集上亦然，无需对 $Omega$ 作可测性假设。反之，若 $s >= 1$ 且 $m != 0$，则仿射函数 $x |-> m x + c$ 在任何非空开区间上的二次 Gagliardo 能量为无穷，故条件 $s < 1$ 是尖锐的。有限性来自差商估计与核在 $s < 1$ 时的可积性，发散性由对角线附近的积分直接得到。

余下部分转向几何刚性。记 $op("dist")(A, "SO"(n))$ 为矩阵 $A$ 到特殊正交群的 Frobenius 距离。余子式映射 $A |-> op("cof") A$ 在每个闭球 $norm(A) <= M$ 上 Lipschitz，且 $norm(A - op("cof") A)$ 被 $op("dist")(A, "SO"(n))$ 线性控制；距离函数本身是 $1$-Lipschitz 的，$norm(A)^2$ 与 $n$ 的偏差亦由它控制。其线性化形式为
$ norm((H + H^T)/2) <= op("dist")(I + H, "SO"(n)) + 2 norm(H)^2 . $
此外，有限测度集上的每个 $L^2$ 矩阵场都有 $L^2$ 最近的常值旋转 $R_0 in "SO"(n)$，且 $integral (R_0^T F - I)$ 是对称矩阵。

#lemma[Piola 恒等式][
设 $v : bb(R)^n -> bb(R)^n$。若 $v$ 在点 $x$ 处二阶连续可微，则余子式矩阵的每一行在该点无散度；若 $v$ 在开集 $U$ 上二阶连续可微或局部 Lipschitz，则对每个检验函数 $phi$ 与每一行 $i$，
$ integral_U sum_j (op("cof") D v)_(i j) partial_j phi dif x = 0 . $
当 $U$ 有界时，该等式对任意 $w in W_0^{1,2}(U)$ 的弱梯度同样成立。
]

#proof[
逐点情形由余子式的置换展开与二阶导数的对称性相加消去得到；一般情形先用光滑函数逼近再取极限，最后以稠密性把检验函数推广到 $W_0^{1,2}(U)$。
]

正半径开球都是有界 Lipschitz 区域。其上对称应变恒为零的 $W^{1,2}$ 向量场几乎处处形如 $x |-> A x + b$，其中 $A$ 反对称；由此得到 Jacobian 的斜对称部分均值为零的向量场的 Korn 不等式，且不带 $L^2$ 低阶项。

#theorem[内部球上的 $L^2$ 几何刚性][
设 $n >= 2$。存在只依赖 $n$ 的常数 $C > 0$，使单位球上每个 $W^{1,2}$ 向量场 $(v, D v)$ 都有旋转 $R in "SO"(n)$，使 $D v - R$ 在同心小球 $B(0, 1/32)$ 上的 $L^2$ 偏差被 $C$ 乘以 $D v$ 到 $"SO"(n)$ 的 $L^2$ 距离所控制。经平移与伸缩，同一常数对任意球 $B(x_0, r)$ 成立。
]

#proof[
先对 $K$-Lipschitz 映射证明结论，此时常数依赖 $K$，大能量情形直接与恒等矩阵比较；弱调和向量场在更小的同心球上由 Killing 引理给出常值旋转；一般情形以 Lipschitz 截断逼近，截断误差由球上的 Korn 不等式吸收。
]

#theorem[有界连通 Lipschitz 区域上的全局刚性][
设 $n >= 2$，$U subset bb(R)^n$ 为有界连通的 Lipschitz 区域。若 $bb(R)^n$ 中的球具有尺度不变的内部 $L^2$ 几何刚性估计，则存在只依赖 $U$ 的常数 $C$，使 $U$ 上成立相应的全局 $L^2$ 几何刚性界。
]

#proof[
对 $U$ 作二进 Whitney 球覆盖，沿树结构对相邻层的旋转作加权 $L^2$ 望远镜估计，再用有限连通开覆盖上的重叠比较把局部估计拼接起来；重叠处两个旋转之差由各自到 $"SO"(n)$ 的偏差控制。
]
