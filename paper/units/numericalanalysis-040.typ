== 树张量网络与最小二乘变分

#definition[树张量网络][
设 $T=(V,E)$ 为有限树，$X subset.eq V$ 为外部物理顶点集，$n:X -> bb(N)$ 给出物理维数，$r:E -> bb(N)$ 给出键维数。对 $e in E$，记 $I_e = lr(\{1, dots, r(e)\})$，并记 $E_q$ 为与顶点 $q$ 关联的边集。每个顶点 $q$ 配有一个局部核 $C_q$，其模式由物理轴（当 $q in X$ 时）与 $E_q$ 中的键轴组成。在外部多重指标 $i$ 处的离散收缩为
$ M(i) = sum_(alpha in product_(e in E) I_e) product_(q in V) C_q(i_q, (alpha_e)_(e in E_q)), $
其中内部顶点的物理轴视为单点。若物理指标由函数族参数化，并将相应求和换为函数求值，则得到函数型树张量网络。
]

树网络的基本结构是沿边分离键指标。对边 $e=\{v,k\}$，删去 $e$ 后树分为含 $v$ 与含 $k$ 的两侧；将每一侧的内部键收缩成以边界键为参数的分支因子，便得到如下分解。

#theorem[边割分解与递归分支][
设 $e=\{v,k\}$ 为 $T$ 的边，$S_v$ 与 $S_k$ 为删去 $e$ 后所得的两侧顶点集。对任意外部指标 $i$，有
$ M(i) = sum_(alpha=1)^(r(e)) D_v(alpha, i_(S_v)) D_k(alpha, i_(S_k)). $
固定边 $e$ 及边界键后，每个分支因子可在其根顶点处递归分解为该顶点的局部核与各子分支因子之积；当根顶点为叶时，只剩该顶点的局部核。
]

#proof[
删去 $e$ 后，每个局部核只涉及所在侧的顶点和内部边，故全局乘积按两侧分离；对其余全部键指标求和即得第一式。固定边界键，在含 $v$ 的一侧选择与 $v$ 相连的诸分支，重复按边分离的论证，即得对子分支乘积的递归分解；叶端没有子分支，故退化为局部核求值。
]

#proposition[规范、恢复与消息传递][
对任一满足 $M(i) != 0$ 的实树张量网络，可按正标量逐节点缩放，使各局部核达到平衡的单位范数，而整体收缩只乘以这些标量之积。若各草图片段因子列满秩且相应边矩阵分解具有满秩，则各节点的草图线性系统可唯一确定局部核，至多相差一个可逆边规范；在正交边规范下，局部核的 Frobenius 范数保持不变，而整体收缩不变。节点的模式矩阵化还把整体内积归约为以分支 Gram 消息表示的局部二次型；对局部平方残差加对数障碍时，强凸性在有界正象限上成立，在无界正象限上则可能失效。路径树、爪形树与四元树上的具体例子给出键秩为一与更高秩的分离见证。
]

下面转向线性系统的最小二乘扰动理论。

#definition[三类最小二乘扰动][
设 $A in bb(R)^(m times n)$，$b in bb(R)^m$，$x in bb(R)^n$，矩阵范数取 Frobenius 范数。记
$ r(x)=A x-b, quad d(x)=b-A x. $
普通最小二乘以下式为其残差扰动：
$ rho_O(x)=r(x). $
数据最小二乘在 $x != 0$ 时取秩至多为一的扰动矩阵
$ E_D(x)=frac(1, norm(x)^2)d(x)x^T, $
它满足 $(A+E_D(x))x=b$。总体最小二乘同时扰动矩阵与右端：
$ E_T(x)=frac(1, norm(x)^2+1)d(x)x^T, quad rho_T(x)=-frac(1, norm(x)^2+1)d(x), $
并满足 $(A+E_T(x))x=b+rho_T(x)$。直接计算得
$ norm(E_D(x))_F^2 = frac(norm(d(x))^2, norm(x)^2), quad norm(E_T(x))_F^2+norm(rho_T(x))^2 = frac(norm(d(x))^2, norm(x)^2+1). $
]

#theorem[固定与全局变分刻画][
对每个固定的 $x$，有
$ op("min")_(A x=b+rho) norm(rho)^2 = norm(r(x))^2, $
$ op("min")_((A+E)x=b) norm(E)_F^2 = frac(norm(d(x))^2, norm(x)^2) quad (x != 0), $
$ op("min")_((A+E)x=b+rho) (norm(E)_F^2+norm(rho)^2) = frac(norm(d(x))^2, norm(x)^2+1). $
对 $x$ 取下确界后，三种全局问题分别等价于对 $norm(r(x))^2$、$norm(r(x))^2 slash norm(x)^2$（$x != 0$）与 $norm(r(x))^2 slash (norm(x)^2+1)$ 取下确界。普通最小二乘的全局下确界由 $x_0=A^+ b$ 处的残差达到；数据最小二乘在 $x != 0$ 上取全局下确界，当 $b != 0$ 时方程 $(A+E)x=b$ 的解自动满足 $x != 0$，故可去掉该限制；总体最小二乘的全局等价性对一切 $A,b$ 无条件成立。
]

#proof[
第一式由 $rho=r(x)$ 直接得到。若 $(A+E)x=b$，则 $norm(r(x))^2=norm(E x)^2 <= norm(E)_F^2 norm(x)^2$，而定义中的 $E_D(x)$ 使等号成立，故得第二式。对于总体最小二乘，把 $b-A x$ 写成扩展向量 $(E,-rho)$ 在 $(x,1)$ 上的作用，Cauchy--Schwarz 不等式给出 $(norm(E)_F^2+norm(rho)^2)(norm(x)^2+1)$ 的下界，而 $E_T(x),rho_T(x)$ 达到该下界。最后对 $x$ 取下确界；普通最小二乘的全局极小由 Moore--Penrose 伪逆给出的最小二乘解达到，其余两种等价性随即成立。
]

#theorem[一维总体最小二乘][
设 $E$ 为实内积空间，$s,y in E$，且
$ gamma = lr(chevron.l s, y chevron.r) != 0. $
令 $r(alpha)=alpha y-s$，并定义
$ q(alpha) = frac(norm(r(alpha))^2, alpha^2+1), quad alpha in bb(R), $
以及
$ alpha_0 = frac(norm(s)^2-norm(y)^2 + sqrt((norm(y)^2-norm(s)^2)^2+4 gamma^2), 2 gamma), $
$ lambda = frac(norm(y)^2+norm(s)^2 - sqrt((norm(y)^2-norm(s)^2)^2+4 gamma^2), 2). $
则对一切 $alpha$ 有
$ norm(r(alpha))^2 - lambda dot (alpha^2+1) = (norm(y)^2-lambda)(alpha-alpha_0)^2, $
从而 $alpha_0$ 是 $q$ 的唯一全局极小点，极小值为 $lambda$，并且两个方向的最优步长互为倒数。普通与数据最小二乘的唯一极小点分别为
$ frac(lr(chevron.l s, y chevron.r), norm(y)^2), quad frac(norm(s)^2, lr(chevron.l s, y chevron.r)). $
当 $gamma=0$ 且 $norm(s) <= norm(y)$ 时，$alpha=0$ 达到 $q$ 的全局极小；若 $norm(y)<norm(s)$，则下确界为 $norm(y)^2$，但不由任何实数 $alpha$ 达到。
]

#proof[
令 $Delta=sqrt((norm(y)^2-norm(s)^2)^2+4 gamma^2)$。展开 $norm(r(alpha))^2$ 并与 $lambda dot (alpha^2+1)$ 相减；二次项系数为 $norm(y)^2-lambda > 0$，一次项由 $alpha_0$ 消去，常数项亦配方相消，即得恒等式。因 $norm(y)^2 > lambda$，等号仅在 $alpha=alpha_0$ 处成立。交换 $s$ 与 $y$ 可见两个最优步长互为倒数；普通与数据最小二乘的结论分别由二次函数配方及同一 Cauchy--Schwarz 论证得到。
]
