== 无导数优化中的直接搜索、二次模型与罚方法

设 $E$ 为实向量空间。若集合 $D$ 的正锥包等于 $E$，称 $D$ 正生成 $E$，有限表按其元素集同样定义。标准有符号坐标基与最小正基都是典型例子；正生成性在可逆线性变换下保持。正维空间中，有限正生成集至少含 $n+1$ 个元素，且对任意非零 $v$ 存在 $d in D$ 使内积为正。

设 $x in bb(R)^n$，$delta$ 为尺度，$G$ 为方阵。格点网格定义为
$ M(x, delta, G) = lr(\{ x + delta G z | z in bb(Z)^n \}) . $
它包含中心且平移不变；整数细分包含原网格，并在正维、$G$ 可逆、$delta != 0$ 与 $abs(k) >= 2$ 时严格扩大。网格自适应搜索的尺度函数 $min(Delta, Delta^2)$ 单调，且与 $Delta$ 之比趋于零，幂次层级给出相应嵌套。

插值模板更新时只出现坐标秩二对称扰动 $E_(k,w) = e_k w^T + w e_k^T$。若 $W$ 对称可逆，置 $H=W^(-1)$、$a=H e_k$、$b=H w$、$alpha=e_k^T H e_k$、$tau=e_k^T H w$、$q=w^T H w$ 与 $D=(1+tau)^2-alpha q$，则
$ op("det")(W+E_(k,w)) = op("det")(W) D, $
且 $D != 0$ 时
$ (W+E_(k,w))^(-1) = H + D^(-1) lr( q a a^T + alpha b b^T - (1+tau)(a b^T+b a^T) ) . $
单点替换与坐标反射均可归入这一形式。

最小 Frobenius 范数二次插值以基点 $x_0$ 为中心，令 $y_i = "nodes"_i - x_0$，共有 $m$ 个节点。取坐标矩阵 $M_X$，其首行为 $1$，其余各列为 $y_i$ 的坐标；再令 $(A_X)_(i j) = 1/2 chevron.l y_i, y_j chevron.r^2$，并置 KKT 矩阵
$ K_X = mat(delim: "(", A_X, M_X^T; M_X, 0) . $
KKT 方程等价于零空间条件 $sum_i lambda_i = 0$、$sum_i lambda_i y_i = 0$ 与 $H = sum_i lambda_i y_i y_i^T$。若 $K_X$ 可逆且每个 Lagrange 多项式在半径 $Delta$ 的闭球上绝对值不超过 $Lambda$，称模板为 $Lambda$-适应。

#theorem[最小 Frobenius 范数插值][
若 $K_X$ 可逆，则 KKT 系统有唯一解，并给出所有可行中心二次模型中 Frobenius 范数最小的 Hessian。相应 Lagrange 多项式满足 Kronecker 性质 $ell_i("nodes"_j) = delta_(i j)$，精确复现仿射函数，且 $Lambda$-适应性在正交变换下不变。以 $x_0$ 为中心的 $2n+1$ 点正交十字模板在 $Delta > 0$ 的闭球上为 $1$-适应。若 $f$ 具有 $L$-Lipschitz 梯度并以 $Lambda$-适应模板插值，则中心及球上的梯度误差为 $O((Lambda+kappa_B)Delta)$，函数值误差不超过 $((m Lambda+1/2)(L+kappa_B))Delta^2$。当插值值仅有 $kappa Delta^2$ 的误差时，模型 Hessian 范数由 $Lambda$ 直接控制，可去掉外部的 $kappa_B$ 假设；确定二次模板含 $n(n+3)/2+1$ 点时，梯度误差常数为 $O(n^4)$。
]

称 $A$ 为充分集，若 $A subset.eq overline(op("int") A)$；称 $A$ 为 $f$ 的连续集，若 $f$ 在 $A$ 上有限且连续。在 $A$ 内取 $f$、在 $A$ 外取 $+infinity$ 得到极端障碍。若 $a in overline(A)$，且某邻域内障碍的下确界等于 $a$ 处顺序聚点集的下确界，则称 $a$ 为广义局部极小点。对中心 $x$ 与历史集 $H$，覆盖算子由闭单位球中使 $x+d$ 到 $H$ 的距离最大的方向 $d$ 组成。覆盖序列从可行点出发，迭代点属于历史，历史单调递增，并按覆盖方向更新且保持障碍值不增。

#theorem[覆盖直接搜索的收敛性][
设 $X$ 可划分为充分连续集，且所有实下水平集有界。则覆盖序列的任一聚点都是 $f$ 在 $X$ 上的广义局部极小点；若该聚点可行且 $f$ 在此下半连续，则它是通常的局部极小点。结论在真半范数加法群中成立，并给出由单点历史起始的有限算法运行形式；在任意聚点处，历史点集的并在单位球内稠密。
]

#proof[
障碍值沿迭代单调不增，故在聚点 $x^*$ 处取得极限。历史包含每步迭代点且单调扩张；覆盖算子的最远点性质保证任一靠近 $x^*$ 的点均可由历史中的点逼近，因此历史并在单位球内稠密。于是极限值属于 $x^*$ 处的顺序聚点集，障碍在 $x^*$ 邻域的下确界等于该顺序聚点集的下确界，按定义得到广义局部极小。若 $x^*$ 可行且 $f$ 下半连续，则该下确界等于 $f(x^*)$，从而局部最优；有界实下水平集保证聚点存在。
]

在闭箱 $B$ 上，设其由 $l_i <= x_i <= u_i$ 给出，并取 $alpha_i >= 0$。坐标 $alpha$BB 欠估计为
$ U_(l,u,alpha)(x) = f(x) + sum_i alpha_i (l_i-x_i)(u_i-x_i) . $
箱内乘积非正，故 $U_(l,u,alpha) <= f$；各顶点处取等号，整体间隙不超过 $sum_i alpha_i (u_i-l_i)^2/4$，中点处间隙取等。所有 $alpha_i$ 相等时称均匀 $alpha$BB 模型。

#theorem[$alpha$BB 的凸性与强凸性][
设 $l_i<u_i$，$f$ 在闭箱上二次连续可微。坐标 $alpha$BB 模型为凸欠估计器，当且仅当对每个 $x$ 有 $nabla^2 f(x) + 2 op("diag")(alpha)$ 半正定。均匀模型中使模型凸的最小参数为 $op("max")(0, op("sup")_x lr(-lambda_("min")(nabla^2 f(x))/2))$；将 $0$ 换为强凸模数 $mu$ 即得 $mu$-强凸的相应阈值。若 $f$ 的梯度 $L$-Lipschitz，则均匀模型为 $(2alpha-L)$-强凸，特别当 $alpha >= L/2$ 时凸。严格箱条件不可省略，单点箱给出反例。
]

当 Hessian 未必半正定时，取正则化矩阵 $M+(2alpha+r)I$。若 $M+2alpha I$ 半正定且 $r>0$，则该移位正定，其逆的范数不超过 $1/r$。对 $g != 0$，正则化牛顿步 $p = -(M+(2alpha+r)I)^(-1)g$ 严格下降，且 $norm(p) <= norm(g)/r$，并有定量界
$ g^T p <= -frac(norm(g)^2, norm(M)+2alpha+r), quad g^T p <= -frac(r norm(g) norm(p), norm(M)+2alpha+r) . $

对等式约束 $h(u)=0$ 与目标 $phi(u)$，取非负残差罚 $sigma$，令
$ L(u,c) = phi(u) + c sigma(h(u)), quad q(c) = op("inf")_(u in U) L(u,c) . $

#theorem[精确罚参数与对偶间隙][
设 $sigma(0)=0$ 且 $sigma>=0$。则 $q$ 弱受约束最优值支配：$h(u)=0$ 时 $q(c) <= phi(u)$；$q$ 关于 $c$ 单调不减且为凹函数。若极小元选择 $c mapsto u_c$ 的残差 $sigma(h(u_c))$ 在 $c_0$ 连续，则 $q$ 在 $c_0$ 可微且 $q'(c_0) = sigma(h(u_(c_0)))$。若 $overline(c)>=0$ 使每个 $c >= overline(c)$ 的无约束极小元都满足约束，则称其为精确罚阈值；此时对一切 $c >= overline(c)$ 有 $q(c) = phi(u_c)$，$c$ 是 $q$ 在非负参数上的最大点，且 $overline(c)$ 处的极小元在更大参数下仍为极小元。若每个正参数子问题均有极小元，则最小非负精确罚阈值唯一。
]

参数更新可取 $c^+ = c + (alpha+1)s norm(h(u))$；当残差为正时它严格增大参数。原对偶罚步长区间由 $min(eta, norm(h(u))_2)$ 与 $max(beta, norm(h(u))_1 + norm(h(u))_2)$ 界定，$eta<beta$ 时非空。纯 Polyak 更新为 $c^+ = c + (overline(q)-q(c))/sigma(h(u))$；若 $q'(c) = sigma(h(u)) != 0$，这正是 $q$ 的牛顿根步。

#example[一维精确罚阈值][
取 $U=Y=bb(R)$，$phi(u)=u^2/2$，$h(u)=u+1$，$sigma(y)=abs(y)$。约束问题唯一解为 $u=-1$；最小非负精确罚阈值为 $overline(c)=1$。当 $c<1$ 时无约束极小点不满足约束，而当 $c>=1$ 时极小点落在 $u=-1$，故阈值不可再降低。
]
