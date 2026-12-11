== 度量图上的 Sobolev 空间、Schrödinger 谱与长期行列式

设 $G$ 是度量多重图：它由顶点集 $V$、有界边集 $cal(E)_b$ 与射线集 $cal(R)$ 组成，每条有界边 $e$ 带有正长度 $ell_e$ 并连接两个端点，每条射线附着于一个顶点；$G$ 的点集由顶点以及各边与射线上的坐标参数构成，其上的距离由边长度诱导。顶点间的组合步行是沿边正向或反向的有限步，长度为所经边长之和；任意两点间的分段坐标步行由若干段边或射线上的坐标区间组成，长度为 $sum_i |t_i - s_i|$。若函数在每条边与射线上均为 $1$-Lipschitz，则沿任一从 $x$ 到 $y$、长度为 $L(gamma)$ 的分段步行 $gamma$ 有 $ |f(y) - f(x)| <= L(gamma) $。

#definition[可容许度量图][称 $G$ 可容许，若它是连通的（顶点集非空且任意两顶点可由组合步行连接）、局部有限（每个顶点只邻接有限条半边）、有界边与射线至多可数，且存在 $ell_0 > 0$ 使 $ell_e >= ell_0$ 对所有有界边成立。顶点集、有界边集与射线集均有限时，称 $G$ 为有限图。]

去掉全部射线得到的有界核与 $G$ 同为步行连通的。在半径 $R > 0$ 处截断每条射线，得到无射线的有限图 $Sigma_R$ 及其边界顶点 $xi_r(R)$；

以下设 $G$ 无射线且只有有限条有界边。

#definition[Sobolev 形式域][记 $L^2(Gamma) = plus.o.big_(e in cal(E)_b) L^2(0, ell_e)$，$cal(H)^1(Gamma) = plus.o.big_e H^1(0, ell_e)$。给定 Dirichlet 顶点集 $D subset V$，形式域 $cal(Q)_D(Gamma)$ 是 $cal(H)^1(Gamma)$ 的闭子空间，由在每个顶点处各邻接半边上的迹相等、且在 $D$ 中顶点处取零的元组成；$D = emptyset$ 时即得整体连续的 $H^1(Gamma)$。]

形式域中的元在每条边上有连续代表，并在顶点处有连续取值（孤立顶点处取零），相应的 $L^2$ 嵌入为单射。每条边上有 Morrey 型 $1/2$-Hölder 估计 $ |u(x) - u(y)| <= sqrt(|x - y|) norm(u'_e) $，并有定量插值不等式 $ norm(u)_infinity^2 <= eta norm(u')^2 + (max_e ell_e^(-1) + eta^(-1)) norm(u)^2 $。

#theorem[紧性][形式域到 $L^2(Gamma)$ 的自然嵌入是紧算子，其像在 $L^2(Gamma)$ 中稠密；$cal(Q)_D(Gamma)$ 中的有界列有弱收敛子列，且其连续代表在 $C(Gamma)$ 中一致收敛。]

#proof[由边上的插值不等式与 Arzelà–Ascoli 定理得到一致紧性，再与弱紧性合并即得。]

在形式域上取实位势 $q in L^2(Gamma)$ 与顶点 $delta$-耦合 $alpha : V -> bb(R)$，定义对称双线性型 $ frak(a)_q (u, w) = integral u' w' + integral q u w + sum_(v in.not D) alpha(v) u(v) w(v) $。令 $A_q = sum_(v in.not D) |alpha(v)| + sqrt(L) norm(q)$，其中 $L$ 为总长度，并令 $c(q) = A_q (max_e ell_e^(-1) + 2(A_q + 1)) + 1$，则移位型 $frak(a)_q + c lr(chevron.l u, w chevron.r)_(L^2)$ 在 $c >= c(q)$ 时以 $1/2$ 为强制常数。

#theorem[变分谱][当 $c >= c(q)$ 时，移位型给出紧的自伴预解式 $(cal(L)(q) + c)^(-1)$。由 Courant–Fischer 极小极大公式定义的特征值 $lambda_0(q) <= lambda_1(q) <= dots$ 单调不减并趋于 $+infinity$，$L^2(Gamma)$ 有由相应特征函数构成的标准正交基；复化之后实、复两种极小极大刻画一致。]

#proof[强制性与前述紧性使预解式成为紧自伴算子，再应用谱定理与极小极大原理。]

谱对数据单调：若 $frak(a)_(q_1) <= frak(a)_(q_2)$ 则 $lambda_k(q_1) <= lambda_k(q_2)$；常位势 $c$ 使每个特征值平移 $c$；若 $ |q_1 - q_2| <= M $ 几乎处处，则 $ |lambda_k(q_1) - lambda_k(q_2)| <= M $；位势弱收敛时固定指标的特征值收敛（计重数），强收敛时特征值映射连续。区间图上自由 Kirchhoff 型的基态特征值为零，在端点加 Dirichlet 条件后则严格为正。

设 $cal(D)_0(Gamma) subset plus.o.big_e H^2(0, ell_e)$ 为与 $q$ 无关的算子域。分部积分给出 $ frak(a)_q (U, w) = lr(chevron.l cal(L)(q) U, w chevron.r)_(L^2) $；形式域中的弱解唯一提升为算子域中的元，弱特征函数亦然。在度量树中，测地凸性与道路连通性等价，任意连续道路的像包含其端点的测地线段；非空紧连通子集有唯一最近点，任意两个不交的紧连通子集有唯一的桥。有限度量树上的长度测度有限，测地线段的测度等于两点距离，闭管状邻域测地凸，其长度随半径的增长是 Lipschitz 的，且每个中间长度都由某个闭连通子集取得。实树到任意 $p$-Banach 空间（$0 < p <= 1$）的 Lipschitz 扩张成立，并带有显式常数 $ (2727/400) 9^(1/p - 1) $。

截断图 $Sigma_R$ 上存在唯一的多尾 Dirichlet Green 函数 $G_R$，满足 $ Delta_(Sigma_R) G_R = nu_R - n_H delta_b $，其中 $nu_R = sum_r lambda_r(R) delta_(xi_r(R))$，且 $sum_r lambda_r(R) = n_H$。当 $R -> infinity$ 时 $lambda_r(R) = 1 + O(R^(-1))$，而 $G_R$ 在紧集上与 $R$ 相差一致有界。

#theorem[长期行列式的零点与重数][设 $G$ 连通、有限且非空，$S(z)$ 为单步键散射算子，$F(z) = op("det")(1 - S(z))$。则 $F$ 是整函数，在实轴之外无零点，满足变换 $z -> -z$ 下的函数方程与关于虚轴的 Schwarz 反射对称 $overline(F(z)) = F(-overline(z))$。在每个实波数 $k_0$ 处，$F$ 的解析消失阶等于 $1 - S(k_0)$ 的核的维数；特别地，$F$ 在零点的消失阶为 $1 + beta(G) = 2 - chi(G)$，在 $k_0 != 0$ 处则等于 Kirchhoff 特征值 $k_0^2$ 的几何重数，也等于变分特征频率序列中取到 $|k_0|$ 的指标个数。]

#proof[消失阶与散射核维数的相等由一阶导数的 Fredholm 型展开得到，重数与 Kirchhoff 谱的对应则由散射矩阵在实波数处的显式 Kirchhoff 公式给出。]

记 $Phi(z) = L + i F'(z)/F(z)$。它在 $F$ 的零点之外解析，在全平面亚纯，并满足奇反射对称；在上半平面有迹展开 $L + i sum_(m >= 0) op("tr")(D S(z)^(m+1))$ 及按周期轨道分组的展开。实零点按重数加权的 $1/(1+r^2)$ 可和，单位圆盘内的零点总数有统一的 Blaschke 上界，竖直线上的带状估计保证可选取使 $F$ 无零点的横坐标。

#theorem[Poisson 表示][对任意 $k_0 in bb(R)$ 与 $epsilon > 0$，$op("Re") Phi(k_0 + i epsilon)$ 等于按重数对 $F$ 的全部实零点求和的 Poisson 核的绝对收敛级数；令 $epsilon -> 0^+$，该表达式与任意 Schwartz 检验函数配对收敛到按重数计的迹。]
