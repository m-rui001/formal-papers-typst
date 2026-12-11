== 度量图：最短路度量、周期轨道与谱迹公式

设 $cal(V)$、$cal(E)_b$、$cal(R)$ 为指标集。度量多重图给每条有界边 $e$ 指定起点、终点与正长度 $ell_e$，给每条射线 $r$ 指定附着顶点。

#definition[点载体][
图 $cal(G)$ 的点载体是三类点的不交并：顶点、每条有界边的内部 $union.sq.big_e (0, ell_e)$，以及每条射线的内部 $cal(R) times (0, infinity)$。闭边参数化 $iota_e : bb(R) -> cal(G)$ 把 $t <= 0$ 送到起点、把 $t >= ell_e$ 送到终点、其余点送到边的内部，闭射线参数化 $iota_r$ 类似。
]

每条有界边按方向贡献两个关联半边，自环贡献两次，顶点的度即关联半边的基数。链空间 $bb(F)_2^(cal(E)_b)$ 经关联算子 $partial_1$ 映到 $bb(F)_2^((cal(V)))$，其核是二元圈空间 $Z_1(cal(G); bb(F)_2)$；链 $c$ 的长度是 $sum_(e in op("supp") c) ell_e$。

#theorem[最短路度量][
设 $cal(G)$ 由步行预连通。点载体上有典范的最短路伪度量 $d$，即连接两点的一切分段线段步行长度的下确界；若边长有正下界，则它是度量。沿每条闭边与闭射线为 $1$-Lipschitz 的函数自动全局 $1$-Lipschitz；射线的参数化是等距嵌入；有界边上两点的距离是弦长与绕行距离两者之小。
]

#proof[
把步行按边分段，在每段上估计增量再求和即得全局界；反向不等式由长度趋近下确界的步行得到。
]

开边与开射线是开集，顶点集是闭集，闭边紧，故连通的组合紧图的点载体紧。组合同构诱导点载体之间的满等距。

#proposition[圈空间与最短圈系][
设 $cal(G)$ 有限且连通，则
$ dim_(bb(F)_2) Z_1(cal(G); bb(F)_2) = abs(cal(E)_b) + 1 - abs(cal(V)) =: beta_1(cal(G)) . $
生成树的每条非树边给出唯一的基本圈，它们构成圈空间的一组基。存在按长度排序的分量极小基，即最短圈系；其长度序列在组合同构下不变，且对每个 $r$，长度不超过 $r$ 的圈所张成的子空间的维数等于不超过 $r$ 的最短圈长度的个数。
]

#proof[
维数公式由握手引理与秩—零化度定理给出，基本圈的张成性来自树删边后的连通性，最短圈系的存在与阈值刻画是拟阵交换论证的结果。
]

以顶点 $v_0$ 为基点的距离势函数沿每条边是帐篷函数 $f(iota_e(t)) = min(f(op("src") e) + t, f(op("tgt") e) + ell_e - t)$。

在无射线的图中，非空闭步列按循环旋转取商即得周期轨道 $p$，其长度 $ell(p)$ 与标准 Kirchhoff 顶点散射权 $S_V(p)$ 都与代表元无关，且 $S_V(p^m) = S_V(p)^m$、有限边时 $abs(S_V(p)) <= 1$。每个周期轨道有本原部分与重数。以有向边为指标的键散射矩阵在连通紧图上是酉矩阵；乘以对角传播子 $exp(i k ell_e)$ 得到的一步演化算子 $U(k)$ 在上半平面满足 $norm(U(k)) <= exp(- op("Im") k dot ell_0)$。

#theorem[最短轨道长度][
设 $cal(G)$ 非空、有限边且无射线。则 $ell_min(cal(G)) := inf_p ell(p) > 0$，且下确界由某个周期轨道达到；它等于 $inf_e ell_e$（存在自环时）与 $2 inf_e ell_e$ 中的较小者，无自环时即 $2 inf_e ell_e$。对每个 $R$，长度不超过 $R$ 的周期轨道只有有限多个。
]

#proof[
任何闭步列或者在同一条边上折返，或者至少经过一条边两次；有限边数使长度有界的闭步列只有有限多个，故下确界可达。
]

#definition[分片仿射函数与图 Laplace 算子][
函数 $F : cal(G) -> bb(R)$ 称为分片仿射的，若它沿每条闭边在 $[0, ell_e]$ 上连续且分片线性，沿每条闭射线分片线性并在充分远处线性；按流出斜率约定，$Delta_cal(G) F(x)$ 在顶点处是各关联半边流出斜率之和，在边或射线的内部是右斜率减左斜率。
]

有限边时 $Delta_cal(G) F$ 是有限支撑的原子测度，并有 Dirichlet 型 $cal(E)_cal(G)(F, H) = sum_e integral_0^(ell_e) F'_e(t) H'_e(t) dif t$。在紧图上逐边分部积分得 $sum_x (Delta_cal(G) F)(x) H(x) = - cal(E)_cal(G)(F, H)$，特别地 $Delta_cal(G) F$ 的总质量为零；由此得到极值原理：Dirichlet 能量为零当且仅当函数为常数，全局调和函数必为常数。有限支撑的原子测度是某个分片仿射函数的图 Laplace 算子，当且仅当其总质量为零。于是对 $a != b$ 存在唯一的归一化两点 Green 核 $g_(a, b)$，满足 $Delta_cal(G) g_(a, b) = delta_b - delta_a$ 与 $g_(a, b)(b) = 0$；它非负且在 $a$ 处取最大值， $g_(a, b)(a) = cal(E)_cal(G)(g_(a, b), g_(a, b)) > 0$。

#theorem[Kirchhoff 谱与迹公式][
设 $cal(G)$ 为连通的紧无射线度量多重图，总长度为 $cal(L)$，记 $lambda_j^K$、$lambda_j^D$ 分别为 Kirchhoff 条件与完全解耦 Dirichlet 条件下的零势变分特征值，$k_j = sqrt(lambda_j^K)$。则 $lambda_0^K = 0 < lambda_1^K$，且对每个 $j$ 有
$ lambda_j^K <= lambda_j^D <= lambda_(j + abs(cal(V)))^K , quad ((j + 1 - abs(cal(V))) pi) / cal(L) <= k_j <= ((j + 1 + abs(cal(E)_b)) pi) / cal(L) , $
特别地 $k_j / j -> pi / cal(L)$。对任意 Schwartz 测试函数 $psi$，
$ 2 psi(0) + sum_(m=0)^infinity lr(( psi(k_(m+1)) + psi(- k_(m+1)) )) = chi(cal(G)) psi(0) + cal(L) / pi integral_(-infinity)^infinity psi(k) dif k + 1 / pi sum_p ell(op("prim") p) S_V(p) integral_(-infinity)^infinity cos(k ell(p)) psi(k) dif k . $
]

#proof[
特征值由 Courant—Fischer 变分刻画给出，夹逼与 Weyl 律由各边上 Dirichlet 正弦模式的计数及变分比较得到；迹公式把谱分布与键散射算子幂的迹展开相接，再用轨道余弦级数的绝对可和性取极限。
]

称度量空间为实树，若其中任意两点间的度量线段等距于闭区间且测地三角形是 $0$-薄的。实树满足 Buneman 四点条件，反之，满足四点条件的有限伪度量空间可等距嵌入某棵有限度量树的顶点集。由连续函数 $f : [0, 1] -> bb(R)$ 构造的轮廓树 $[0, 1] / lr(\{ d_f = 0 \})$，其中 $d_f(s, t) = f(s) + f(t) - 2 inf_(r in [min(s, t), max(s, t)]) f(r)$，是紧实树。有限度量树，即连通、无射线且圈空间为零的有限图，恰是点载体为实树的那些图；实树的一阶内蕴 Čech 同调在每个尺度上消失。
