== 格路：连分式、循环引理与反射原理

格路计数把前缀高度的非负条件与形式幂级数恒等式联系起来。设基本步为上升步 $(1,1)$、水平步 $(1,0)$ 与下降步 $(1,-1)$。从高度 $j$ 出发、始终不低于横轴、终止于高度 $l$ 的长度 $p$ 的路径称为 Motzkin 路，不含水平步者称为 Dyck 路。设 $R$ 为交换半环，$b, lambda : bb(N) -> R$。路径的权是各步权之积：上升步的权为 $1$，从高度 $y$ 出发的水平步权为 $b(y)$，下降步权为 $lambda(y)$；记 $M_p(j,l)$ 为从 $j$ 到 $l$ 的长度 $p$ 的权之和。首步分解给出 $M_(p+1)(j,l)$ 的三项递推；水平权恒为零时它退化为 Dyck 路的加权和，并在 $p+j+l$ 为奇数时消失。拼接、抬高与首回分解给出结构归纳原理，长度 $n$ 的 Motzkin 游程与半长 $n$ 的 Dyck 游程分别由 Motzkin 数与 Catalan 数计数。

#definition[广义 m-Dyck 路][设 $m >= 1$。广义 m-Dyck 路从高度 $j$ 出发，以上升步 $(1,1)$ 与下降步 $(1,-m)$ 行走，各前缀高度均非负，终止于高度 $l$。记 $N_(m,h)(t)$ 为高度不超过 $h$、含 $t$ 个下降步的闭路之数。]

高度有界的闭路由特征多项式控制。令
$ P_(m,n)(X) = sum_(i=0)^(floor(n/(m+1))) (-1)^i binom(n - m i, i) X^i $
并令 $R_h(X) = sum_(t>=0) N_(m,h)(t) X^t$，则首回分解给出 $P_(m,h+1)(X) R_h(X) = P_(m,h)(X)$。当 $m <= h$ 时，$P_(m,h+1)$ 的最小正实根 $r_h$ 给出增长底数 $beta_(m,h) = r_h^(-1)$，它落在 $[1, (m+1)(1+1/m)^m)$ 内，且 $N_(m,h)(t) <= c beta_(m,h)^t$。若进一步限制每段连续下降步的长度不超过 $d$，则由 Lagrange–Bürmann 鞍点法得到的增长底数严格小于 $(m+1)(1+1/m)^m$。

#theorem[Flajolet 的 J 分式定理][设 $R$ 为交换环，$gamma, lambda : bb(N) -> R$。加权 Motzkin 游程的生成级数等于形式 Jacobi 连分式
$ sum_(n>=0) M_n(0,0) X^n = frac(1, 1 - gamma_0 X - frac(lambda_1 X^2, 1 - gamma_1 X - frac(lambda_2 X^2, dots))) . $
]

#proof[首回分解给出 $cal(M)(X) = 1 + gamma_0 X cal(M)(X) + lambda_1 X^2 cal(M)^(1)(X) cal(M)(X)$，其中 $cal(M)^(1)$ 是权序列平移一位所得的级数；这与 J 分式的移位方程一致，由尾序列的唯一性即得。]

同一分解对 Dyck 路给出 S 分式，对 $0$-Schröder 路给出 T 分式；奇数位线性系数消失时 T 分式收缩为 J 分式，水平权全为零时 J 分式的奇数次系数消失。

#theorem[Flajolet–Viennot 矩定理][设 $(P_n)_(n>=0)$ 为交换环 $R$ 上的首一多项式序列，满足三项递推 $P_(n+2) = (X - b_(n+1)) P_(n+1) - lambda_(n+1) P_n$；设 $L$ 为 $R[X]$ 上的线性泛函，且 $L(P_n) = delta_(n,0)$。则
$ L(X^p P_j^2) = (product_(i=1)^j lambda_i) M_p(j,j) . $
]

#proof[对 $j$ 作归纳：三项递推把 $X P_j$ 展开为 $P_(j+1)$、$P_j$ 与 $P_(j-1)$ 的组合，代入 $L(X^p P_j^2)$ 后恰得到以 $b_j$ 为水平权、$lambda_j$ 为下降权的路径和。]

非对角形式由反转对称性给出，即 $(product_(i=1)^j lambda_i) M_p(l,j) = (product_(i=1)^l lambda_i) M_p(j,l)$。

#theorem[Raney 循环引理][设整数 $s_0, dots, s_(m-1)$ 的总和为 $1$。则存在唯一的循环移位，使其所有非空前缀和严格为正。更一般地，若每个 $s_i <= 1$ 且总和为 $r > 0$，则恰有 $r$ 个循环移位具有这一性质。]

#proof[把序列周期延拓，前缀和达到最小值的时刻给出所需的移位；总和为 $1$ 时最小值唯一，故移位唯一。一般情形用最后通过高度 $ell$ 的时刻作同样的论证，得到 $ell$ 与移位的双射。]

因此循环移位不变的有限集合中，权为 $1$ 的每个轨道恰含一个正前缀和元素，轨道数为元素数除以 $m$。

#theorem[André 反射原理][设 $c <= 0$ 且 $c <= b$。长度为 $a$、净高度为 $b$ 且曾到达高度不超过 $c$ 的步路，与长度为 $a$、净高度为 $2c - b$ 的步路一一对应。因此严格留在直线 $y = c$ 上方的步路数为二者之差。]

#proof[把路径在首次到达高度 $c$ 之后的步反向即得双射。]

长度 $a$、净高度 $b$ 的步路共有 $binom(a, (a-b)/2)$ 条。用于矩形格路时，此原理给出选票公式：从 $(0,0)$ 到 $(p,q)$ 且不越过对角线的东—北格路数为 $binom(p+q,q) - binom(p+q,q-1) = frac(p-q+1, p+1) binom(p+q,q)$，对角线上的情形即 Catalan 数。

#theorem[Chung–Feller 定理][对每个 $0 <= k <= n$，从 $(0,0)$ 到 $(n,n)$ 且恰有 $k$ 个缺陷的东—北格路数为 $C_n = frac(1, n+1) binom(2n, n)$。]

#proof[零缺陷的路径就是对角线下的 Dyck 路，由反射原理计数。把平衡步列在第一个正游程处分解为 $B U A D C$，Callan 的变换 $B U A D C mapsto C D B U A$ 使缺陷数减一，Chen 的变换 $B U A D C mapsto A D B U C$ 给出对偶版本，于是相邻缺陷数的切片等势。]

设 $a, b$ 为弱递增整数序列且 $b_i <= a_i$，并约定截断二项式系数在指标为负时取 $0$。则满足 $b_i <= y_i <= a_i$ 的弱递增整数元组的个数等于矩阵 $(binom(a_i - b_j + 1, j - i + 1))_(i,j)$ 的行列式，它同时计数被上下边界 $a, b$ 限制的东—北格路。

有理斜率的格路满足相应的循环引理。设 $a, b$ 互素，则从 $(0,0)$ 到 $(a,b)$ 且不越过直线 $b x = a y$ 的东—北格路数为 $frac(1, a+b) binom(a+b, a)$。Bizley 的公式把一般终点 $(g a, g b)$ 的计数写成对 $g$ 的分拆求和：令 $c_i = frac(1, i(a+b)) binom(i(a+b), i a)$，则次对角格路数等于 $sum_(mu tack.r g) product_i c_i^(m_i) / m_i!$，本原格路数等于 $(-1)^(g+1) sum_(mu tack.r g) (-1)^(g-l(mu)) c_mu$，其中 $m_i$ 与 $l(mu)$ 分别为部件 $i$ 的重数与部件总数；绕中点的半周反转把本原次对角格路变为缺陷数最大的格路。斜率为整数 $k$ 的情形给出 Fuss–Catalan 数 $frac(1, k n + 1) binom((k+1)n, n)$。

带标记有序树、装饰 Dyck 路与斜 Dyck 路之间有典范双射：树的顶点数等于半长加一，树高等于最大高度加一，第 $h$ 层的顶点数等于高度 $h-1$ 处的峰数，故半长 $n$ 的斜 Dyck 路与 $n+1$ 个顶点的带标记有序树一样多。四分之一平面的斜 Motzkin 路有五路首回分解：空路、$F gamma$、$U alpha D beta$、$U alpha L$ 与 $U alpha L F gamma$，限制到 Motzkin 路、斜 Dyck 路与 Dyck 路时退化为三路或两路分解，且模式高度在反转取补下不变。次对角 Delannoy 路在对角线上的计数是大 Schröder 数 $S_n$，满足 $(n+3) S_(n+2) = 3(2n+3) S_(n+1) - n S_n$；下三角 Pascal 矩阵 $P_n$ 满足 $P_n P_n^T = (binom(i+j, j))$，插入对角元 $2^i$ 得 Delannoy 数矩阵。Motzkin 数的渐近由 $1 - 2X - 3X^2 = (1-3X)(1+X)$ 与 Darboux 卷积传递给出：$M_n tilde.eq frac(3 sqrt(3), 2 sqrt(pi)) frac(3^n, n^(3/2))$，相邻比趋于 $3$。
