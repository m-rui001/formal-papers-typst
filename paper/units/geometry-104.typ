== 分层李代数、次黎曼距离与 Pansu 微分

本节从分层李代数出发，建立水平分布、Carnot–Carathéodory 距离以及 Carnot 群上的微分理论。

#definition[Carnot 分层][
设 $frak(g)$ 为域 $K$ 上的有限维李代数，$V subset frak(g)$。置 $L_1=V$，$L_(k+1)=[V,L_k]$，并记 $F_s=sum_(k<=s)L_k$。若 $V$ 生成的李子代数为 $frak(g)$，则称 $V$ 括号生成；若某个 $s$ 使 $F_s=frak(g)$，则称其步长至多 $s$。若子空间族 $(V_k)_(k>=0)$ 满足 $V_0=0$、$V_k=0$ 对充分大 $k$ 成立、$V_(k+1)=[V_1,V_k]$，且 $frak(g)$ 是各 $V_k$ 的直和，则称其为 Carnot 分层。其齐次维数为
$ Q=sum_k k op("dim") V_k. $
伸缩 $delta_r$ 在每个 $V_k$ 上为 $r^k$ 倍，是李代数自同构。
]

#theorem[代数判据与齐次维数刚性][
由 Jacobi 恒等式，$[L_i,L_j] subset L_(i+j)$，故括号生成等价于各 $L_k$ 之和为 $frak(g)$。具有步长至多 $s$ 的 Carnot 分层的李代数必幂零；当 $frak(g)$ 有限维时，
$ Q=sum_(k=1)^s k op("dim") V_k. $
又恒有 $Q>=op("dim") frak(g)$，等号成立当且仅当 $frak(g)$ 交换且 $V_1=frak(g)$，此时所有高次层为零；非交换情形不等式严格。标准三维 Heisenberg 李代数的分层为 $V_1$ 张成两个水平生成元、$V_2$ 张成中心元，其齐次维数为 $4$。
]

#definition[水平曲线、距离与法极值][
设 $M$ 为光滑流形，$D_x subset T_x M$ 为切子空间族。若曲线在可微点处的切向量属于相应的 $D_x$，则称其为水平曲线。连接 $x,y$ 的水平 $C^1$ 曲线长度之下确界记为 $d_"CC"(x,y)$；以速度平方的积分代替长度，得到次黎曼能量 $E_"SR"(x,y)$。若 $X_1,dots,X_k$ 为向量场，定义余度量、水平梯度与哈密顿量
$ beta(p)=sum_i p(X_i)X_i,quad nabla_H f=sum_i dif f(X_i)X_i,quad H(x,p)=frac(1,2)sum_i p(X_i(x))^2. $
若 $x$ 与 $p$ 满足一阶方程组
$ frac(d x, d t)=sum_i p(X_i(x))X_i(x),quad frac(d p, d t)=-H_x(x,p), $
则称相应轨道为法极值。
]

#theorem[可达性与接触非异常性][
若向量场族在每一点括号生成切空间，则在有限维实赋范空间上取光滑且全局 Lipschitz 的向量场，或在无边 Hausdorff 光滑流形上取光滑向量场，由有限个流段可达的点集既开又闭；流形连通时它等于全流形。有限维情形下任意两点可由有限流字连接，并可用单位区间上的常速控制实现转移。对任意水平曲线有
$ d_"CC"(x,y)^2<=E_"SR"(x,y). $
法极值上的哈密顿量守恒。若 $alpha$ 为接触形式，水平曲线在一点满足 $dif alpha(v,w)=0$ 对所有 $w in op("ker") alpha$ 成立，则该点切向量 $v=0$；故接触流形上不存在非平凡异常曲线。
]

标准三维 Heisenberg 群可在对称坐标 $(x,y,z)$ 下写成乘法
$ (x,y,z)(a,b,c)=(x+a,y+b,z+c+frac(x b-a y,2)), $
其水平分布由两个左不变水平向量场张成。

#theorem[Heisenberg 群的精确度量][
在标准三维 Heisenberg 群上，对任意 $z$，
$ d_"CC"(1,(0,0,z))=sqrt(4 pi abs(z)); $
更一般地，垂直对齐两点 $(x_0,y_0,z_1)$ 与 $(x_0,y_0,z_2)$ 的距离为 $sqrt(4 pi abs(z_2-z_1))$。极短曲线可显式取为水平圆弧螺线。若 $z_1!=z_2$，连接两点的中点与测地线段均有无限多个，且任一开球内都存在具有多个中点的两点对。该度量与 Korányi 规范 $((x^2+y^2)^2+16 z^2)^(1/4)$ 相互双侧控制，其 Assouad 维数为 $4$，故不能双 Lipschitz 嵌入 $bb(R)^d$（$d<=3$）。中心竖直轴在该度量下不可整流。
]

#definition[Carnot 群与 Pansu 微分][
称配有左不变次黎曼度量与齐次伸缩的连通分层幂零李群为 Carnot 群，记 $norm(x)=d(1,x)$。与所有正伸缩交换的连续群同态称为 Carnot 同态，其算子范数为闭单位球上像的最大齐次范数。映射 $f:G_1-> G_2$ 在 $x$ 处 Pansu 可微，是指存在 Carnot 同态 $L$ 使
$ frac(op("dist")(f(y), f(x)L(x^(-1)y)), op("dist")(y,x)) -> 0 quad (y->x). $
]

#theorem[Pansu–Rademacher 定理][
Carnot 同态连续当且仅当全局 Lipschitz。每个 Carnot 群的闭球紧致，Haar 测度满足
$ mu(B(x,r))=r^(op("dim")_H) mu(B(1,1)), $
故为倍增测度。任意 Lipschitz 映射 $f:G_1-> G_2$ 关于 Haar 测度几乎处处 Pansu 可微。对 Lipschitz 曲线，此结论即 Monti 的一维版本，其 Pansu 导数与第一层投影的通常导数一致；Euclidean 群情形恢复 Fréchet 可微性。水平微分方程的解在控制连续点处曲线 Pansu 可微，并在几乎处处成立。作为尖锐性对照，第一 Heisenberg 群中由 $t$ 给出的竖直曲线 $(0,0,t)$ 全局仅为 $frac(1,2)$-Hölder 连续，且处处并非 Pansu 可微。
]
