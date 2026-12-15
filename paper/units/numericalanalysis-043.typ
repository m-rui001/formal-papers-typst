== 结构化 Hermite 插值、Loewner 实现与加权低秩逼近

本节围绕因子化传递函数
$ H(s)=G(s)K(s)^(-1)F(s) $
讨论保结构约化、切向与 Hermite 插值，以及加权低秩逼近。

#definition[结构化约化与斜投影][
设 $G(s): bb(C)^(p times i)$、$K(s): bb(C)^(i times i)$、$F(s): bb(C)^(i times m)$ 在 $s$ 处取值，$V,W in bb(C)^(i times r)$。定义约化传递函数
$ hat(H)(s)=(G(s)V)(W^H K(s)V)^(-1)(W^H F(s)). $
在 $W^H K(s)V$ 可逆时，右、左频率斜投影为
$ P_r(s)=V(W^H K(s)V)^(-1)W^H K(s), quad P_l(s)=K(s)V(W^H K(s)V)^(-1)W^H, $
二者均为幂等映射，并给出误差分解
$ H(s)-hat(H)(s)=G(s)K(s)^(-1)(1-P_l(s))K(s)(1-P_r(s))K(s)^(-1)F(s). $
]

#theorem[结构化 Hermite 插值][
设 $G,K,F$ 在 $sigma$ 附近复解析，$K(sigma)$ 与 $W^H K(sigma)V$ 非奇异。若 $V$ 的列空间包含 $K(s)^(-1)F(s)$ 在 $sigma$ 处的 $k$ 阶右 Hermite 链，$W$ 的列空间包含对偶链的 $theta$ 阶左 Hermite 链，则 $H$ 与 $hat(H)$ 的相应切向 Hermite 数据在 $sigma$ 处一致到 $k+theta+1$ 阶；交换左右角色时所得双线性转置形式同样成立。
]
#proof[
关键是把误差写成斜投影的乘积。由 $1-P_l$ 与 $1-P_r$ 的幂等性，误差分解中的左右因子分别被 Hermite 子空间条件消去相应阶数；矩阵乘积的非交换 Leibniz 法则与逆矩阵的解析性再把消去阶数提升到 $k+theta+1$。当数据关于共轭成对时，取实部与虚部基相当于作用一个酉坐标变换，传递函数不变，故实化保持同一插值阶数。
]

在节点合并的 Loewner 情形，Hermite 切向 Loewner 实现由输入、输出、描述矩阵与状态矩阵构成，在节点处同时复现右切向值及 Hermite 导数；当节点互异且相应的 $sigma_j E-A$ 可逆时，其 Petrov–Galerkin 约化与原实现精确等价。对两组互异节点，置
$ L_(j i)=frac(overline(v_j)^T r_i-overline(l_j)^T w_i, mu_j-kappa_i), $
则 $L$ 与移位矩阵 $L_s$ 满足 Sylvester 位移方程和单位向量铅笔恒等式，并在 $kappa_i$ 处给出右切向插值；若截断基保持相关列空间，则 SVD 截断后插值仍成立，双侧情形同理。酉块
$ J_2=frac(1,sqrt(2))mat(delim: "(", 1, -i; 1, i) $
满足 $J_2^H J_2=I_2$，用它作块对角坐标变换可把共轭成对的复实现实化而不改变传递函数。

对二阶系统，给定 $A,B$ 与 $v_0$，令
$ v_0, quad v_1=A v_0, quad v_(j+2)=A v_(j+1)+B v_j, $
并定义 $r$ 阶二阶 Krylov 子空间 $cal(S)_r(A,B;v_0)=op("span")\{v_j:j<r\}$；它随 $r$ 单调，且在 $B=0$ 时退化为经典 Krylov 子空间。对二次铅笔
$ cal(P)(s)=s^2M+s C+K, quad H(s)=g^T cal(P)(s)^(-1)f, $
在非奇异移位 $s_0$ 处有矩公式 $H^((j))(s_0)=j!,g^T v_j$，其中 $v_j$ 由移位后的二次铅笔系数生成。若 $V$ 的列空间包含相应右 Krylov 链，且对偶左条件成立，则约化传递函数保持相应阶矩；截断铅笔的系数导数在给定阶数前一致时，预解式的迭代导数亦一致。

标量重心有理函数可由 $(n+1) times (n+1)$ 双对角铅笔 $D(t,w)+s E_n$ 表示，其行列式满足
$ op("det")(D(t,w)+s E_n)=(-1)^n p_"den"(t,w;s), $
故非奇异点由分母零点刻画；在支持节点外以及注入节点处的非奇异点，铅笔二次型等于重心值。取非奇异移位 $D_0=D(t,w)+s_0E_n$ 后，有分解 $D(t,w)+s E_n=D_0(I-(s-s_0)tilde(D))$，其中 $tilde(D)=-D_0^(-1)E_n$，于是 Taylor–Neumann 系数给出 $l$ 阶导数为 $l!,a(f,w)^T tilde(D)^l tilde(b)$，并与 $3 times 3$ 边界箭头铅笔具有相同奇点集。

现在转向加权几何。设 $M_x,M_y$ 为对称半正定矩阵，定义
$ lr(chevron.l Z,W chevron.r)_(M_x,M_y)=sum_(i=1)^m sum_(j=1)^n (M_x Z M_y)_(i j)W_(i j), quad norm(Z)_(M_x,M_y)^2=lr(chevron.l Z,Z chevron.r)_(M_x,M_y). $
当 $M_x,M_y$ 正定时该内积非退化。若 $A_x,A_y$ 半正定并令 $L_x=-M_x^(-1)A_x$、$L_y=-M_y^(-1)A_y$，则
$ lr(chevron.l L_x Z+Z L_y^T,Z chevron.r)_(M_x,M_y)<=0, $
这正是加权反应扩散算子的耗散性。对 $U in bb(R)^(m times r)$、$S in bb(R)^(r times r)$、$V in bb(R)^(n times r)$，加权低秩切空间 $T_(U S V^T)cal(M)_r$ 由
$ delta Z=delta U S V^T+U delta S V^T+U S delta V^T, quad U^T M_x delta U=0, quad V^T M_y delta V=0 $
组成；其规范分解唯一，并可由互补加权投影拆成三块。满足 $U^T M_x U=I_r$、$V^T M_y V=I_r$ 的基称为加权正交基。

#theorem[加权低秩逼近的等价性与最优性][
设 $M_x,M_y$ 正定，$U,V$ 为加权正交基且 $S$ 可逆。加权动态低秩逼近的切空间投影刻画具有四重等价形式；在对角正权重情形，它进一步与广义 QR 及广义 SVD 的最优低秩刻画等价。更具体地，对 $W in bb(R)^(m times n)$，先对
$ upright("diag")(sqrt(d_x)),W,upright("diag")(sqrt(d_y)) $
作秩 $r$ 截断奇异值分解，再反变换得到 $Z_r$，则 $op("rank")(Z_r)<=r$，且 $Z_r$ 在所有此种矩阵中极小化 $norm(W-Z)_(M_x,M_y)$。
]
#proof[
平方根权重把加权 Frobenius 范数化为标准 Frobenius 范数，故标准 Eckart–Young 定理立即给出截断奇异值的最优性；反变换只改变坐标并保持秩与加权正交性。另一方面，切空间的正交分解使把向量场投影到切空间与极小化加权残差给出同一规范更新，从而得到四重等价。
]
