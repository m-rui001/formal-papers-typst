== 矩阵结构、谱理论与广义逆

复 Pauli 矩阵
$ sigma^x = mat(delim: "(", 0, 1; 1, 0), quad sigma^y = mat(delim: "(", 0, -i; i, 0), quad sigma^z = mat(delim: "(", 1, 0; 0, -1) $
构成无迹二阶复矩阵空间的一组基。对 $d in bb(C)^3$，令
$ sigma(d) = d_0 sigma^x + d_1 sigma^y + d_2 sigma^z $，
则
$ sigma(d)^2 = (d_0^2+d_1^2+d_2^2) I_2, quad op("det") sigma(d) = -(d_0^2+d_1^2+d_2^2) $。
关于副对角线对称的矩阵称为 persymmetric 矩阵；其负反对称变体在无 $2$-挠时必在副对角线上取零。若可逆矩阵 $eta$ 满足 $A^*eta=eta A$，则称 $A$ 关于 $eta$ 弱伪厄米；依次要求 $eta$ 厄米、正定，得到伪厄米与拟厄米矩阵。拟厄米矩阵的特征值在实数或复数域上均为实数，且无非平凡 Jordan 块。

行、列均有限支撑的矩阵构成含单位元的矩阵代数，有限支撑矩阵组成双边理想；有限指标情形即回到通常矩阵代数。Pascal 矩阵由带符号的对角共轭给出显式逆，Vandermonde 矩阵则分别以微分矩阵和广义上三角 Pascal 矩阵实现求导与节点的仿射变换。二次束
$ P(lambda) = lambda^2 L_2 + lambda L_1 + L_0 $
的第一伴随线性化为
$ cal(L)(lambda) = mat(delim: "(", lambda L_2+L_1, L_0; -I, lambda I) $。
无需假设 $L_2$ 可逆，其核向量恰为 $(lambda u,u)$，其中 $u$ 属于 $P(lambda)$ 的核，且两者行列式相同。任意域上的方阵相似于不可约多项式幂的伴随块直和；四阶矩阵的 Newton 迹不变量给出 Cayley–Hamilton 方程及幂约化。矩阵对的最小多项式控制 Krylov 轨道与 Hankel 矩阵的秩，而矩阵幂作用于向量的范数之 $t$ 次根具有不超过谱半径的极限。沿超滤子取归一化秩的零理想商，可得到矩阵超积，其可逆元可逐坐标提升。

对任意域 $K$ 及 $A in M_n(K)$，多项式束的次数给出
$ op("rank") A = op("sup") lr(\{ op("deg") op("det")(X A+B) | B in M_n(K) \}) $。
点—超平面关联矩阵 $H_(p,n)$ 的指标为 $bb(F)_p^n$，其 $(x,y)$ 元在 $sum_i x_i y_i=0$ 时为 $1$，否则为 $0$。

#theorem[点—超平面关联矩阵的秩][
若 $p$ 为素数且 $n>=1$，则
$ op("rank") H_(p,n) = binom(p+n-2, n-1)+1 $。
]

#theorem[Marcus 永久式优势][
若实矩阵 $A in M_n(bb(R))$ 半正定，则
$ op("per")(A) >= product_(i=1)^n A_(i i) $；
若 $A$ 正定，则 $op("per")(A)$ 为正。
]

永久式结论可由 Gram 分解及对称张量坐标的内积表示得到。设 $V$ 为实对称正定矩阵且 $b_i$ 均为正，则每个开象限中恰有一个 $y$ 满足
$ y_i (V y)_i = b_i $，
故全部解恰有 $2^n$ 个；这等价于用 $op("diag")(y)V o p("diag")(y)$ 将行和缩放为 $b$。若 $Delta_p(A)$ 表示前 $p$ 阶顺序主子式，定义
$ q_kappa(A) = product_(i=1)^m Delta_i(A)^(kappa_i-kappa_(i+1)), quad kappa_(m+1)=0 $。
正定矩阵的 $q_kappa(A)$ 为正，权具有可加性，常权 $(p,dots,p)$ 给出 $op("det")(A)^p$，并有相应的三角合同乘法公式。

#definition[Perron 数据][
设 $I$ 有限，$A$ 为以 $I$ 为指标的非负实矩阵。以正项为边定义有向图；正长度有向路给出可达，互达关系给出互通类。互通类 $J$ 上的主子矩阵记为 $A_J$，$A$ 的谱半径记为 $r(A)$。若 $J$ 为互通类且 $r(A_J)=r(A)$，则称 $J$ 为基本类。图强连通时称 $A$ 不可约；某个正整数次幂逐元严格为正时称 $A$ 本原。
]

#theorem[Perron–Frobenius 结构定理][
有限非负矩阵满足
$ r(A) = op("sup")_J r(A_J) $，
其中 $J$ 遍历全部互通类；若 $r(A)$ 为正，则存在基本类。若 $A$ 本原，则存在严格正的右、左特征向量 $v,w$，满足
$ A v=r(A)v, quad A^T w=r(A)w, quad w^T v=1 $。
令 $P=v w^T$，则存在 $rho in (0,1)$ 及正常数 $C$，使
$ norm_infinity((r(A)^(-1)A)^k-P) <= C rho^k $。
此外，若 $mu$ 是模等于 $r(A)$ 的复特征值，则存在 $N>=1$ 使 $(mu/r(A))^N=1$。
]

#proof[
对无出边的指标子集作块三角特征多项式分解，非零谱遂归结为互通类，再应用不可约情形的 Perron–Frobenius 定理。本原情形以秩一投影消去主特征值，并用 Gelfand 公式控制余项。周期谱的根单位性则由循环 Perron–Frobenius 理论得到。
]

由此得到严格 Collatz–Wielandt 界
$ op("min")_i (A x)_i/x_i <= r(A) <= op("max")_i (A x)_i/x_i $；
当各商不相等时两端均严格。 Perron 根的扰动导数为 $y^T B x/(y^T x)$，其中 $x,y$ 为正右、左 Perron 向量；实对称矩阵的 Perron 根等于其 $ell^2$ 算子范数。若非负矩阵 $B$ 的 Perron 根小于 $1$，则正部方程 $v=(y+B v)^+$ 有唯一解，且解关于 $y$ 单调并凸。严格正的双随机矩阵的幂指数收敛到均匀平均矩阵。

设 $A$ 为带对合有序域上的矩形矩阵，$A^+$ 为其 Moore–Penrose 逆，并置
$ P_R=A^+A, quad P_L=AA^+ $。

#theorem[Moore–Penrose 投影][
$P_R$ 与 $P_L$ 均为厄米幂等矩阵，且
$ op("range")P_R=op("range")A^*, quad op("ker")P_R=op("ker")A, quad op("range")P_L=op("range")A $，
以及
$ op("tr")P_R=op("tr")P_L=op("rank")A $。
满列秩时 $P_R=I$，满行秩时 $P_L=I$；在 Loewner 序下 $0<=P_L<=I$，且 $I-P_L$ 是与 $P_L$ 正交的半正定投影。
]

若竖直分块 $C_i$ 满足 $C_i C_j^*=0$ 对所有 $i!=j$ 成立，则其伪逆正是各 $C_i^+$ 的水平拼接，列分块有对偶结论。Greville 更新中，令 $d=T^+y$、$c=y-T d$，并取
$ b=cases((c^T c)^(-1)c & "若" c != 0, (1+d^T d)^(-1)(T^+)^T d & "若" c=0) $，
则把 $y$ 添为 $T$ 的末列后，伪逆为
$ mat(delim: "[", T^+-d b^T; b^T) $。
实伪逆及其互补投影均为 Borel 可测映射。

Fibonacci 矩阵 $mat(delim: "(", 1, 1; 1, 0)$ 是本原矩阵，其归一化幂指数收敛；置换矩阵 $mat(delim: "(", 0, 1; 1, 0)$ 不可约但非本原，其幂发生振荡。
