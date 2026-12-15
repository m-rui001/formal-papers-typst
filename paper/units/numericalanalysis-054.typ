== 散乱数据逼近中的径向核与局部再生

设 $E$ 为实内积空间。由轮廓 $phi$ 生成的径向核写作 $K(x,z)=phi(epsilon norm(x-z))$；以下范数均指相应再生核空间中的范数。

#definition[严格正定核与幂函数][
若对称核 $K:Omega times Omega -> bb(R)$ 对任意有限互异节点 $x_1, dots, x_n in Omega$ 所成的矩阵 $lr((K(x_i,x_j)))$ 都正定，则称 $K$ 严格正定，其再生核希尔伯特空间记为 $cal(H)$。给定有限节点集 $X={x_i}$，令 $K_X=lr((K(x_i,x_j)))$、$k_X(z)=lr((K(z,x_i)))_i$，并定义幂函数
$ P_X(z)^2 = K(z,z) - k_X(z)^T K_X^(-1) k_X(z). $
]

#theorem[径向轮廓的拉普拉斯][
设 $E$ 为 $d$ 维实内积空间，$phi$ 在非负半轴上二次连续可微且 $phi'_+(0)=0$。则 $x -> phi(norm(x))$ 在 $E$ 上二次连续可微，并且
$ Delta (y -> phi(norm(y)))(x) = phi''(norm(x)) + frac(d-1, norm(x)) phi'(norm(x)), quad x != 0, $
$ Delta (y -> phi(norm(y)))(0) = d phi''_+(0). $
对 $P -> phi(epsilon norm(P-A))$，右端整体乘以 $epsilon^2$。若 $phi''(r)+phi'(r)/r -> L$（$r -> 0^+$），中心值也可写成 $epsilon^2 d L/2$。当 $phi$ 在正半轴上实解析时，该轮廓及其拉普拉斯在 $A$ 外实解析；若 $phi(r) -> 0$，则相应径向函数在无穷远趋于零，而拉普拉斯在 $phi''+phi'/r -> 0$ 时同样衰减。
]

#proof[
在 $x != 0$ 处把二阶导数分成径向一项与垂直于 $x$ 的 $d-1$ 个切向项，即得第一式。原点处连续性要求 $phi'_+(0)=0$；又 $frac(phi'(r),r) -> phi''_+(0)$，故各方向二阶导数均为 $phi''_+(0)$，得到第二式。伸缩因子在二阶导数中产生 $epsilon^2$，解析性与衰减性由复合函数法则和径向公式直接得到。
]

紧支撑径向窗给出另一类基本模型。对 $(1-norm(u)^2)_+^(2m)$，一维算子 $cal(L)_d(P)=2d P'+4X P''$ 将因子 $(1-X)^(p+2)$ 降为 $(1-X)^p$；迭代 $2m$ 次后得到非零常数，故单位球积分有 $Gamma$ 表达，傅里叶余弦变换随频率衰减，分离点集上的逆幂和受控。

#theorem[尺度混合与常用径向核][
若对称核具有表示
$ K(x,z)=alpha integral_0^infinity w(t) e^(-s(t) norm(x-z)^2) dif t, $
其中 $alpha>0$、$w(t)>0$、$s(t)>0$，则它严格正定。于是高斯核、Matérn 核（$nu>0$）以及广义逆多二次核 $(c^2+norm(x-z)^2)^(lambda/2)$（$lambda<0$）在任意实内积空间上严格正定。相应轮廓在正半轴上实解析；Matérn 轮廓在 $nu>1$ 时全局二次连续可微并在无穷远衰减。Matérn 二次核的特征映射与核截面还是全局 $c$-Lipschitz 的，因而其再生空间函数满足
$ abs(f(x)-f(y)) <= c norm(f) norm(x-y). $
]

此外，对 $bb(R)^D$ 中两两 $delta$-分离的有限节点与 $beta>0$，高斯 Gram 矩阵严格正定，其最小特征值有仅依赖维数的显式正下界；该结论在节点重合或 $beta<=0$ 时失效。

#theorem[核插值与交叉验证][
设 $K$ 严格正定，$X={x_i}$ 有限互异。则 $K_X$ 正定，且对 $y in bb(R)^n$，函数
$ s_(X,y)(z)=sum_i c_i K(z,x_i), quad c=K_X^(-1)y, $
是唯一满足节点插值的极小范数解；当 $y_i=f(x_i)$ 时，它是 $f$ 到节点张成空间的正交投影。其平方范数为 $y^T K_X^(-1)y$，余项平方范数为 $norm(f)_(cal(H))^2-y^T K_X^(-1)y$。留一残差满足 Rippa 恒等式
$ e_i=frac(c_i,(K_X^(-1))_(i i))=c_i P_(X without {x_i})(x_i)^2. $
Fekete 节点还给出 $abs(ell_j(z))<=1$ 及 Lebesgue 函数不超过节点数。
]

#proof[
将 $K_X$ 按最后一个节点分块，Schur 补说明 $(K_X^{-1})_{i i}$ 的倒数是删点系统的幂函数值，而 $c_i(K_X^{-1})_{i i}^{-1}$ 正是删点插值在 $x_i$ 的误差，故得 Rippa 恒等式。其余等式来自正交投影的勾股定理；Fekete 界由行列式比与最大行列式假设得到。
]

#theorem[填充距离与幂函数误差界][
设 $Psi subset bb(R)^d$ 紧凸且内点非空，$kappa$ 为 $Psi times Psi$ 上的 $C^m$ 核（$m>=1$），并记节点集的填充距离为 $h=sup_(y in Psi) inf_i norm(y-x_i)$。存在仅依赖 $d,m,Psi$ 与核导数上界的 $h_0,C>0$，使得当 $h<=h_0$ 且 $y in Psi$ 时，
$ P_X(y) <= C h^(m/2), quad abs(f(y)-s_(X,y)(y)) <= C h^(m/2) norm(f)_(cal(H)). $
若 $kappa$ 为 $C^(2 gamma)$ 类，则相应指数提高为 $h^gamma$。
]

#proof[
插值误差泛函的范数正是幂函数，故只需估计 $P_X$。在凸域上对核作带积分余项的泰勒展开，结合填充距离与局部多项式界，得 $P_X(y)<=C h^(m/2)$；偶阶情形把 $m$ 换为 $2 gamma$。再用柯西–施瓦茨不等式作用于误差泛函即得函数误差界。
]

#theorem[局部多项式再生][
设 $Omega subset bb(R)^d$ 为满足内锥条件的有界区域，内锥半径为 $R$、半角为 $theta$，再生次数为 $n$。存在仅依赖 $d,n,R,theta$ 的 $h_0,C>0$，使得当节点集在 $Omega$ 中的填充距离 $h<=h_0$ 时，每个 $z in Omega$ 都有一组支集位于 $norm(x_j-z)<=C h$ 内的权 $u_j(z)$，满足
$ sum_j u_j(z) p(x_j)=p(z), quad p in cal(P)_n, quad sum_j abs(u_j(z))<=C. $
在轴上超立方体情形，若点集与每个边长 $2/q$ 的均匀子立方体相交且 $q>=gamma_d(n+1)$，则多项式上确界由节点值控制，其中
$ gamma_0=0, quad gamma_(d+1)=2(d+1)(1+gamma_d). $
这给出箱填充距离阈值下的子立方体占有与局部再生。
]

#proof[
先在内锥参照锥上由 Chebyshev 极值增长界和三角 Bernstein 不等式得到有限维多项式范数的等价估计，再经平移、旋转、缩放与仿射重叠构造局部再生权；最后用单位分解把局部权拼成区域上的整体再生。
]
