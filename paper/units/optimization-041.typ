== 块坐标极小化与 Bregman 镜像方法

#definition[约束交替极小化][
设 $L:E_1 times E_2 -> bb(R)$，$X subset.eq E_1$、$Y subset.eq E_2$ 为非空约束集。给定 $x_0 in X$、$y_0 in Y$，若对每个 $n >= 0$ 都有
$ L(x_(n+1), y_n) = min_(x in X) L(x, y_n), quad L(x_(n+1), y_(n+1)) = min_(y in Y) L(x_(n+1), y). $
则称 $(x_n,y_n)$ 为约束两块交替极小化序列；当 $X=E_1$、$Y=E_2$ 时即经典交替极小化。按坐标依次更新的 $K$ 块版本称为循环非线性 Gauss--Seidel 序列。若各步只要求目标不增并最终按上述方式逐坐标更新，则称最终单调交替凸搜索序列；若一点对每个坐标分别取极小，则称它为部分最优。
]

#theorem[块坐标极小化的聚点定理][
设目标联合连续、下水平集紧且各坐标极小元唯一。则任意交替极小化序列有收敛子列，且每个聚点 $bar(p)$ 对两个坐标分别取全局极小。对闭约束集上的两块或 $K$ 块循环 Gauss--Seidel 序列，每次扫描使目标不增；可行集紧且目标连续时必有聚点，在适当唯一性条件下，聚点对各块取全局极小。若约束集闭凸且目标在聚点可微，则
$ D L(bar(p))(p - bar(p)) >= 0, quad forall p in X times Y; $
无约束时化为 $nabla L(bar(p)) = 0$。对于最终单调交替凸搜索，紧性与连续性保证每个聚点处的目标值等于迭代值的极限；若各聚点处的部分极小元唯一，则相邻步差趋于零并保持部分最优性。双凸且可微时，内点部分最优与驻点等价；在相应唯一性和可微性假设下，即使不假设双凸性，内点聚点仍为驻点。
]

#definition[Bregman 强凸与次梯度散度][
设 $X$ 为 Banach 空间，$R:X -> bb(R) union \{+infinity\}$ 不取 $-infinity$。若 $R$ 在有效域上满足
$ R(t x + (1 - t) y) + mu t (1 - t) norm(x-y)^2 <= t R(x) + (1 - t) R(y), $
其中 $x,y in op("dom") R$、$0 <= t <= 1$，则称 $R$ 为 $mu$-强凸。其共轭与次梯度 Bregman 散度定义为
$ R^*(xi) = sup_(x in X) (xi(x) - R(x)), quad D_R^xi (y, x) = R(y) - R(x) - xi(y-x), $
后者用于 $xi in partial R(x)$；当 $xi = nabla R(x)$ 时记作 $D_R(y,x)$。
]

#theorem[Banach 强凸对偶与共轭正则性][
设 $R$ 为适当下半连续的 $mu$-强凸泛函，$mu > 0$。则 $R$ 在任何与有效域相交的闭凸集上有唯一极小元；对每个 $xi in X^*$，倾斜泛函 $x |-> R(x) - xi(x)$ 有唯一极小元 $x_xi$，且 $xi in partial R(x_xi)$、$R^*(xi) = xi(x_xi) - R(x_xi)$。映射 $xi |-> x_xi$ 满足
$ norm(x_(xi_1) - x_(xi_2)) <= frac(1, 2 mu) norm(xi_1 - xi_2)_(X^*), $
并且 $R^*$ 在 $X^*$ 上处处 Fréchet 可微，$D R^*(xi) h = h(x_xi)$，同时有二次夹逼
$ 0 <= R^*(xi+h) - R^*(xi) - h(x_xi) <= frac(norm(h)_(X^*)^2, 2 mu). $
]

在有限维空间中，超强制的 Legendre 核之共轭仍为全局 $C^1$ 的 Legendre 函数；其梯度在有效域内部给出互逆的镜像映射，并使右 Bregman 下水平集紧。相应 Bregman 近端映射存在唯一且随参数连续。若以 $p>1$ 的幂次增长刻画 $p$-凸势，则分段 $p$-凸性与次梯度 Bregman $p$-增长定量等价；在完备 Hilbert 空间上，共轭处处有限，其梯度为 $1/(p-1)$-Hölder 连续。

#definition[相对光滑与对称散度][
设 $E$ 为实 Hilbert 空间，$f$ 与 $omega$ 是集合 $C subset.eq E$ 上可微的实值势函数。若对 $x,y in C$ 有
$ f(x) <= f(y) + lr(chevron.l nabla f(y), x-y chevron.r) + L D_omega(x,y), $
则称 $f$ 关于 $omega$ 为 $L$-相对光滑；当 $C$ 凸且两者处处可微时，这等价于 $L omega - f$ 在 $C$ 上凸。类似地，以 $mu D_omega(x,y) <= D_f(x,y)$ 定义相对强凸。两类估计经共轭给出对偶 Bregman 光滑不等式和镜像步的增益界。此外，对称系数 $inf D_omega(x,y) / D_omega(y,x)$ 在 Legendre 共轭下不变；Bregman 方差分解表明，当势函数凸时经验均值最小化平均 Bregman 散度。对 $C^2$ 势函数，Hessian 的一致上下界还给出 Bregman 二次夹逼与局部梯度 Lipschitz 性。
]

#proposition[满行秩仿射投影][
设 $G in bb(R)^(kappa times iota)$ 且 $G^T$ 单射，$eta in bb(R)^kappa$。则
$ P_(G,eta)(y) = y - G^T lr(G G^T)^(-1) (G y - eta) $
是仿射子空间 $lr(\{ z | G z = eta \})$ 上的正交投影：它满足 $G P=eta$、幂等性与勾股恒等式，并且非扩张；其 Fréchet 导数恒为 $I - G^T lr(G G^T)^(-1) G$。它也是使 $1/2 norm(y - z)^2$ 极小的唯一可行点，并唯一对应于 KKT 条件
$ y^* - y + G^T nu = 0, quad G y^* = eta. $
若线性约束写成 $A x=b$ 与 $C x+s=d$，则松弛增广块矩阵
$ mat(delim: "(", A, 0; C, I) $
的转置单射当且仅当 $A^T$ 单射，与 $C$ 是否降秩无关。故它把等式约束与松弛后的不等式约束统一为同一可微投影；当隐层激活可微时，多层感知机的欧氏实现关于参数与输入联合 Fréchet 可微。例如两行相同的相容方程使 $G^T$ 不单射，上述公式在原点处便不返回可行点，这说明满行秩假设不可省略。
]
