== 一阶邻近方法、分裂算法与混合模型

设 $H$ 为实 Hilbert 空间。取值于 $bb(R) union {infinity}$ 的函数称为真闭凸的，如果它不恒取 $infinity$、定义域非空且下半连续。

#definition[邻近算子与 Moreau 包络][
设 $f:H -> bb(R) union {infinity}$ 为真闭凸函数。对 $lambda > 0$，定义
$ "prox"_(lambda f)(x) = op("argmin")_z lr( f(z) + 1/(2 lambda) norm(z - x)^2 ), quad e_lambda f(x) = min_z lr( f(z) + 1/(2 lambda) norm(z - x)^2 ). $
前者称为 $f$ 的邻近算子，后者称为 Moreau 包络。
]

#theorem[邻近算子的基本性质][
对任意 $x in H$，上述极小化存在唯一全局极小元，且
$ p = "prox"_(lambda f)(x) quad <==> quad lambda^(-1) (x - p) in ∂ f(p). $
邻近算子为坚定非扩张的，从而为 $1$-Lipschitz 且 $1/2$-平均；其不动点恰为 $f$ 的全局极小点。Moreau 分解与包络恒等式为
$ x = "prox"_(lambda f)(x) + lambda dot "prox"_(lambda^(-1) f^*)(lambda^(-1) bullet x), $
$ e_lambda f(x) + e_(lambda^(-1)) f^*(lambda^(-1) bullet x) = norm(x)^2/(2 lambda). $
进一步，$e_lambda f$ 连续可微，梯度为 $lambda^(-1)(x - "prox"_(lambda f)x)$，且该梯度为 $lambda^(-1)$-Lipschitz。对 $ell_1$ 范数，邻近算子化为逐坐标软阈值；对闭凸集的示性函数，它化为最近点投影，包络等于到该集合距离平方除以 $2 lambda$。
]

流形上的一阶下降由度量决定。设 $f:M -> N$ 为光滑流形间的浸入，$F=bar(F) compose f$，并在 $M$ 上取拉回度量 $g_M=f^*g_N$。沿负 Riemann 梯度的单位约束最速下降方向为 $-\|upright{"grad"}_{g_M}F(x)\|^{-1}upright{"grad"}_{g_M}F(x)$，其共轭条件为 Riesz 对偶。若 $f$ 在 $x$ 处微分单射，则
$ d f_x lr( "grad"_(g_M) F(x) ) = P_("im" d f_x) lr( "grad"_(g_N) bar(F)(f(x)) ), $
其中 $P_("im" d f_x)$ 是到切像的正交投影；若 $d f_x$ 满射，则恢复环境负梯度。坐标情形下，雅可比 $J$ 与正定环境度量 $G_Y$ 给出拉回矩阵 $J^T G_Y J$；秩亏时取法方程
$ J^T G_Y J dot d x = -J^T g $
的最小范数解，其推前仍为相应 $G_Y$-正交投影。对 Hessian 的正则化 $H+epsilon I$，只要 $epsilon$ 大于负的最小特征值，所得矩阵即为正定。

设 $f,g$ 为真闭凸函数，步长 $t>0$。Douglas–Rachford 算子与 Davis–Yin 算子分别定义如下：
$ T_("DRS") z = z + "prox"_(t g)(2 "prox"_(t f) z - z) - "prox"_(t f) z, $
$ T_("DYS") z = z - "prox"_(t f) z + "prox"_(t g)(2 "prox"_(t f) z - z - t "grad" h("prox"_(t f) z)). $
对线性算子 $K$，分别以 $M(x,y)=(tau^(-1) x - K^† y, -K x + sigma^(-1)y)$ 及相应预解式定义 Condat–Vũ 型原始–对偶迭代。

#theorem[分裂算子的平均性与收敛性][
若 $f,g$ 真闭凸，则 $T_("DRS")$ 坚定非扩张且为 $1/2$-平均；其不动点 $z$ 的影子点 $p="prox"_(t f)z$ 全局极小化 $f+g$。若 $h$ 为凸函数且其梯度 $L$-Lipschitz、$0<t<2/L$，则 $T_("DYS")$ 为 $2/(4-t L)$-平均，且其不动点的影子点全局极小化 $f+g+h$。对 Condat–Vũ 迭代，在 $L/2<s:=sigma^(-1)-tau\|K\|^2$ 时，其关于度量 $M$ 为 $2s/(4s-L)$-平均，并满足向任意不动点的单步 Fejér 下降与 $O((k+1)^(-1/2))$ 残差衰减；有限维下任一有不动点的轨道强收敛到鞍点。带可和扰动的 Krasnoselskii–Mann 迭代在 Hilbert 空间中弱收敛，在有限维空间中强收敛，误差可和的假设不可任意减弱。
]

对两分块问题 $min f(x)+g(y)$，约束为 $A x+B y=c$，其增广拉格朗日量为
$ cal(L)_beta (x,y;z) = f(x)+g(y) - lr(chevron.l z, A x+B y-c chevron.r) + beta/2 norm(A x+B y-c)^2. $
半邻近算法在 $x$、$y$ 子问题中分别加二次项 $1/2 lr(chevron.l x-x^-, S(x-x^-) chevron.r)$、$1/2 lr(chevron.l y-y^-, T(y-y^-) chevron.r)$，再以 $z^+ = z-tau beta(A x^+ + B y^+ - c)$ 更新乘子。

#theorem[半邻近 ADMM 的全局收敛][
KKT 条件为 $A x^*+B y^*=c$、$A^† z^* in ∂ f(x^*)$、$B^† z^* in ∂ g(y^*)$。在适当闭凸性下，一步算法的不动点恰为 KKT 三元组。若 $S,T$ 半正定、$0<tau<(1+sqrt(5))/2$ 且存在 KKT 点，则相应 Lyapunov 能量沿迭代单调下降，相邻增量与原始残差趋零，迭代全局收敛到 KKT 点。此界是尖锐的：$tau$ 超过黄金分割比，或 $S$ 失去半正定性而仅保持 $S+beta A^† A$ 正定，均可能出现不收敛。
]

对凸 $M$-Lipschitz 函数 $F$ 的邻近束法，使用凸模型 $F_k <= F$、近端步
$ z_(k+1) in op("argmin")_v lr( F_k(v) + 1/(2t) norm(v-y_k)^2 ) $
以及充分下降条件；近似次微分和规则和复合线性化模型的单预解式归约给出所需变分工具。

#theorem[邻近束法的全局复杂度][
若凸 $M$-Lipschitz 函数 $F$ 在非空集合 $C$ 上达到最小值 $F^*$，且 $D$ 控制初始中心到 $C$ 的距离，则任意一般邻近束序列满足 $F(y_k) "downarrow" F^*$；对任意 $epsilon>0$，存在 $k=O(M^2 D^4/(beta(1-beta)t epsilon^3))$ 使 $F(y_k)-F^* <= epsilon$。对小容差 $t epsilon <= D^2$，可得显式的 $O(epsilon^(-3))$ 非渐近界；固定问题参数时，这给出统一的 $C epsilon^(-3)$ 型上界。
]

最后考虑有限类型 $iota$ 上的概率单纯形与加权混合似然
$ L(p)=sum_i w_i log lr( sum_j K_(i j) p_j ). $
在有效正响应区域上 $L$ 为凹函数。定义坐标乘子
$ psi_j(p)=lr( sum_i w_i )^(-1) sum_i w_i frac(K_(i j), sum_k K_(i k) p_k). $
第一阶 KKT 条件为 $psi_j(p)<=1$ 且 $p_j>0 => psi_j(p)=1$；欧拉恒等式 $sum_j p_j psi_j(p)=1$ 表明该条件与单纯形变分不等式及全局极大性等价。

#theorem[混合似然的全局极大与乘法迭代][
似然的上水平集紧致，故 KKT 极大点存在；若线性响应 $p|->(sum_j K_(i j)p_j)_i$ 在零和子空间上按权 $w$ 单射，则极大点唯一。乘法更新 $p_j^+=p_j psi_j(p)$ 保持单纯形及有效正响应区域，并在非不动点严格增大 $L$；定量 Pinsker 步长估计给出其增量的平方下界，在加权单射下迭代从任意有效正初值全局收敛到唯一 KKT 点。纯乘法迭代可能困于边界零点，而交替使用逃离边界的投影上升步与乘法步，可从任意边界面全局收敛。极小例子显示这些阈值不能再改进：$tau=(1+sqrt(5))/2$ 处半邻近 ADMM 可失败，Condat–Vũ 的步长阈值及单纯形边界陷阱均实际出现。
]
