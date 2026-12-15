== 黎曼流形上的曲率对称性、度量提升与变分原理

#definition[度量楔算子与 Tachibana 张量][
设 $V$ 为交换环 $R$ 上的模，$g$ 为其上双线性型。对 $x,y in V$，定义
$ (x and_g y) z = g(y,z)x - g(x,z)y. $
它给出 $V$ 上的楔型自同态。若 $A$ 为 $V$ 的自同态，记 $cal(D)_A S$ 为 $A$ 对 $(0,2)$ 型张量 $S$ 的导出作用，$cal(D)_A T$ 为对 $(1,3)$ 型张量 $T$ 的导出作用，分别满足
$ cal(D)_A S(u,v) = -S(A u,v)-S(u,A v), $
$ cal(D)_A T(u,v,w) = A(T(u,v,w))-T(A u,v,w)-T(u,A v,w)-T(u,v,A w). $
置 $Q_(x,y)(g,S)(u,v)=cal(D)_(x and_g y)S(u,v)$ 及 $Q_(x,y)(g,T)(u,v,w)=cal(D)_(x and_g y)T(u,v,w)$，所得即 Tachibana 张量。当 $g$ 对称时，每个 $x and_g y$ 关于 $g$ 斜伴随，且 $Q_(x,y)(g,g)$ 恒为零。
]

设 $(M,g)$ 为 $n$ 维黎曼流形，$R$ 与 $"Ric"$ 分别为曲率张量与 Ricci 张量。

#definition[曲率半对称与 Deszcz 伪对称][
称 $R$ 在点 $x$ 曲率半对称，若对所有 $u,v in T_x M$ 有 $cal(D)_(R(u,v))R=0$。置
$ P(u,v,w)=R(u,v,w)-frac(1,n-1)(lr("Ric"(v,w)u-"Ric"(u,w)v)), $
称为 Weyl 射影曲率张量；乘以 $n-1$ 可消去除法，$P=0$ 即射影平坦。若存在 $L$ 使
$ cal(D)_(R(x,y))R=L Q_(x,y)(g,R), $
则称 $R$ 关于 $g$ 为 Deszcz 伪对称，因子为 $L$。以 $"Ric"$ 或 $P$ 代替末端 $R$，分别得到 Ricci 伪对称与射影伪对称；全局情形允许 $L$ 为函数，并只需在相应张量非零处成立。
]

#theorem[伪对称的收缩与平行曲率][
若 $R$ 关于 $g$ 和 $L$ 伪对称，则其 Ricci 收缩 $"Ric"(u,v)=op("tr")(w mapsto R(w,u,v))$ 也关于同一 $L$ 伪对称；若 $"Ric"$ 也以同一因子伪对称，则射影曲率 $P$ 亦然。另一方面，若曲率平行 $nabla R=0$，则必有 $cal(D)_(R(u,v))R=0$，此结论不需要度量或挠率假设。
]

#proof[
迹与导出作用可交换，故对 $R$ 的作用在收缩后化为对 $"Ric"$ 的同一作用，因子 $L$ 保持不变；射影情形逐项比较 $R$ 与 $"Ric"$ 的楔项即可。平行曲率时，曲率张量在一点为和乐代数不变张量，而每个 $R(u,v)$ 属于和乐代数，故其导出作用为零。
]

#definition[Sasaki 度量与水平—竖直分解][
设 $(M,g)$ 为有限维黎曼流形，$nabla$ 为仿射联络，$z=(x,v) in T M$。投影微分 $d pi_z$ 与联络连接子 $K_z$ 给出线性同构
$ T_z(T M) arrow.l.r.double T_x M times T_x M, $
将 $xi$ 映为 $(d pi_z xi, K_z xi)$。其逆由水平提升 $h_z$ 与竖直提升 $v_z$ 给出，满足 $d pi_z h_z(u)=u$、$K_z h_z(u)=0$、$d pi_z v_z(w)=0$、$K_z v_z(w)=w$。Sasaki 内积定义为
$ g^S_z(xi,eta)=g_x(d pi_z xi,d pi_z eta)+g_x(K_z xi,K_z eta). $
水平与竖直提升关于它正交，且二者均保持底流形的内积；当底流形为平坦内积空间时，$g^S$ 即乘积度量。
]

设 $gamma:[a,b] -> M$ 为测地线，$V$ 为沿 $gamma$ 且在端点为零的变分场。指标形式为
$ I(V,V)=integral_a^b (norm(D_t V)^2-chevron.l R(V,gamma')gamma',V chevron.r) dif t. $

#theorem[极小测地线的指标形式非负][
若 $gamma$ 是连接两端点的极小测地线，则对所有在端点为零的变分场 $V$ 有 $I(V,V) >= 0$。更一般地，沿极小测地线的固定端点 $C^2$ 变分，其能量二阶导数等于 $I(V,V)$。
]

#proof[
令 $V=partial_s F|_(s=0)$，对 $E(s)=frac(1,2) integral_a^b norm(partial_t F(s,t))^2 dif t$ 求两次导数并交换协变导数与积分，边界项因固定端点而消失，余项正是 $I(V,V)$。极小性表明 $s=0$ 是 $E$ 的局部极小点，故二阶导数非负，从而 $I(V,V) >= 0$。
]

这些结构在典型模型中给出精确计算：Schouten 张量经度量识别为自伴算子，其特征值定义 $sigma_k$ 曲率，在常曲率点等于 $binom(n,k)(frac(kappa,2))^k$；球面上齐次调和多项式的限制满足 $Delta_(S^n)Y=-ell(ell+n-1)Y$，而 Yamabe 能量恒等式把共形数量曲率与梯度平方积分联系起来。Stiefel 流形上的环境 Frobenius 度量使到 Grassmann 流形的商映射成为黎曼淹没，其单参数推广具有由矩阵指数给出的闭式测地线；适当反射作用的自由轨迹分支闭包构成严格基本域。最后，体积加倍与局部 Poincaré 不等式推出 Saloff-Coste 局部 Sobolev 不等式，而最小热核的质量守恒等价于弱 Omori–Yau 最大原理。
