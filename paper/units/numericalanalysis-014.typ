== 边界积分算子、格林恒等式与自适应边界元

#definition[边界层核与位势][
对 $Omega subset bb(R)^d$（$d=2,3$），二维拉普拉斯单层核与双层核为
$ G_2(x,y)=-frac(1, 2 pi) op("log") norm(x-y),quad K_2(x,y;nu)=frac(1,2pi) frac(lr(chevron.l x-y, nu chevron.r), norm(x-y)^2). $
三维相应核为 $G_3(x,y)=-frac(1,4 pi norm(x-y))$ 与 $K_3(x,y;nu_x)=frac(lr(chevron.l nu_x, x-y chevron.r), 4 pi norm(x-y)^3)$，伴随双层核取 $K'(x,y;nu_y)=K(y,x;nu_y)$。对曲线或曲面 $Gamma$，置
$ (V_Gamma f)(y)=integral_Gamma G(x,y) f(x) dif sigma(x),quad (K_Gamma f)(y)=integral_Gamma K(x,y;nu_x) f(x) dif sigma(x). $
修正亥姆霍兹核 $G_M(z)=frac(1,2pi) K_0(norm z)$ 满足 $Delta G_M=G_M$（$z!=0$）及分布恒等式 $(Delta-1)G_M=-delta_0$；三维亥姆霍兹核 $G_kappa(x,y)=frac(e^(-i kappa norm(x-y)), 4 pi norm(x-y))$ 在 $kappa->0$ 时以静态核为极限。
]

#theorem[格林第三恒等式][
设 $Gamma$ 为简单闭分段光滑平面曲线，围成 Jordan 区域 $D$，$phi in C^2(U)$ 于 $Gamma$ 的邻域 $U$。以 $D_nu$ 表示沿外法向的导数。对 $x in D$，
$ phi(x)=-integral_D G_2(x,z) Delta phi(z) dif z + integral_Gamma lr( G_2(x,xi) D_nu phi(xi) - phi(xi) D_(nu_xi) G_2(x,xi) ) dif s(xi). $
在两个嵌套闭曲线之间的环域上，同一公式对两条边界的外法向通量求和，其中内边界的法向指向孔洞。将 $G_2$ 换为 $G_M$ 并把 $Delta$ 换为 $Delta-1$，以及将核换为三维基本解时，相应恒等式仍成立。
]

#proof[
关键想法是格林第二公式与基本解的分布方程。先挖去以 $x$ 为中心的小圆盘，在剩余区域上积分，再令半径趋于零；奇性贡献给出 $-phi(x)$，其余项化为体积分和边界通量。环域只是把两个边界分支分别按外法向定向，故得到边界通量之和。修正亥姆霍兹核与三维核的情形改用相应基本解的奇性即可。
]

平直多边形片的二维 Hausdorff 面积测度等于参数平面上的 Lebesgue 测度，因而二维散度定理可拉回到多边形片。圆域上常数密度的单层位势及 $[-1,1]$ 裂缝上 Chebyshev 密度的精确位势与能量，也由上述核积分直接算出。

记 $H=H^{1/2}(Gamma)$，$H^-=H^{-1/2}(Gamma)$，$lr(chevron.l dot, dot chevron.r)$ 为 $H^- times H$ 的对偶配对。单层、双层、伴随双层和超奇异算子分别记为 $V:H^- -> H$，$K:H->H$，$K':H^- -> H^-$，$D:H->H^-$。由它们组成的斜对称与完整 Calderón 迹形式分别记为 $cal(C)_s$ 与 $cal(C)$。

#theorem[Calderón 迹恒等式与矫顽性][
若 $(lambda,w) in H^- times H$ 满足两条内部 Calderón 关系，则对任意 $(mu,v) in H^- times H$，
$ cal(C)((lambda,w),(mu,v))=lr(chevron.l w, mu chevron.r)+lr(chevron.l lambda, v chevron.r). $
当 $K'$ 为 $K$ 的对偶时，$cal(C)_s$ 的对角交叉项相消。若 $V$ 在 $H^-$ 上椭圆，且 $D$ 在零均值空间 $H_*=lr(\{ w in H | lr(chevron.l 1, w chevron.r)=0 \})$ 上椭圆，则 $cal(C)_s$ 在 $H^- times H_*$ 上满足由这两个椭圆性估计控制的矫顽性。
]

#proof[
把内部关系代入形式，利用 $K'$ 的对偶性，$K$ 与 $K'$ 的交叉项相消，仅余迹对偶项。矫顽估计分别使用 $V$ 与 $D$ 的椭圆性，并用乘积范数吸收低阶交叉项。
]

#definition[Dörfler 大块标记][
对有限指标集 $I$ 与局部指示子 $eta:I->bb(R)$，令 $E_2(S)=sum_(i in S) eta(i)^2$。给定 $theta>=0$，子集 $M$ 满足 Dörfler 标记若
$ theta E_2(I)<=E_2(M). $
极小基数标记是满足此条件且基数最小的子集。线性变体以 $E_1(S)=sum_(i in S) eta(i)$ 取代 $E_2$，混合变体以
$ theta sqrt(E_2(I))<=E_1(M) $
定义。
]

当 $eta>=0$ 时，标记关于集合包含向上单调、关于阈值向下单调，且 $theta<=1$ 时全集可行，故极小基数标记必存在；线性与混合变体在相应非负性条件下同样成立，且线性标记推出混合标记。缺少非负性时，这些单调性与可行性均可失效。

#theorem[离散 Helmholtz 分解与准 Helmholtz 投影][
设 $M=(V,E,F)$ 为闭可定向曲面网格，面边关联矩阵为 $Sigma$，边点关联矩阵为 $Lambda$，且 $Sigma^T Lambda=0$。边空间有正交分解
$ bb(R)^E=W^Sigma ⊕ W^H ⊕ W^Lambda,quad W^Sigma=op("im") Sigma,quad W^Lambda=op("im") Lambda,quad W^H=(W^Sigma ⊕ W^Lambda)^(perp). $
则 $op("dim") W^Sigma=|F|-1$，$op("dim") W^Lambda=|V|-1$，从而
$ op("dim") W^H+|F|+|V|=|E|+2. $
若网格三角剖分，则 $3|F|=2|E|$，上式化为 $|F|+4=2|V|+2 op("dim") W^H$。删除一列所得的约化矩阵 $Sigma_0,Lambda_0$ 均满列秩；取 $W^H$ 的基矩阵 $H$，则 $D=[Sigma_0 quad H quad Lambda_0]$ 可逆，并且准 Helmholtz 投影 $P^Sigma=Sigma(Sigma^T Sigma)^+ Sigma^T$ 满足
$ D^(-1) P^Sigma D=op("diag")(I_(|F|-1),0,0). $
]

#proof[
正交性由每个面的两条定向边在顶点处相消得到。双计数每条边属于两个面以及顶点关联边的重数，给出两个像空间的维数；约化矩阵满列秩保证这些像是直和，取正交补即得维数恒等式和欧拉关系。投影的块对角形式由约化矩阵的 Moore--Penrose 逆直接计算得到。
]

#proposition[低频块标度与预处理条件数][
设 $A(omega)$ 为 $3 times 3$ 块复矩阵族，第 $(i,j)$ 块满足 $norm(A_(i j)(omega))_2=O(omega^(p_(i j)))$（$omega->0^+$）。则两指数矩阵 $p,q$ 的块乘法对应热带极小—加乘积
$ r_(i j)=op("min")_(k=0,1,2)(p_(i k)+q_(k j)), $
加法取下确界；左乘 $op("diag")(s_0 I,s_1 I,s_2 I)$ 且 $s_i=O(omega^(a_i))$ 时，第 $i$ 行指数平移 $a_i$。若 $A(omega)->A_0$ 且 $A_0$ 可逆，则 $A(omega)$ 最终可逆，且其欧氏条件数收敛于 $A_0$ 的条件数。对非平凡 Hermitian 幂等投影 $P$，缩放 $alpha P+(1-P)$ 的条件数为 $op("max")(abs(alpha),abs(alpha)^(-1))$；取 $alpha=i omega$ 时条件数按 $omega^(-1)$ 增长。上述律对块向量及 $2 times 2$ 块矩阵同样成立。
]

三维亥姆霍兹核的静态提取余项 $G_r$ 的梯度满足与距离无关的一致界 $norm(nabla G_r^kappa)_2<=kappa^2/(8 pi)$，这是低频块标度的来源之一；同一提取法也给出时谐麦克斯韦横向平面波的低频线性标度。
