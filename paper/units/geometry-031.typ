== 曲线、曲面与曲率孤子

在实内积空间中，正则曲线的外在不变量首先由切向量与法向加速度给出；进入定向欧氏三维空间后，叉积又给出双法向与挠率，从而得到沿曲线移动的 Frenet 标架。

#definition[Frenet 标架][
设 $E$ 为实内积空间，$gamma$ 为 $C^3$ 正则曲线，$v=norm(gamma')$。令 $T=frac(gamma', v)$，法向加速度为
$ (gamma'')^perp = gamma'' - v^(-2) chevron.l gamma'', gamma' chevron.r gamma' , $
曲率 $kappa=v^(-2)norm((gamma'')^perp)$，主法向 $N=(gamma'')^perp/norm((gamma'')^perp)$。在定向欧氏三维空间中再令 $B=T times N$，挠率 $tau=-v^(-1)chevron.l B',N chevron.r$；当 $kappa>0$ 时，$(T,N,B)$ 是右手标准正交标架。
]

该标架满足任意速度的 Frenet–Serret 方程
$ T' = v kappa N, quad N' = v(-kappa T + tau B), quad B' = -v tau N , $
也等价于 $T',N',B'$ 均等于 $v(Omega times dot.op)$，其中 Darboux 向量为 $Omega=tau T+kappa B$。

#theorem[空间曲线基本定理][
设 $kappa,tau$ 是区间上的光滑函数且 $kappa>0$。给定初始点和右手标准正交标架，存在唯一单位速度 $C^3$ 空间曲线具有给定曲率与挠率；两条这样的曲线相差一个保向刚体运动。反之，两条单位速度曲线若曲率与挠率相同，则在相同区间上保向合同。
]

#proof[
关键想法是把 Frenet–Serret 方程视为标架的线性初值问题。系数矩阵斜对称，故解保持标准正交与正手性；由线性方程初值唯一性，对应标架重合，再积分切向量即得曲线。反向结论由同一比较论证得到。
]

这一框架下，Lancret 定理把广义螺旋刻画为挠率与曲率之比为常数；球面曲线由 Wong 的半径平方恒等式及相应微分方程刻画；矫正曲线满足位置向量与主法向正交，并具有切向坐标的线性特征。沿正则曲线还可用斜对称线性方程构造旋转极小的 Bishop 标架，其存在性与相差常正交变换的分类构成 Bishop 定理。

共形 Killing 场是上述等距对称的无穷小推广。设 $(M,g)$ 为黎曼流形，光滑向量场 $X$ 称为共形 Killing 场，若存在函数 $sigma$ 使 $cal(L)_X g=2 sigma g$，等价地
$ chevron.l nabla_u X,v chevron.r + chevron.l u,nabla_v X chevron.r = 2 sigma chevron.l u,v chevron.r . $
若 $sigma$ 为常数，称 $X$ 为齐性场；$sigma=0$ 即 Killing 场。正维流形上共形因子自动光滑且唯一，并由 $op("div") X=n sigma$ 给出；共形场对 Lie 括号封闭，两个齐性场的括号是 Killing 场。Yano 的共形 Lie–Ricci 公式、共形因子拉普拉斯恒等式与 Rellich–Pohozaev 恒等式给出相应的曲率恒等式，并在 Einstein 流形上导出 Obata 的 Hessian 方程。

#theorem[Bochner 消失定理][
设 $(M,g)$ 为紧致无边界黎曼流形。若 Killing 场 $X$ 满足 $op("Ric")(X,X)<=0$，则 $nabla X=0$；若 Ricci 曲率严格负，则 $X=0$。闭流形上的齐性场必为 Killing 场。
]

#proof[
对 Bochner 恒等式
$ frac(1,2) Delta norm(X)^2 = norm(nabla X)^2 - op("Ric")(X,X) $
积分。左端为散度积分，故为零；当 $op("Ric")(X,X)<=0$ 时右端两项均非负，只能同时为零，于是 $nabla X=0$。严格负时非零 $X$ 立即给出矛盾。齐性场则由 $op("div") X=n c$ 的积分得 $c=0$。
]

漂移拉普拉斯把上述计算推广到带势测度的情形。设 $f$ 为光滑势函数，定义
$ op("div")_f X = op("div") X - chevron.l nabla f,X chevron.r, quad Delta_f u = Delta u - chevron.l nabla f,nabla u chevron.r . $

#definition[漂移拉普拉斯与 Bakry–Émery 张量][
设 $f$ 为光滑势函数。相应的无穷维与 $m$ 维 Bakry–Émery Ricci 张量为
$ op("Ric")_f = op("Ric") + op("Hess") f, quad op("Ric")_f^m = op("Ric")_f - m^(-1) d f times d f . $
]

指数密度公式 $op("div")(e^{-f}X)=e^{-f}op("div")_f X$ 与加权散度定理给出加权 Green 恒等式，使 $Delta_f$ 在加权 $L^2$ 空间上对称；闭流形上 $Delta_f u=0$ 当且仅当 $u$ 为常数。Bakry–Émery 的 Bochner 公式把 $frac(1, 2)Delta_f norm(nabla u)^2$ 与 Hess 平方及 $op("Ric")_f(nabla u,nabla u)$ 联系起来，$m$ 情形出现由 $d f$ 产生的平方余项，从而给出曲率–维数迹不等式。

称满足 $op("Ric")_f=lambda g$ 的 $(M,g,f)$ 为梯度 Ricci 孤子；求迹得 $op("Scal")+Delta f=n lambda$，Hamilton 守恒律说明 $op("Scal")+norm(nabla f)^2-2 lambda f$ 为常数。

#theorem[紧致梯度 Ricci 孤子刚性][
设 $(M,g)$ 为紧致无边界黎曼流形，$(g,f)$ 为参数 $lambda<=0$ 的梯度 Ricci 孤子。则 $nabla f=0$，$f$ 为常数，且 $g$ 是 Einstein 度量。
]

证明要点是把 Hamilton 守恒律与势加权 Bochner 恒等式结合，对 $norm(nabla f)^2$ 的散度积分；$lambda<=0$ 迫使 $nabla f=0$，代回即得 $op("Hess") f=0$ 与 $op("Ric")=lambda g$。欧氏空间上的高斯势给出非紧致孤子，显示紧致性条件不可去。若引入闭三形式 $H$，稳态梯度广义 Ricci 孤子满足 $op("Scal")+Delta f=frac(3, 2)norm(H)^2$，其规范二形式 $d^*H+iota_{nabla f}H$ 恒闭；紧致无边界时该形式为零，于是 dilaton 函数 $-Delta f+norm(nabla f)^2-norm(H)^2$ 为常数，$H=0$ 时退回经典情形。

对光滑浸入 $f:M-> F$，第二基本形式 $II_x$ 与平均曲率向量 $H_x=sum_k II_x(b_k,b_k)$ 刻画外在曲率：$II=0$、$H=0$ 与脐点条件分别对应全测地、极小与脐点，而全测地等价于同时为脐点与极小；全纯映射的形状算子迹为零，故全纯浸入极小。Gauss 方程给出
$ op("Ric")(u,v) = chevron.l H,II(u,v) chevron.r - sum_k chevron.l II(u,b_k),II(v,b_k) chevron.r , $
$ R = norm(H)^2 - sum_(j,k) norm(II(b_j,b_k))^2 . $
因此极小点的 Ricci 二次型与标量曲率均非正，标量曲率为零当且仅当第二基本形式消失。若 $X,Y$ 为共形 Cauchy–Riemann 共轭对，则伴随族 $X_theta=cos theta X+sin theta Y$ 与 $X$ 等距，并有相同的定向法向与高斯曲率；共形调和曲面极小，故每个伴随成员也极小，而沿直线的边界条件对应正交平面自由边界。

最后，$(alpha,beta)$-Ricci–Yamabe 张量把 Ricci 与标量曲率线性组合，其孤子方程为
$ cal(L)_V g + 2 alpha op("Ric") = (2 lambda - beta op("Scal")) g , $
梯度情形以 $2 op("Hess") f$ 代换 $cal(L)_V g$。求迹给出散度恒等式，Yano 的交换公式把孤子化为曲率恒等式；Yamabe 与准 Yamabe 孤子是标量曲率版本，允许标量权重时零势场迫使标量曲率为常数。欧氏径向场与二次势分别给出非梯度与梯度的标准例子。
