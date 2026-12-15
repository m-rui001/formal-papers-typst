== 一阶优化中的几何、误差与稳定性

设 $iota$ 为有限指标集，$e$ 为全一向量。单位单纯形及其平移缩放给出如下凸多面体。

#definition[单位单纯形与单纯球][
单位单纯形与以 $x$ 为中心、$d$ 为半径参数的单纯球分别为
$
Delta_iota = lr(\{ lambda in bb(R)^iota | forall i, 0 <= lambda_i and sum_i lambda_i = 1 \}),
$
$
Delta(x,d) = lr(\{ (x - d e) + abs(iota) d lambda | lambda in Delta_iota \}).
$
]

当 $d >= 0$ 时，$Delta(x,d)$ 可刻画为坐标和与 $x$ 相同且每个坐标不小于 $x_i-d$ 的向量全体；$Delta(x,0)=\{x\}$，且球随 $d$ 单调增大。两个非空单纯球的交仍为单纯球，单位单纯形与单纯球的交也有闭式表达；维数至少为二时，非负单纯球的中心和半径唯一确定。

#theorem[单纯球上的线性极小化][
设 $c_(i_0)=min_i c_i$。则顶点 $y_0=(x-d e)+abs(iota)d e_(i_0)$ 在 $Delta(x,d)$ 上极小化 $y |-> chevron.l c, y chevron.r$，且
$
min_(y in Delta(x,d)) chevron.l c, y chevron.r
= chevron.l c, x-d e chevron.r + abs(iota)d c_(i_0).
$
]
#proof[
线性泛函在凸多面体上的极小值只需在顶点比较。各顶点为 $(x-d e)+abs(iota)d e_i$，其值相差一个常数加上 $abs(iota)d c_i$，故最小坐标对应的顶点最优，代入即得最优值。
]

设 $A$ 对称正定。若非零方向族满足 $p_i^T A p_j=0$（$i!=j$），则称其为 $A$-共轭方向族。共轭方向法利用一维精确线搜索，沿共轭方向依次下降。

#theorem[共轭梯度法的有限终止][
设 $A$ 对称正定，维数为 $n$。从 $x_0$ 与 $r_0=A x_0-b$、$p_0=-r_0$ 出发，令
$
alpha_k=frac(norm(r_k)^2,p_k^T A p_k), quad
beta_k=frac(norm(r_(k+1))^2,norm(r_k)^2),
$
$
x_(k+1)=x_k+alpha_k p_k, quad
r_(k+1)=r_k+alpha_k A p_k, quad
p_(k+1)=-r_(k+1)+beta_k p_k.
$
只要 $r_k != 0$，方向非零且相互 $A$-共轭；至多 $n$ 步必有 $r_n=0$，从而 $x_n=A^(-1)b$。
]
#proof[
由 $r_k$ 与前 $k$ 个搜索方向正交以及 $p_k$ 的更新式，可归纳证明新方向与此前方向 $A$-共轭。正定性保证 $p_k^T A p_k>0$，故迭代不中断。若 $r_n$ 非零，则前 $n$ 个方向张成全空间而 $r_n$ 同时与它们正交，矛盾。
]

同一代数框架可推广为同时 $(M,N)$-共轭方向族，即不同方向同时关于 $M$ 与 $N$ 正交。当 $M$ 正定而 $N$ 对称时，存在可逆矩阵 $W$ 使
$
W^T M W=I, quad W^T N W=upright("diag")(mu_1,...,mu_n).
$
等价地，存在 $M$-标准正交且同时共轭的方向族；结论对矩阵束 $a M+b N$ 以及正则化增广 Gram 矩阵同样成立。

转向非精确梯度。设 $f$ 具有 $L$-二次光滑性，即 $f$ 可微且
$
f(y) <= f(x)+chevron.l g(x), y-x chevron.r + frac(L,2) norm(x-y)^2.
$
若梯度估计 $hat(g)$ 满足复合误差
$
norm(hat(g)(x)-g(x)) <= alpha norm(g(x))+delta,
quad 0<=alpha<1, quad delta>=0,
$
则非精确下降仍可定量控制。

#theorem[非精确梯度下降][
对任意 $h>=0$，
$
f(y-h hat(g)(y)) <= f(y)
- h lr(( frac(1-alpha,4(1+alpha)^2)-frac(L h,2) ))
norm(hat(g)(y))^2 + frac(h delta^2,1-alpha).
$
]
#proof[
在二次光滑上界中取 $x=y-h hat(g)(y)$。将误差分解为绝对部分与相对部分，并用正定内积的 Young 不等式，可得
$
chevron.l g(y), hat(g)(y) chevron.r
>= frac(1-alpha,4(1+alpha)^2) norm(hat(g)(y))^2 - frac(delta^2,1-alpha).
$
代入并整理即得所示不等式。取充分小的 $h>0$，二次项系数为正，函数值严格下降。
]

高斯平滑把非光滑目标替换为可微代理。对有限维实内积空间 $E$ 上的标准高斯向量 $epsilon$，定义
$
S_sigma h(mu)=integral_E h(mu+sigma epsilon) dif gamma(epsilon).
$

#theorem[高斯光滑的微分与偏差][
对 $sigma>0$ 与有界博雷尔函数 $h$，$S_sigma h$ 弗雷歇可微，且
$
nabla S_sigma h(mu)
= frac(1,sigma) integral_E h(mu+sigma epsilon) epsilon dif gamma(epsilon).
$
若 $h$ 有 $L$-Lipschitz 梯度 $g$，记 $d=dim E$，则 $nabla S_sigma h=S_sigma g$，且
$
norm(S_sigma g(mu)-g(mu))
<= frac(sigma L,2)(d+3)sqrt(d+3).
$
]
#proof[
对高斯测度分部积分，其得分函数为 $-epsilon$，边界项因 $h$ 有界而消失，便得到梯度公式。若 $h$ 有 Lipschitz 梯度，则平滑梯度等于 $S_sigma g$；再用二阶余项和标准高斯三阶矩估计即得偏差界。
]

两点差分 $((f(x+mu u)-f(x))/mu)u$ 的期望等于 $S_mu g(x)$；对称中心差分对映射的雅可比亦无偏，并有 $abs(mu)L sqrt(d)$ 型偏差界。结构化稀疏方面，坐标分块给出块 $l_(2,1)$ 范数和有序加权 $l_1$ 罚；按幅值降序、指标升序选取前 $K$ 项得到硬阈值 $cal(H)_K$。它是 $K$-稀疏向量中的最佳欧氏逼近，且对任意 $K$-稀疏 $x$ 与任意 $z$ 满足
$
norm(x-cal(H)_K(z)) <= phi norm(x-z), quad phi=frac(1+sqrt(5),2),
$
该常数在二维达到。

概率投影由 Kullback–Leibler 散度支配。对 $x in bb(R)_+^iota$ 与 $y in bb(R)_(++)^iota$，令
$
"KL"(x|y)=sum_i lr(( x_i log frac(x_i,y_i)-x_i+y_i )),
$
并约定 $0 log 0=0$。在仿射切片 $A z=b$ 的非负部分上极小化 $z |-> "KL"(z|x)$ 的正点称为投影。

#theorem[投影的勾股恒等式][
设 $x>0$。正点 $y$ 是 $x$ 到 $bb(R)_+^iota inter \{z | A z=b\}$ 的投影，当且仅当 $A y=b$ 且存在 $lambda$ 使
$
log frac(y_i,x_i)=sum_mu A_(mu i) lambda_mu
$
对所有 $i$ 成立。此时对任意满足 $z>=0$、$A z=b$ 的 $z$，有
$
"KL"(z|x)="KL"(z|y)+"KL"(y|x).
$
]
#proof[
三点恒等式给出
$
"KL"(z|x)="KL"(z|y)+"KL"(y|x)+sum_i (z_i-y_i)log frac(y_i,x_i).
$
由 $log(y_i/x_i)=(A^T lambda)_i$ 及 $A(z-y)=0$，末项为零，于是得到勾股恒等式。反之，由非负性与同一恒等式可知该条件是极小性的刻画。
]

最后，随机优化的泛化分析由留一法对称化展开：当损失关于参数 $L$-Lipschitz 时，期望泛化误差的绝对值不超过 $L$ 倍平均留一参数敏感性；有界损失情形结合事件分裂可得相应界。对 $beta$-光滑势函数，梯度步 $T_alpha(w)=w-alpha nabla f(w)$ 满足
$
norm(T_alpha(w)-T_alpha(w')) <= (1+alpha beta) norm(w-w'),
$
而凸性且 $alpha beta <= 2$ 时该步非扩张。稳定递推的展开、调和乘积界与命中重数恒等式共同给出步长阈值、预热时间分割以及有放回采样的平均命中估计。
