== Wolfe 线搜索、Zoutendijk 定理与零链下界

设 $phi: bb(R) -> bb(R)$ 在必要点处可导。对步长 $alpha>0$，称其满足参数 $c_1$ 的 Armijo 充分下降条件，若
$ phi(alpha) <= phi(0) + c_1 alpha phi'(0). $
弱 Wolfe 条件要求 Armijo 条件及
$ c_2 phi'(0) <= phi'(alpha); $
强 Wolfe 条件则将曲率不等式换成
$ abs(phi'(alpha)) <= c_2 abs(phi'(0)). $

#definition[Armijo 与 Wolfe 条件][
以上三组条件分别刻画标量线搜索中的充分下降、弱曲率控制与强曲率控制。
]

#theorem[线段与射线上的步长存在性][
设 $phi$ 在 $[0,b]$ 连续，在 $0$ 与 $(0,b)$ 可导，且 $phi'(0)<0$。若 $0<=c_1<1$、$c_1<=c_2$，并存在交叉点使
$ phi(0)+c_1 b phi'(0) <= phi(b), $
则在 $(0,b)$ 内存在强 Wolfe 步长；当 $c_1<c_2$ 时两个不等式可同时严格成立。若将区间换为 $[0,infinity)$，只需再设 $phi$ 有下界且 $0<c_1<1$，便有 $alpha>0$ 满足强 Wolfe 条件；当 $c_2>0$ 时允许 $c_1=0$。弱 Wolfe 步长的存在性随之成立。
]

#proof[
关键是考察曲线 $t -> phi(t)$ 与下降直线 $t -> phi(0)+c_1 t phi'(0)$ 的首次交叉位置。连续性保证该位置满足 Armijo 条件，而首次交叉的极小性与 $phi'(0)<0$ 给出曲率的一侧控制。对首次交叉前的线段应用中值定理，得到导数的另一侧界，从而得到强 Wolfe 条件。参数严格时等号情形与首次性矛盾；无界情形则由下有界性保证交叉集合非空。弱 Wolfe 条件只需保留其中一侧估计。
]

上述常数界是尖锐的：对 $phi(t)=t^2-2t$，当 $c_1>c_2$ 或 $c_1>=1$ 时可能不存在所需步长；而 $phi(t)=t^2$ 表明非下降方向无法产生 Armijo 步长。将标量结论用于方向射线 $t -> f(x+t p)$，即可得到实赋范空间上可导目标的同型存在性结论。

记初始下水平集 $S=\{x | f(x)<=f(x_0)\}$。若凸域 $Omega$ 上 $f$ 的梯度为 $L$-Lipschitz，则对任意 $x,y in Omega$，
$ f(y)-f(x) <= lr(chevron.l nabla f(x), y-x chevron.r) + frac(L,2) norm(y-x)^2. $
这是沿线段积分梯度差得到的下降引理；相应地也有双侧二次 Taylor 估计。

#theorem[下降引理][
设 $Omega$ 为实 Hilbert 空间中的凸集，$f$ 在 $Omega$ 上 Fréchet 可导且梯度为 $L$-Lipschitz。则上面的二次上界对所有 $x,y in Omega$ 成立。
]

#theorem[Zoutendijk 定理][
设 $x_(n+1)=x_n+alpha_n d_n$ 是沿下降方向的迭代，满足 Armijo 条件与参数 $0<delta<=sigma<1$ 的弱 Wolfe 条件；设每步在连接 $x_n$ 与 $x_(n+1)$ 的线段上梯度为 $L$-Lipschitz，且 $f(x_n)$ 沿轨迹有下界。则
$ sum_(n=0)^infinity frac(lr(chevron.l nabla f(x_n), d_n chevron.r)^2, norm(d_n)^2) < infinity, $
故其通项趋于 $0$。
]

#proof[
由 Armijo 条件、弱 Wolfe 曲率条件与下降引理合并可得单步估计
$ frac(delta (1-sigma),L) frac(lr(chevron.l nabla f(x_n),d_n chevron.r)^2, norm(d_n)^2) <= f(x_n)-f(x_(n+1)). $
对 $n$ 求和并望远镜消去，即得部分和有界，从而得到所需级数收敛。若采用强 Wolfe 条件并保证迭代留在某个初始下水平集内，下界条件可由该集合上的几何估计自动提供；在有限维空间中，连续函数的子水平集有界时自动有下界。
]

在 $d$ 维欧氏空间中，定义向量 $y$ 的坐标进度
$ "prog"_alpha(y) = max(lr(\{0\} union \{i | abs(y_i)>alpha\})), $
即最后一个绝对值超过 $alpha$ 的坐标编号，无此坐标时取 $0$。它关于阈值 $alpha$ 单调不增，且不超过空间维数。实内积空间上的软径向压缩
$ rho_R(x)=lr((1+frac(norm(x)^2,R^2))^(-1/2)) x $
光滑映入半径 $R$ 的开球，并满足 $norm(D rho_R(x))<=1$ 与 $norm(D^2 rho_R(x))<=3/R$。

#definition[概率零链][
设 $Z$ 为概率空间，$g: bb(R)^T times Z -> bb(R)^T$ 可测。若对每个查询点 $x$，随机试验 $z$ 使输出坐标进度至多比 $x$ 前进一位的失败概率不超过 $theta$，则称 $g$ 为概率 $theta$ 零链。沿有限步查询展开该映射仍可测；独立进展事件计数结合指数矩尾界，可把随机查询轨迹与确定性模拟轨迹耦合起来。
]

#theorem[光滑零链硬函数][
取光滑截断 $Psi(t)=exp(1-(2t-1)^(-2))$（$t>1/2$ 时）并在 $t<=1/2$ 时取 $0$，以及高斯型函数
$ Phi(t)=sqrt(e) lr((sqrt(frac(pi,2)) + integral_0^t exp(-tau^2/2) dif tau)). $
由相邻坐标耦合构造的 $d$ 维硬函数 $H_d$ 具有 $152$-Lipschitz 梯度，并满足一步零链传播
$ "prog"_0(nabla H_d(x)) <= "prog"_(1/2)(x)+1. $
若 $"prog"_1(x)<d$，则 $norm(nabla H_d(x))>=1$；其坐标梯度界为 $23$。对 $L>=0$、$lambda>0$，伸缩函数
$ H_(d,L,lambda)(x)=frac(L lambda^2,152) H_d(lambda^(-1) x) $
具有 $L$-Lipschitz 梯度。
]

#proof[
逐坐标求导，利用 $Psi$ 与 $Phi$ 的导数界估计二阶导数，即得 $152$-光滑性。函数只把当前进度之后的下一坐标引入梯度，故一次查询至多推进一位；而在最终坐标未出现时，由截断函数的支集与导数下界可得梯度范数至少为 $1$。伸缩变换按二阶导数的齐次性给出所需的 $L$-光滑界。
]
