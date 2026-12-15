== 压缩算子、随机量化与块光滑性

设 $Delta>0$。标量均匀中点量化定义为
$ q_Delta(x)=Delta floor(x/Delta),wide q_Delta^"vec"(x)_i=q_Delta(x_i). $
它固定每个网格点 $m Delta$，在 $0<Delta$ 时满足 $0<= x-q_Delta(x)<Delta$，故标量误差小于 $Delta$，而 $d$ 维欧氏误差不超过 $sqrt d\,Delta$。共识扰动下，若各坐标扰动不超过 $Delta$，平均误差界为 $2 sqrt d\,Delta$，此界在二维渐近紧；半格点 $(Delta/2,dots.h,Delta/2)$ 给出精确的 $sqrt d\,Delta/2$ 余差。

#definition[压缩算子的误差类型][
设 $H$ 为实希尔伯特空间，$C:Xi times H-> H$。若 $u|-> C(dot.op,u)$ 平方可积且
$ integral C(xi,u)\,dif mu(xi)=u,wide integral norm(C(xi,u)-u)^2\,dif mu(xi)<=alpha norm(u)^2, $
则称 $C$ 为无偏 $alpha$-压缩器；若将后一不等式换为 $integral norm(C(xi,u)-u)^2\,dif mu(xi)<=(1-alpha)norm(u)^2$，则称随机 $alpha$-收缩器。去掉测度与期望即得确定性 $alpha$-收缩器。若 $0<=Delta$ 且相应误差平方逐点或期望不超过 $Delta^2$，称为 $Delta$-绝对压缩器；若 $0<=q<1$ 且逐点有 $norm(C u-u)^2<=q^2 norm(u)^2$，称为 $q$-偏差压缩器。
]

#definition[坐标稀疏化][
设坐标集共有 $d$ 个元素。按 $abs(u_j)$ 递减排序，同值以较小指标优先，保留前 $min(K,d)$ 个坐标所得集合记为 $S_K(u)$，定义 Top-$K$ 算子
$ (C_K^"Top" u)_j=cases(u_j & j in S_K(u), 0 & "否则"). $
另一方面，均匀选取 $k$ 元子集 $S$，定义 Rand-$K$ 算子
$ (C_k^"rd"(S,u))_j=cases(frac(d,k)u_j & j in S, 0 & "否则"). $
]

对 $[0,1]^d$ 上的均匀随机向量 $xi$，令
$ (Q_s(xi,v))_i=frac(norm(v),s) upright("sgn")(v_i) floor(frac(s abs(v_i),norm(v))+xi_i),wide Q_s(xi,0)=0, $
并记 $kappa_(d,s)=1+min(d/s^2,sqrt d/s)$；乘以 $kappa_(d,s)^(-1)$ 即得保收缩的随机量化算子。

#theorem[稀疏与随机量化的精确率][
设 $1<=K<=d$。Top-$K$ 算子满足
$ norm(C_K^"Top" u-u)^2<=(1-K/d)norm(u)^2, $
且在等模向量上取等号。对 $1<=k<=d$，Rand-$K$ 算子是无偏的，精确误差方差为
$ integral norm(C_k^"rd"(S,u)-u)^2\,dif mu_k(S)=(d/k-1)norm(u)^2, $
其参数 $d/k-1$ 尖锐；记压缩比 $delta=k/d$，则 $delta(d/k-1)=1-delta$。当 $s>0$ 时，未缩放算子 $Q_s$ 无偏，方差参数为 $min(d/s^2,sqrt d/s)$，缩放后算子是参数为 $kappa_(d,s)^(-1)$ 的随机收缩器。
]

#proof[
Top-$K$ 情形由保留项与舍去项正交及毕达哥拉斯恒等式得到；将模排序为 $a_1>=dots.c>=a_d$，由 $K sum_(j>K)a_j^2<=(d-K)sum_(j<=K)a_j^2$ 即得所需收缩率。Rand-$K$ 中每个坐标以概率 $k/d$ 入选，两两交叉项在均匀子集平均下消失，故得精确方差。随机量化则由独立均匀抖动的条件平均等于原坐标，并用取整误差至多为一估计方差。
]

$q$-偏差压缩器恰为确定性 $(1-q^2)$-收缩器。Top-$K$ 的偏差参数为 $sqrt(1-K/d)$，并满足保留能量下界 $frac(K,d)norm(x)^2<=norm(C_K^"Top" x)^2$。分组符号压缩在每个分组内以平均绝对值乘坐标符号替换各坐标；若各组大小不超过 $D$，其误差平方不超过 $(1-1/D)norm(x)^2$。先作 Top-$r$ 再作分组符号所得重符号压缩，其两级残差正交，误差平方不超过 $(1-r/(d D))norm(x)^2$；相应参数均尖锐。绝对压缩器对有限平均、乘积测度提升与 $n$ 个独立客户端的平均封闭，后者的期望平方误差仍以 $Delta^2$ 为界。Rademacher 抖动 $u|-> u plus.minus e$ 的精确误差期望为 $norm(e)^2$，阈值 $norm(e)$ 尖锐；相应地，确定性收缩器若在原点不为零便不可能存在，随机收缩器则必在原点几乎处处消失。

设坐标集有限，$x=(x_i)$ 属于 $ell^2$ 积希尔伯特空间。若 $L_i>=0$，$f$ 有 Fréchet 导数 $g$，且
$ f(x+s)<=f(x)+lr(chevron.l g(x),s chevron.r)+frac(1,2)sum_i L_i norm(s_i)^2, $
则称 $f$ 为逐层 $L$-光滑。

#theorem[逐层光滑的块下降][
记 $g_i=g(x)_i$，对任意估计 $hat u$ 及步长 $gamma_i>0$，块更新 $x_i^+=x_i-gamma_i hat u_i$ 满足
$ f(x^+)<=f(x)+sum_i lr(-gamma_i lr(chevron.l g_i,hat u_i chevron.r)+frac(L_i gamma_i^2,2)norm(hat u_i)^2 lr). $
若 $hat u=g$ 且 $L_i gamma_i<=1$，则
$ f(x^+)<=f(x)-sum_i frac(gamma_i,2)norm(g_i)^2. $
全局光滑是 $L_i equiv L$ 的特例，可分离目标逐块光滑；加权二次势给出各向异性实例，若某权常数小于单位二次势的对应光滑常数，则逐层光滑性失效。
]

设 $0<ell$。若 $norm(T x-T y)^2<=ell lr(chevron.l T x-T y,x-y chevron.r)$，称 $T$ 为 $ell$-余强制。有限和平均保持余强制性与强单调性，且在非平凡空间中二者常数满足 $mu<=ell$。全空间变分不等式等价于算子方程 $F(z)=0$。对 $g(x,y)$，鞍点梯度算子为 $(g_x,-g_y)$；在凸凹情形，全局鞍点等价于该算子为零，也等价于相应变分不等式。

#theorem[双线性鞍点的余强制性][
设 $A$ 为连续线性算子，
$ g(x,y)=lr(chevron.l x,A y chevron.r)+lr(chevron.l a,x chevron.r)+lr(chevron.l b,y chevron.r)+frac(lambda,2)norm(x)^2-frac(lambda,2)norm(y)^2, $
并令 $F(x,y)=(A y+a+lambda x,-A^*x-b+lambda y)$。则
$ lr(chevron.l F z_1-F z_2,z_1-z_2 chevron.r)=lambda norm(z_1-z_2)^2, $
$ norm(F z_1-F z_2)^2<=(lambda^2+norm(A)^2)norm(z_1-z_2)^2. $
故 $F$ 为 $sqrt(lambda^2+norm(A)^2)$-Lipschitz；当 $lambda>0$ 时它还是 $(lambda+norm(A)^2/lambda)$-余强制，且 $lambda>=0$ 时全局鞍点等价于 $F=0$。当 $lambda=0$ 时，旋转型算子表明单调且 Lipschitz 不足以保证任意小余强制或强单调；矩阵情形由左乘 $M$ 及其转置给出，常数相同。
]
