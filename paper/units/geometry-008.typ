== 广义圆、广义复结构与诺登几何

复平面中的广义圆统一了直线与圆。对实数 $a,c$ 与复数 $b$，置
$ Phi_(a,b,c)(z)=a abs(z)^2-2 "Re"(overline(b) z)+c. $
#definition[广义圆][
当 $a c<abs(b)^2$ 时，称零点集 $M(a,b,c)=lr(\{z in bb(C) | Phi_(a,b,c)(z)=0\})$ 为广义圆，称 $M^-(a,b,c)=lr(\{z in bb(C) | Phi_(a,b,c)(z)<0\})$ 为负半区域。
]
#theorem[广义圆的分类与运算][
当 $a=0$ 时，$M(0,b,c)$ 是直线 $"Re"(overline(b)z)=c/2$，方向由 $i b$ 给出；当 $a!=0$ 时，它是圆心 $b/a$、半径 $frac(sqrt(abs(b)^2-a c), abs(a))$ 的欧氏圆。两个有效参数组定义同一广义圆当且仅当它们相差一个非零实倍数。反演 $z |-> 1/z$ 将 $M(a,b,c)$ 化为 $M(c,overline(b),a)$，完整集合等式当且仅当 $a!=0$。每个广义圆闭而非空、无内点且二维测度为零；两条不同广义圆至多交于有限点。广义圆两侧的局部半邻域非空且道路连通；有限条广义圆覆盖有界开集边界时，其补集在该开集中的连通分支有限。
]
#proof[
关键是用配方把二次式化为圆或直线。$a!=0$ 时
$ Phi_(a,b,c)(z)=a abs(z-b/a)^2+c-frac(abs(b)^2,a), $
由此读出圆心与半径；$a=0$ 时方程退化为一次实方程。反演律由将 $Phi_{a,b,c}(1/w)|w|^2$ 整理为 $Phi_{c,overline b,a}(w)$ 得到，而参数唯一性来自两个非退化二次式的零点集相同必使系数成比例。
]

广义复结构把切空间与余切空间并置。设 $V$ 为实向量空间，在 $V times V^*$ 上置中性配对
$ chevron.l (X,alpha),(Y,beta) chevron.r = alpha(Y)+beta(X). $
#definition[广义复结构][
若实线性自同态 $cal(J)$ 满足 $cal(J)^2=-1$ 及
$ chevron.l cal(J) u,v chevron.r + chevron.l u,cal(J) v chevron.r =0, $
则称其为线性广义复结构。其锚余切映射为 $pi_{cal(J)}:V^*-> V$，$alpha|-> "pr"_V(cal(J)(0,alpha))$，类型为
$ frac(1,2) "dim"_(bb(R)) ker pi_(cal(J)). $
流形上若每点的这类结构随点光滑变化，便得到光滑几乎广义复结构。
]

#theorem[类型与基本构造][
辛形式诱导的结构类型为 $0$，几乎复结构诱导的类型为 $frac(1,2) "dim" V$。$B$-场变换 $(X,alpha)|->(X,alpha+B(X,dot.op))$ 不改变类型，直和的类型相加；复化后 $+i$ 特征空间与 $V^*$ 的交的复维数等于类型。流形上的点态类型在四维时不超过 $2$；类型变化轨迹为空当且仅当类型常值。$S^2 times T^2$ 上存在点态类型在 $0$ 与 $2$ 间跳跃的结构，而几乎复结构与辛结构之积给出常值类型 $1$。
]
#proof[
关键是在复化空间上分解为 $+i$ 与 $-i$ 特征空间。锚映射的核与 $+i$ 特征空间和 $V^*$ 的交对应，故两者维数相差一倍。辛结构给出横截分解，几乎复结构给出全纯分解；反对称 $B$-场只沿图作平移，不改变锚映射，直和则按分量相加。
]

下面转向诺登（Norden）几何。设 $(M,J,g)$ 为带几乎复结构的流形；若 $g$ 对称、非退化且 $g(J u,J v)=-g(u,v)$，称 $g$ 为诺登度量。孪生形式为 $tilde(g)(u,v)=g(u,J v)$。记 $nabla$ 为 Levi-Civita 联络，基本张量与 Lee 形式为
$ F(u,v,w)=g((nabla_u J)v,w), quad theta(z)="tr"_g((u,v)|->F(u,v,z)). $
由
$ Sigma(u,v,w)=F(u,v,J w)+F(v,w,J u)+F(w,u,J v) $
可定义四类：$cal(W)_0$ 为 $F=0$ 的 Kähler--Norden 类，$cal(W)_1$ 为共形 Kähler 类，$cal(W)_2$ 由 $Sigma=0$ 与 $theta=0$ 刻画，$cal(W)_3$ 由 $F(u,v,w)+F(v,w,u)+F(w,u,v)=0$ 刻画。记 $cal(L)$ 为十二项曲率算子，$pi_1,pi_2$ 为由 $g$ 与孪生形式给出的常曲率张量，$tau,tau^{**}$ 为相应标量曲率。李群上由单位元处的代数数据生成的左不变结构，使 Nijenhuis 张量、$F$ 与 $nabla J$ 由李括号和代数联络决定，且 $theta$ 与 $\|nabla J\|^2$ 沿左不变向量场为常数。

#theorem[诺登度量的曲率特征][
每个诺登度量具有中性符号 $(n,n)$，孪生形式亦然。Nijenhuis 张量记为 $N$；$cal(W)_2$ 当且仅当 $N=0$ 且 $theta=0$，而 $cal(W)_3$ 必有 $theta=0$。点态全纯截面曲率为常数 $H_0$ 当且仅当
$ cal(L)(R)(u,v,w,z)=8H_0(pi_1(u,v,w,z)+pi_2(u,v,w,z)); $
此时 $4n^2H_0=tau+tau^{**}$。在 $cal(W)_3$ 上有 Bochner 型恒等式 $\|nabla J\|^2=-2(tau+tau^{**})$。
]
#proof[
将所述等式限制到由 $u,J u$ 张成的非退化全纯平面，可直接读出全纯截面曲率；反之由极化与基变换将其推广到任意四向量。对全部指标取度量迹即得 $4n^2H_0=tau+tau^{**}$。Bochner 恒等式则由 $nabla^2J$ 的 Ricci 恒等式对 $nabla J$ 的平方取迹得到。
]

最后考虑 Kähler--Ricci 曲率。对 Kähler 形式 $sigma$，记其 Ricci 形式为 $rho_sigma$；若 $rho_sigma=lambda sigma$，称 $lambda$ 为 Kähler--Einstein 常数，$lambda=0$ 时称为 Ricci 平坦。正数缩放将常数变为 $c^(-1)lambda$，并保持、反映 Ricci 平坦性；数量曲率为 $lambda "dim"_(bb(R)) M$，双全纯映射的拉回保持常数不变。其 Ricci 上同调类为 $lambda[sigma]$，Ricci 平坦则第一陈类为零。紧致复曲线上所有 Kähler--Einstein 常数同号。

#example[典范模型][
平坦高斯环面 $bb(C)/(bb(Z)+bb(Z)i)$ 的平坦 Kähler 形式 Ricci 平坦、第一陈类为零，且不存在具有非零 Einstein 常数的 Kähler--Einstein 形式。复射影直线 $bb(P)^1(bb(C))$ 上的 Fubini--Study 形式是常数为 $4 pi$ 的 Kähler--Einstein 形式，缩放 $4 pi omega_("FS")$ 后常数为 $1$；其上不存在非正常数或 Ricci 平坦的 Kähler--Einstein 形式，且 Ricci 类与第一陈类非零。平直中性 $bb(R)^4$ 则是 $cal(W)_0$ 模型，其曲率、Ricci 曲率、Weyl 张量与全纯截面曲率均消失。
]
