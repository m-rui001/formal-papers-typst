== 接触流形上的近接触度量与广义接触结构

设 $V$ 为有限维实向量空间。接触几何首先在点式线性代数层面展开，随后推广到光滑流形。

#definition[近接触结构][
$V$ 上的近接触结构是一个三元组 $(phi, xi, eta)$，其中 $phi: V -> V$ 是实线性自同态，$xi in V$，$eta in V^*$，满足
$eta(xi)=1$，$phi^2=-I+eta times.o xi$，并且 $eta(phi(v))=0$ 对一切 $v$ 成立，$phi(xi)=0$。
]

此时 $phi$ 保持超平面 $op("ker") eta$ 并将其平方为 $-I$，故在 $op("ker") eta$ 上诱导近复结构；固定 $xi,eta$ 后，近接触结构与 $op("ker") eta$ 上的近复结构之间有典范双射。对交替双线性形式 $B$，若 $B$ 以 $xi$ 为左根、保持 $phi$ 且在每个 $op("ker") eta$ 中的非零向量 $u$ 上满足 $B(u,phi u)>0$，则称 $(phi,xi,eta)$ 与 $B$ 兼容；此时
$g(u,v)=B(u,phi v)+eta(u)eta(v)$
是正定内积。在圆柱辛化 $bb(R) times V$ 上引入近复结构 $J(t,v)=(-eta(v),phi v+t xi)$，兼容性恰好等价于相应的辛化形式与度量适配，且辛化度量分解为径向部分与 $g$ 的正交直和。

#theorem[兼容度量的辛化刻画与存在性][
在有限维实向量空间上，给定交替形式 $B$ 与接触余向量，总存在与之兼容的近接触结构；并且一个近接触结构与 $B$ 兼容，当且仅当它在圆柱辛化 $bb(R) times V$ 上所诱导的近复结构与相应的辛化形式相容。
]

标准模型 $V times V times bb(R)$ 上，取 $phi(q,p,z)=(-p,q,0)$、$xi=(0,0,1)$、$eta(q,p,z)=z$，则它恰好与拉回的标准交替形式 $B((q_1,p_1,z_1),(q_2,p_2,z_2))=lr(chevron.l q_1,p_2 chevron.r)-lr(chevron.l p_1,q_2 chevron.r)$ 兼容；这是辛几何模型的基本例子。

在光滑范畴，复近接触度量结构由 $(J,G,U)$ 及相应垂直对象 $(V,u,v,H,sigma)$ 组成，维数必为 $4m+2$，每点有适应正交标架 $(e_i,G e_i,H e_i,J e_i,U,V)$。若外微分 $d u,d v$ 满足标准的复接触方程，则称为复接触度量结构；其法性由两个张力 $S,T$ 刻画，Ishihara--Konishi 法性蕴含 Korkmaz 法性。平坦复欧氏空间 $bb(R)^6$ 上的标准结构既非复接触度量，也非 Korkmaz 正规，提供了反例。复 Heisenberg 群上存在左不变的正规复接触度量，其 Ricci 张量在水平标架上的特征值为 $-4$、在垂直方向上的特征值为 $+4$，标量曲率为 $-8$；由高斯整数格作商，度量与复接触结构一并下降到 Iwasawa 流形。

#definition[B-度量][
设 $(V,phi,xi,eta)$ 为近接触空间。对称非退化双线性形式 $g$ 若满足
$g(phi u,phi v)=-g(u,v)+eta(u)eta(v)$，
则称为与近接触结构相容的 B-度量（Norden 度量）。其关联度量
$tilde(g)(u,v)=g(u,phi v)+eta(u)eta(v)$
仍为 B-度量。
]

在 $2n+1$ 维实空间上，近接触结构的 $phi$ 无迹，即 $op("tr")(phi)=0$，且 $op("tr")_g tilde(g)=1$；当 $n>=1$ 时，$g$、$tilde(g)$、$eta times.o eta$ 线性无关。任一 B-度量具有签名 $(n+1,n)$，正惯性指数为 $n+1$。复化或左不变情形下，这些线性代数结论直接给出流形上的相应符号与分解。

对 B-度量流形，三阶基本张量 $F(u,v,w)=g((nabla_u phi)v,w)$ 对后两个变量对称，并满足基本恒等式
$F(u,v,w)=F(u,phi v,phi w)+eta(v)F(u,xi,w)+eta(w)F(u,v,xi)$。
Lee 形式 $omega(z)=F(xi,xi,z)$、水平 Lee 形式与全迹 Lee 形式均由 $F$ 的迹给出，且全迹等于水平迹加 $omega$；关联 Lee 形式满足无条件恒等式 $theta^*(phi z)=-theta(phi^2 z)$。

#theorem[Ganchev--Mihova--Gribachev 分解][
$F$ 可典范地分解为十一个对后两个变量对称的分量 $F_1,dots,F_(11)$，且
$F=sum_(k=1)^(11) F_k$
在任意近接触 B-度量流形上无条件成立；这十一个分量给出基本类 $cal(F)_1,dots,cal(F)_(11)$，而 $cal(F)_0$ 恰由 $F=0$（余辛情形）刻画。类 $cal(F)_(11)$ 的消失等价于 Lee 形式 $omega$ 的消失；Sasaki 型结构属于 $cal(F)_4$。具有扭转形成特征向量场的结构被限制在若干指定类中，在非退化齐次情形只有 $cal(F)_5$ 能容纳非平行者。
]

光滑近接触度量结构 $(phi.alt,xi,eta,g)$ 的法性张量为
$N^((1))=[phi,phi]+2d eta times.o xi$。
称其为 trans-Sasakian 型 $(alpha,beta)$，若 $nabla_u xi=-alpha phi.alt u+beta(u-eta(u)xi)$ 并满足相应的 $nabla eta$ 恒等式；这类结构必为正规，其中 $(0,0)$ 为余辛型、$(alpha,0)$ 为 $alpha$-Sasakian 型。若 $d eta=0$ 且 $d Phi=2 eta and Phi$，则称几乎 Kenmotsu；再加法性条件即 Kenmotsu 流形，其等价刻画由 Blair 的 Koszul 恒等式与 $1$-Kenmotsu 条件给出。记 $h=(1/2)cal(L)_xi phi.alt$，则 Dileo--Pastore 公式为
$nabla_u xi=u-eta(u)xi-phi.alt(h u)$，
并推出 $op("Ric")(xi,xi)=-(n-1)-op("tr")(h^2)$，其中 $n=dim M$。维数大于 $1$ 时，contact metric 流形不可能同时为几乎 Kenmotsu；而近乎 Kenmotsu 且 trans-Sasakian 的结构必为 Kenmotsu。对 $(kappa,mu)$-几乎 Kenmotsu 流形，刚性定理给出 $h=0$、$kappa=-1$，且由 $xi$ 与任一非零水平向量张成的平面截面曲率为 $-1$。

#theorem[Sasakian 结构的锥刻画][
设 $M$ 为光滑黎曼流形，其黎曼锥为 $(0,infinity)times_r M$，度量为 $d r^2+r^2 g_M$。对 $M$ 上的近接触度量结构，锥上近复结构是 Kähler 的（即其协变导数为零）当且仅当原结构为 Sasakian。奇维球面 $S^(2n+1)$ 的典范结构给出正例，而平坦余辛流形 $bb(R)^3$ 给出反例。
]

抽象 CR 结构由复子丛 $H subset bb(C) times.o T M$ 给出；可积时 $H$ 对复化 Lie 括号封闭。其实部 $D$ 带有典范近复结构 $J$，伪 Hermitian $1$-形式 $eta$ 以 $D$ 为核，Levi 形式为
$L_eta(u,v)=1/2 d eta(J u,v)$。
严格伪凸性使 $eta$ 成为接触形式，并诱导 Tanaka--Webster 黎曼度量及近接触度量结构，后者正是一个接触度量结构。三维 Heisenberg 空间上由 $Z=partial_x-i(partial_y+x partial_z)$ 所张成的 CR 结构，配上 $eta=d z-x d y$，是严格伪凸的标准见证。

在 $T M$ 与 $T^*M$ 的直和上，近广义接触结构 $(Phi,E_+,E_-)$ 配有中性配对；$L^+$、$L^-$ 的 Courant 封闭性分别定义广义接触、强广义接触与正规广义接触结构。由接触形式诱导的 Poon--Wade 结构总是 $L^-$ 封闭的，在维数至少 $3$ 时既非强也非正规；由近接触结构诱导时，$L^-$ 封闭等价于 $D^((1,0))$ 的对合性，$L^+$ 封闭等价于 $phi.alt N^((1))=0$，而广义正规性等价于经典正规性。闭 $B$-场变换保持 Courant 可积性及广义 Kähler 性。

#definition[余辛结构][
设 $M$ 为 $2n+1$ 维光滑流形。若光滑 $2$-形式 $Omega$ 与光滑 $1$-形式 $eta$ 均闭，且 $Omega^n and eta$ 处处非零，则称 $(Omega,eta)$ 为余辛结构。
]

对余辛结构，映射 $flat_x(v)=iota_v Omega_x+eta_x(v)eta_x$ 在每点可逆，其逆记为 $sharp_x$；特征向量场 $R=sharp(eta)$ 由 $iota_R Omega=0$、$eta(R)=1$ 唯一确定，并有直和分解 $T_x M=op("ker") eta_x plus.o bb(R)R$。对光滑函数 $H$，定义余辛梯度 $op("grad") H=sharp(d H)$、Hamilton 向量场 $X_H=op("grad") H-R(H)R$ 及演化向量场 $E_H=X_H+R$。在 Darboux 坐标 $(q,p,z)$ 中，$E_H$ 的积分曲线满足
$d q^i/dif t=partial H/partial p_i$，$d p_i/dif t=-partial H/partial q^i$，$d z/dif t=1$。
在 $2n+2$ 维流形上，若一对 $1$-形式 $(tau,eta)$ 满足 $tau and (d eta)^n and eta$ 处处非零，则称近余接触；再要求 $d tau=0$ 与 $(d eta)^(n+1)=0$，便得到余接触结构。

最后，$s$-框架度量 $phi.alt$-结构统一了 $s=1$ 的近接触度量结构与 $s=0$ 的近 Hermitian 结构；相应的 $S$-流形与 Kenmotsu $S$-流形由协变导数恒等式刻画，欧氏乘积稳定化保持广义 $f.p k$ 空间形式。
