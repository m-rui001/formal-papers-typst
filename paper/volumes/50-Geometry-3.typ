#import "/paper/lib/preamble.typ": *
#let unit-label = "几何学"
#set document(title: "几何学（3/3）——Geometry", author: "Formal Papers")
#counter(page).update(1)
#block(height: 62%)[#align(center + horizon)[
  #text(size: 11pt, fill: luma(90))[#series]
  #v(1.2em)
  #text(size: 26pt, weight: "bold")[几何学（3/3）]
  #v(0.5em)
  #text(size: 13pt, fill: luma(80))[Geometry]
  #v(1.5em)
  #text(size: 9pt, fill: luma(110))[12 节]
]]
#pagebreak()
#outline(title: [目录], depth: 2, indent: 0em)
#pagebreak()
== 球面距离图与紧 Lovász theta 数

设 $(V,mu)$ 为紧拓扑空间，$mu$ 为有限的开集可测测度。连续函数 $K : V times V -> bb(R)$ 称为正半定核，若它对称且对任意有限点列 $(x_i)$ 及实数 $(c_i)$ 有
$ sum_i sum_j c_i c_j K(x_i,x_j) >= 0 . $
这类核的对角元非负，满足配对的 Cauchy--Schwarz 不等式，并在连续拉回、逐点乘积下保持封闭；其双重积分也具有非负性，这是下述极值问题的分析基础。

#definition[紧 Lovász theta 数][
设 $G$ 为顶点集 $V$ 上的简单图。记 $cal(K)_mu(G)$ 为所有满足下列条件的 $K in C(V times V, bb(R))$ 所成集合：$K$ 是正半定核，$integral_V K(x,x) dif mu(x)=1$，且当 $(x,y) in E(G)$ 时 $K(x,y)=0$。定义
$ theta.alt_mu(G) = op("sup")_(K in cal(K)_mu(G)) integral_V integral_V K(x,y) dif mu(x) dif mu(y) . $
]

该量恒非负且不超过 $mu(V)$，无边的图上等于 $mu(V)$；若 $G subset.eq H$，则 $theta.alt_mu(H) <= theta.alt_mu(G)$。它对测度的正实数倍线性缩放，并在保测同胚下不变。对有限离散空间取计数测度时，它与经典有限图的 Lovász theta 数一致。

在实内积空间 $E$ 的单位球面
$ S(E) = lr(\{ x in E | norm(x)=1 \}) $
上，给定 $t in bb(R)$，定义球面距离图 $G(S(E),t)$：不同点 $x,y$ 相邻当且仅当 $lr(chevron.l x,y chevron.r)=t$。任一正交变换 $E -> F$ 诱导同构 $G(S(E),t) tilde.eq G(S(F),t)$，从而保持对应的紧 theta 数。若 $|t|>1$ 或 $t=1$，图无边；$t=-1$ 时仅在对径点之间连边；而 $t<1$ 时边集是闭的。

以下固定 $d>=3$ 并取 $S^(d-1) subset bb(R)^d$，记均匀球面测度为 $sigma$。令 $P_l^(d)$ 为归一化超球多项式，$Z_l(eta,xi)=op("dim") cal(H)_l(bb(R)^d) P_l^(d)(lr(chevron.l eta,xi chevron.r))$ 为 $l$ 次带状调和核，其中 $cal(H)_l(bb(R)^d)$ 是 $l$ 次球面调和空间。每个 $Z_l$ 都是连续正半定核，并且对 $xi$ 积分后仅在 $l=0$ 时为 $1$。用将北极送到 $x$ 的正交反射可将切片 $\{y in S^(d-1) | lr(chevron.l x,y chevron.r)=t\}$ 参数化为 $S^(d-2)$；记此参数化为 $y(x,t,u)$。切片 Funk--Hecke 公式断言
$ integral_(S^(d-2)) H(y(x,t,u)) dif sigma_(d-2)(u) = P_l^(d)(t) H(x) , $
其中 $H in cal(H)_l(bb(R)^d)$、$x in S^(d-1)$、$t in [-1,1]$；带状核亦满足同一公式。

由 $P_0^(d)=1$ 且当 $t in [-1,1)$ 时 $m_d(t)<0$，下面的分母恒正。

#theorem[球面距离图的调和公式][
设 $d>=3$、$t in [-1,1)$，并令
$ m_d(t) = inf_(k>=1) P_k^(d)(t) . $
则在均匀球面测度 $sigma$ 下有
$ theta.alt_sigma(G(S^(d-1),t)) = frac(-m_d(t), 1 - m_d(t)) . $
若 $mu=c sigma$（$c>0$），右端乘以 $mu(S^(d-1))$。当 $t=-1,0,-1/d$ 时，在均匀测度下分别得到 $1/2,1/d,1/(d+1)$；特别在 $t=0$ 时，任何正交自由 Borel 集 $I$ 都满足 $sigma(I)<=1/d$。
]

#proof[
把带状可行核按谱展开写成 $K=sum_l a_l Z_l$，正半定性等价于 $a_l>=0$。令 $b_l=a_l op("dim") cal(H)_l$，则归一化给出 $sum_l b_l=1$，边条件给出 $sum_l b_l P_l^(d)(t)=0$，而目标双重积分恰为 $b_0$。由 $P_l^(d)(t)>=m_d(t)$（$l>=1$）及 $m_d(t)<0$，有
$ -b_0 = sum_(l >= 1) b_l P_l^(d)(t) >= m_d(t)(1-b_0), $
故 $b_0 <= -m_d(t)/(1-m_d(t))$。反之，取 $P_l^(d)(t)$ 趋近 $m_d(t)$ 的序列，以 $l=0$ 与该项作两点凸组合即可逼近等号。测度的正倍乘只线性改变归一化尺度，故一般情形随之成立。
]

在 $d=3$ 时，$P_k^(3)$ 就是经典 Legendre 多项式；下面对小距离极限的控制来自 Laplace 积分表示与 Mehler--Heine 渐近。

#theorem[$S^2$ 上的小距离极限][
记 $J_0$ 为零阶 Bessel 函数，$j_* = inf_(z>=0) J_0(z)$。则 $j_*<-1/3$，且
$ lim_(t arrow.t 1) m_3(t) = j_* , quad lim_(t arrow.t 1) theta.alt_sigma(G(S^2,t)) = frac(-j_*, 1 - j_*) . $
因此
$ theta.alt_sigma(G(S^2,-1/3)) = 1/4 < lim_(t arrow.t 1) theta.alt_sigma(G(S^2,t)) . $
对任一正测度倍，上述极限与严格跳跃均按全测度相应缩放。
]

#proof[
关键是 Mehler--Heine 定理：对 $1<=k$ 与实数 $w$ 有
$ abs(P_k^(3)(cos(w/k)) - J_0(w)) <= 2 w^2 / k, $
故 $w |-> P_k^(3)(cos(w/k))$ 在任意紧区间上一致收敛到 $J_0$。结合 Bernstein 的小角估计，可将 $t arrow.t 1$ 时对 $k>=1$ 的下确界与对 $w>=0$ 的下确界互换，得到 $m_3(t) -> j_*$。再由函数 $-x/(1-x)$ 在相应区间上的连续性即得 theta 数的极限。最后，由 $J_0(4)<-1/3$（可由交替级数截断验证）知 $j_*<-1/3$，故极限严格大于 $1/4$；而 $m_3(-1/3)=-1/3$，所以 $t=-1/3$ 时恰为 $1/4$，严格跳跃成立。
]

== 球堆积中的格、接吻数与等角线

#definition[球堆积与接吻配置][设 $E$ 为度量空间。若 $r>0$ 且 $S$ 中不同点的距离至少 $2r$，则称 $S$ 为半径 $r$ 的球堆积；距离恰为 $2r$ 的点对称为接触，其数目称为接触数，每个点的接触邻点数称为接触度。若 $S$ 中所有点距 $x$ 均为 $2r$，则称 $S$ 为 $x$ 周围的半径 $r$ 接吻配置。$bb R^d$ 中单位接吻配置的最大基数称为接吻数 $tau_d$。]

接触图以接触对为边，故接触数等于边数；有限情形有握手恒等式，并由接触度上界得到边数上界。若两个半径 $r$ 的闭球中心距为 $2r$，则它们只交于中点，因此切触点数等于接触数。以 $c_d(n)$ 记 $bb R^d$ 中 $n$ 个等半径球的最大接触数，则 $n<=d+1$ 时可两两接触，而 $d+2$ 个点不能两两接触；此外 $c_3(5)=9$、$c_3(6)=12$。

#theorem[格密度与接触数][设 $L subset.eq bb(R)^n$ 为离散满秩格，以 $lambda_1(L)$ 记其最小非零向量长度，并令 $Delta(L)$ 为半径 $lambda_1(L) / 2$ 的球体积除以 $L$ 的余体积。则任意格球堆积的密度不超过 $Delta(L)$。$bb R^3$ 中的面心立方格与八面体格均为最密格，密度为 $pi / (3 sqrt(2))$。欧氏 Leech 格 $Lambda_24 subset.eq bb(R)^24$ 是偶幺模格，余体积为 $1$，最小非零长度为 $2$，故半径为 $1$ 的球堆积密度等于 $pi^12 / 12!$，接触度为 $196560$。对每个 $n>=2$，Keith Ball 证明存在幺模格，使其格球堆积密度至少为 $2(n-1) 2^(-n) zeta(n)$。]

单位向量集合若不同向量的内积至多为 $c$，称为球面码，其最大基数记为 $A(d,c)$，而 $tau_d=A(d,1/2)$。下面给出球面码的主要上界。

#theorem[球面码的界][有 $tau_d<=3^d$，且 $tau_d$ 随维数不减。Rankin 界指出，若单位球面码的两两内积均非正，则其基数至多为 $2d$，交叉多胞形达到此界。Delsarte 线性规划进一步表明：若 $f=sum_j f_j P_j$ 由球面 Gegenbauer 多项式展开，$f_0>0$，$f_j>=0$，且在允许内积区间上 $f<=0$，则任意相应球面码 $C$ 满足 $|C|<=f(1) / f_0$。由此可推出 Kabatyanskii–Levenshtein 指数界：充分大时，$tau_d<=1.3205^d$，$log_2 tau_d<=0.40105 d$，且 $A(n,5/11)<=2^(0.33825 n)$。]

#proof[关键想法是体积比较与正定核展开。以每个接吻点为中心、半径 $1/2$ 的球两两不交并落在半径 $3/2$ 的球内，比较体积即得 $tau_d<=3^d$。对 Gram 矩阵作 Gegenbauer 正半定分解得到线性规划界；再对其系数作渐近优化，即得 Kabatyanskii–Levenshtein 指数界。]

复射影空间 $bb(P)(bb(C)^n)$ 中，对非零向量所代表的射影直线 $p,q$，令

$ cos(p,q) = frac(abs(lr(chevron.l x, y chevron.r)), norm(x) norm(y)) . $

若有限直线族中任意两条不同直线的余弦恒为同一值，则称该族等角；等价地，可取单位向量，使其非对角内积模平方恒为 $c$。射影点集的一阶矩与整个射影空间相同者称为 $1$-设计，二阶矩矩阵相同者称为 $2$-设计。

#theorem[Welch–Gerzon 界与 Zauner 猜想][对 $bb(C)^n$ 中 $m$ 个单位向量有

$ frac(m^2, n) <= sum_(i,j) abs(lr(chevron.l x_i, x_j chevron.r))^2, $

$ frac(2 m^2, n(n+1)) <= sum_(i,j) abs(lr(chevron.l x_i, x_j chevron.r))^4 . $

由此，参数 $c<1$ 的复等角配置必满足 Gerzon 界 $m<=n^2$；射影直线族亦有基数至多 $n^2$。当 $n>=2$ 且恰有 $n^2$ 条等角直线时，必有 $c=1/(n+1)$、公共余弦为 $1/sqrt(n+1)$，且不存在 $n^2+1$ 条等角直线。对 $2<=n$，一个含 $n^2$ 个向量的等角配置是复射影 $2$-设计，当且仅当 $c=1/(n+1)$。Zauner 猜想断言：对每个 $n>=1$，上述最大等角族存在；它等价于存在 $n^2$ 个单位向量具有常数内积模平方 $1/(n+1)$，也等价于存在等角复射影 $2$-设计。该猜想在 $n=1,2,3$ 无条件成立，其中三维由 Hesse 构型实现。]

#proof[关键想法是对 Gram 矩阵与秩一投影矩阵作迹计数。第一 Welch 界来自 $sum_(i,j)|lr(chevron.l x_i, x_j chevron.r)|^2=op("tr")(G^2)>=(op("tr") G)^2 / n$，四阶迹给出第二界。将秩一 Hermitian 投影置于 $n^2$ 维实线性空间中作线性相关计数，即得 Gerzon 界；最大基数情形下的等号分析迫使公共参数取 $1/(n+1)$。]

构造方面，每个素数幂 $s$ 的 $bb(C)^s$ 有 $s+1$ 组互无偏正交基；将其展平并实化，得到 $bb(R)^(2s)$ 中 $s(s+1)$ 个单位向量，互相干不超过 $1/sqrt(s)$。有限域上的稀疏多项式图像还给出 DeVore 字典：共 $s^(r+1)$ 个单位向量，坐标只取 $0$ 或 $1/sqrt(s)$。

若简单图能嵌入平面，使不同顶点距离至少 $2r$，且边恰好对应距离 $2r$，则称其为平面便士图。

#theorem[平面格与 Harborth 界][缩放至最小长度 $d$ 的平面六角格的覆盖半径为 $d/sqrt(3)$，深洞达到此值。半径 $R$ 的平面球堆积中，内隙圆半径为 $r_h(R)=(2/sqrt(3)-1)R$；任一中心边界圆周上张角至少 $pi/3$ 的闭弧都含某个半径 $r_h(R)$ 内隙圆的切点，且该角度阈值最佳。对间距至少 $1$ 的平面点集，在半径 $1/sqrt(3)$ 圆内截断的 Voronoi 胞腔面积至少为 $sqrt(3)/2$，从而平面六角格的球堆积密度为 $Delta_("lat")(2)=pi/(2sqrt(3))$。最后，$n>=1$ 个顶点的有限平面便士图满足 Harborth 界

$ abs(E(G)) <= 3n - sqrt(12n - 3), $

其整数形式取下取整。六角球图实现等号：半径为 $k$ 的六角球有 $3k^2+3k+1$ 个顶点和 $9k^2+3k$ 条边。]

== Kähler–Ricci 形式、Monge–Ampère 能量与 Hermitian–Einstein 度量

#definition[Kähler–Ricci 形式][
设 $M$ 为复维数 $n$ 的复流形，$J$ 为其复结构，$sigma$ 为 Kähler 形式。由
$ g_sigma(u,v) = sigma(u,J v) $
得到光滑 Riemann 度量，且 $J$ 关于 $g_sigma$ 平行。定义 Ricci 二形式
$ rho_sigma(u,v) = "Ric"(J u,v). $
其 de Rham 上同调类记为 $[rho_sigma] in H^2_"dR"(M, bb(R))$，而第一 Chern 类为
$ c_1(M) = frac(1, 2 pi) [rho_sigma]. $
沿双全纯映射拉回 $sigma$ 时，其 Ricci 形式与上同调类也随之拉回。
]

#theorem[Ricci 形式的闭性与自然性][
任一 Kähler 流形上，Ricci 二形式满足 $dif rho_sigma = 0$，且该形式与双全纯映射相容。
]
#proof[
关键在第二 Bianchi 恒等式。把 $g_sigma$ 的 Riemann 曲率用 $J$-不变性改写为 $rho_sigma$，再对第二 Bianchi 恒等式作迹收缩，即得闭性。双全纯映射同时保持 $g_sigma$、$J$ 与 Ricci 张量，故拉回相容；由此 $[rho_sigma]$ 与 $c_1(M)$ 得到良好定义。
]

#definition[Monge–Ampère 能量与竖直半正性][
设 $M$ 紧致无边，复维数为 $n$，$sigma$ 为闭的 $J$-不变实二形式，并令 $sigma_phi = sigma + i partial overline(partial) phi$。定义总 Monge–Ampère 体积与能量
$ V_sigma = frac(1,n!) integral_M sigma^n, quad E_sigma(phi) = frac(1,(n+1)!) sum_(j=0)^n integral_M phi sigma_phi^j and sigma^(n-j). $
相应的 Aubin 泛函记为 $I_sigma,J_sigma$，其中
$ I_sigma(phi,psi) = frac(1,n!) integral_M (phi-psi)(sigma_psi^n - sigma_phi^n). $
称子集 $C subset C^infinity(M,bb(R))$ 关于 $sigma$ 竖直半正，若当 $n>=1$ 时对 $v,phi_1,dots,phi_(n-1) in C$ 有
$ - integral_M v (i partial overline(partial) v) and sigma_(phi_1) and dots and sigma_(phi_(n-1)) >= 0, $
而在 $n=0$ 时条件自动成立。
]

由楔积展开直接得到 $E_sigma(0)=0$、$I_sigma(phi,psi)=I_sigma(psi,phi)$ 以及 $J_sigma(phi,psi)+J_sigma(psi,phi)=I_sigma(phi,psi)$；当 $sigma$ 闭时，常数平移满足 $E_sigma(phi+c)=E_sigma(phi)+c V_sigma$。

#definition[Chern 联络与 Hermitian–Einstein 度量][
设 $V -> M$ 为全纯向量丛，$h$ 为 $J$-不变的光滑 Hermitian 度量。Kähler 形式 $sigma$ 在切空间上诱导 Hermitian 内积，并给出收缩 $Lambda_sigma$。$V$ 上的复联络 $nabla$ 若与 $h$ 相容，且其 $(0,1)$ 部分等于全纯结构确定的 $overline(partial)$-算子，则称为 $(V,h)$ 的 Chern 联络；这也是复联络成为 Chern 联络的等价条件。若存在常数 $gamma$ 使
$ i Lambda_sigma F_nabla = gamma "id"_V, $
则称 $h$ 为因子 $gamma$ 的 Hermitian–Einstein 度量；若 $V$ 上存在这样的 $h$ 与 $gamma$，则称 $V$ 允许 Hermitian–Einstein 度量。
]

对闭且 $J$-不变的 $sigma$，在有序对 $(t,phi) in bb(R) times C^infinity(M,bb(R))$ 上定义阿基米德 Deligne–Bott–Chern 对称 $(n+1)$-多线性配对。其求值公式表明，当首槽取 $(0,v)$ 时，配对归结为相应的 $j=0$ 积分。

#theorem[Deligne 配对的桥接与余循环律][
设 $sigma$ 闭且 $J$-不变，则上述配对对称，其定义的能量与 Monge–Ampère 能量 $E_sigma$ 一致。对任意光滑函数 $phi,psi,v$，有精确余循环恒等式
$ E_sigma(phi)-E_sigma(psi)=E_(sigma_psi)(phi-psi) $
以及方向导数公式
$ frac(d, d t) E_sigma(phi+t v) |_(t=0) = frac(1,n!) integral_M v sigma_phi^n. $
]
#proof[
由配对在首槽取 $(0,v)$ 的求值公式，首项为积分 $frac(1,n!) integral_M v sigma_phi^n$，其余项按对称性重组后给出 $E_sigma$，从而得到桥接。对 $t mapsto phi+t v$ 逐项求导，得方向导数公式；再沿从 $psi$ 到 $phi$ 的线段积分一阶导数，即得余循环恒等式。
]

#theorem[Aubin 不等式与能量的凹性][
在竖直半正子集 $C$ 上，$I_sigma$ 非负，且满足精确的 Aubin 不等式
$ frac(1,n+1) I_sigma(phi,psi) <= J_sigma(phi,psi) <= frac(n,n+1) I_sigma(phi,psi). $
若 $C$ 还是凸集，则 $E_sigma$ 在 $C$ 上凹。当 $n<=1$ 时，全体光滑函数都关于任意 $sigma$ 竖直半正。
]
#proof[
沿线段 $phi_t=(1-t)phi+t psi$ 考察 $E_sigma$。竖直半正性恰使其二阶导数非正，故能量凹。一阶导数沿线段单调，比较端点并结合 $I_sigma,J_sigma$ 的定义，即得非负性与两边 Aubin 界。当 $n<=1$ 时，分部积分中剩余项消失，故竖直半正条件自动满足。
]

最后以黎曼球面 $hat(bb(C))$ 为例：Fubini–Study 形式是 Kähler 形式，具有严格正的总 Monge–Ampère 体积，且其能量在全体光滑函数上凹；其相反数虽闭且 $J$-不变，却不满足驯顺条件，因而不是 Kähler 形式。

== 射影接线图的胞腔分解

设 $W$ 为含有 $n$ 条仿射线的射影接线图。把每根线在横截面上的位置视为槽位；第 $t$ 个交叉事件将一段连续槽位反转，从而给出槽位双射上的区间反转。若以 $p$ 标记活动事件，则非活动步保持状态不变，删去这些步便得到压缩演化。

#lemma[活动步压缩引理][
连续区间反转是对合。只保留满足 $p$ 的事件并保持原有顺序，所得压缩演化与原来的筛选演化一致；从终态按活动事件的逆序还原，也与原过程一致。若一段事件中不含活动步，则两端的状态相同，并且该演化由初态与逐步递推唯一确定。
]
#proof[
对步数归纳。区间反转的平方为恒等，故压缩或还原时相邻两步可逐项抵消；不含活动步的区间由递推直接不变。唯一性同样来自每步递推。
]

把交叉事件与无穷远斜率作为顶点，以起始线段、事件之间的线段和无穷远线段作为几何边，便得到 $W$ 的连通一维骨架。每条边有两个方向，反向对合将二者互换。面分为顶面、底面、左右隙面以及由相邻跨隙事件围成的内隙面五类；每面的边界是一个按逆时针取向的有向边循环，跨越无穷远时取向翻转。由此得到有限多边形复形 $cal(C)(W)$，再沿同一几何边粘合两个反向边界，得到闭曲面模型 $cal(S)(W)$。

#theorem[闭曲面胞腔分解][
任意射影接线图 $W$ 的每个面至少有三条边，其边界不含重复的有向边，并且每条有向边恰属于两个面。每个顶点的链环都是圆周，故 $cal(S)(W)$ 是无边界的闭曲面模型，并实现 $W$ 的交叉伪直线配置；顶点处的直线重数与配置重数一致。该曲面非可定向，欧拉示性数为 $1$，因而是射影平面，并为任意这类伪直线配置给出射影胞腔分解。
]
#proof[
沿面边界前进时，线段与事件交替出现，而跨隙事件依次闭合缺口，所以每个面至少三条边且无重复有向边。对各面边界中的有向边作双计数，即得每条边出现两次；把各槽位的事件段首尾拼接，可见每个顶点的链环为圆周。无穷远绕行边以相同取向连接顶面与底面，故曲面非可定向；再由顶点、边、面的双计数得到欧拉示性数 $1$。
]

几何边可按所在伪直线着色：仿射线段属于相应的仿射线，无穷远线段属于无穷远线，共得 $n+1$ 条伪直线。一点的重数指经过它的伪直线数。

#proposition[伪直线圈与闭集强迫][
每条伪直线上的几何边没有自环，并且落在该线上的全部顶点组成一个连通的 $2$-正则圈。若一个非空有限顶点集 $S$ 对某族直线边的端点封闭，且 $S$ 中每个顶点至少接触其中两条边，则 $S$ 包含整条伪直线的全部顶点。因此，若同一对顶点之间有一条伪直线上的两条不同几何边，且其中一点的重数为 $2$，则另一点的重数至少为 $n$；相应的三点封闭构形将第三点的重数下界改进为 $n-1$。
]
#proof[
沿 $2$-正则圈从 $S$ 内任一点出发。由端点封闭性，每走一步仍留在 $S$；而每个顶点有两条可走的边，故有限真子集无法承载这条路径，只能遍历整个圈。重数估计正是该强迫性质在出现重边或三角闭集时的直接应用。
]

#theorem[面与对顶角结构][
在 $cal(S)(W)$ 中，每个角 $c$ 跨其出边所在的几何边有唯一对顶角 $c^*$；两次取对顶角恢复 $c$，且 $c^*$ 位于与 $c$ 不同的面，并保留出边的无序端点对。沿任意面边界的各条边分别位于互不相同的伪直线上；在每个角处，入边与出边也位于不同伪直线上。特别地，每个三角形面的三个顶点两两不同。
]
#proof[
跨同一几何边取相对边界即得对顶角，连续两次显然反转两遍而复原；闭曲面要求相邻两面不同。若某面边界上两条边属于同一伪直线，则它们围出一个非空封闭顶点集，这与槽位退出后不再返回的性质矛盾。三角形边界分属三条伪直线，其两两交点即给出三个不同顶点。
]

#example[三角见证][
三角形接线图所对应配置确实带有上述射影表面胞腔分解，因而这一分解并非空泛。
]

== 极小图、平移曲面与 Simon 的 Bernstein 定理

#definition[平移曲面][设 $f,g: bb(R) -> bb(R)$，令
$ u_(f,g)(x_0,x_1) = f(x_0)+g(x_1). $
称由
$ X_(f,g)(x_0,x_1) = (x_0,x_1,u_(f,g)(x_0,x_1)) $
给出的图曲面为平移图曲面。当 $f,g in C^2$ 时，其梯度与 Hessian 分别为
$ nabla u_(f,g)(x) = lr(( f'(x_0), g'(x_1) )), quad
  D^2 u_(f,g)(x) = mat(delim: "(", f''(x_0), 0; 0, g''(x_1)). $
高斯曲率为
$ K_(f,g)(x) = frac(f''(x_0) g''(x_1), lr((1+f'(x_0)^2+g'(x_1)^2)^2)). $]

#theorem[整极小平移图的刚性][设 $I_1,I_2 subset bb(R)$ 为非空开集，且 $f in C^2(I_1)$、$g in C^2(I_2)$。平移图曲面在 $I_1 times I_2$ 上的标量平均曲率为
$ H_(f,g)(x) =
 frac(lr((1+g'(x_1)^2) f''(x_0) + (1+f'(x_0)^2) g''(x_1)),
 lr((1+f'(x_0)^2+g'(x_1)^2)^(3/2))). $
它处处为零，当且仅当存在常数 $lambda in bb(R)$，使
$ frac(f''(x_0), 1+f'(x_0)^2) = lambda
 = -frac(g''(x_1), 1+g'(x_1)^2). $
特别地，若 $I_1=I_2=bb(R)$，则整个平移极小图必为仿射平面。]

#proof[
关键是把极小子方程除以 $(1+f'(x_0)^2)(1+g'(x_1)^2)$，从而分离变量。固定一个变量并与另一变量比较，即得常数 $lambda$。积分后有
$ op("arctan") f'(x_0) = a + lambda x_0, quad
  op("arctan") g'(x_1) = b - lambda x_1. $
当两个轮廓定义在整个实轴上时，左端有界而线性项无界，故 $lambda=0$；于是两个导数均为常数，$f,g$ 都是仿射函数。
]

#example[Scherk 极小曲面][取 $I=(-pi/2,pi/2)$、$Omega=I times I$，定义
$ u_S(x_0,x_1) = ln(cos x_0) - ln(cos x_1). $
在 $Omega$ 上，$f(t)=ln(cos t)$ 与 $g(t)=-ln(cos t)$ 分别满足 $f''=-(1+f'^2)$ 和 $g''=1+g'^2$，代入上式得 $H_(f,g)=0$，但 $u_S$ 不是仿射函数。故 Scherk 第一极小曲面给出有界定义域上的非平凡极小图，说明整性假设不可删去。]

在一般的极小曲率型方程中，证明需要先控制水平集的正则性。

#proposition[正则水平集边界][设 $v: bb(C) -> bb(R)$ 光滑且 $v(0)=0$，记 $F$ 为相应的平方外蕴距离。由 Morse–Sard 定理，几乎所有半径 $r>0$ 都是外蕴距离的正则值。对这些 $r$，原点所在连通分支的边界是有限条互不相交的光滑、周期、正则简单闭曲线；它们都是哈密顿切场 $I nabla F$ 的积分曲线，其左法向 $-nabla F$ 指向该分支内部。]

#theorem[Simon 极小曲率型 Bernstein 定理][设 $C in bb(R)$，并设 $A$ 是 $bb(R)^2$ 上的 $C$-极小曲率型系数张量，其主部受图曲面逆度量的一致椭圆夹逼。若 $u in C^2(bb(R)^2)$ 是拟线性方程
$ L_A u := sum_(i=1)^2 sum_(j=1)^2
 A_(i j)(x,u,nabla u) partial_i partial_j u = 0 $
的整解，则 $u$ 必为全局仿射函数 $u(x)=a+chevron.l c, x chevron.r$。]

#proof[
证明以正则水平集边界的围道积分为起点，用余面积平均得到面积与曲率之间的 Gauss–Bonnet 型估计；再以截断光滑逼近把估计用于 $C^2$ 解，并借助对数 Caccioppoli 不等式控制曲率集中。若解不是仿射的，则会同时出现超指数的面积密度增长与 Gauss 映射能量在二次面积尺度下趋于零，二者矛盾。因此 $D^2 u$ 必须处处为零。
]

#corollary[推论与变体][上述整解满足 $nabla u(x)=nabla u(0)$、$D^2u=0$，其上法向与 Gauss 映射为常值，图全测地且是仿射平面；在任意正交标架倾斜后，图仍落在一张平面内。处处非零的标量倍乘及逆倍乘不改变刚性；受正二次型夹逼的对称系数张量，以及图逆度量的秩一正扰动，也同样只容许仿射整解。当 $C=0$ 时即 Nitsche–Jörgens–Bernstein 定理；一维定义域上则对任意 $C$ 直接成立。]

== 伪黎曼流形上的 Weyl 分解与低维消失

设 $M$ 为光滑流形，$g$ 为非退化对称双线性形式，$nabla$ 为与 $g$ 相容的联络。记 $n=dim T_x M$，曲率张量 $R$，并令
$ op("Rm")(u,v,w,z)=g_x(R_x(u,v)w,z). $
其度量迹给出 Ricci 张量 $op("Ric")$，再取迹得标量曲率 $op("Scal")$。当 $n != 2$ 时定义 Schouten 张量
$ P = frac(1, n-2) lr(( op("Ric") - frac(op("Scal"), 2(n-1)) g )), $
当 $n=2$ 时约定 $P=0$。令 $B dot.o g$ 表示双线性形式 $B$ 与 $g$ 的 Kulkarni–Nomizu 乘积，则 Weyl 张量定义为
$ W = op("Rm") - P dot.o g. $
相对单位向量 $u$，其电部分为 $E_u(y,z)=W(u,y,z,u)$。

#definition[Schouten 张量与 Weyl 张量][
以上 $P$ 与 $W$ 分别称为 $g$ 关于 $nabla$ 的 Schouten 张量与 Weyl 共形曲率张量；在 $n != 2$ 时，它们分解曲率张量并刻画其共形部分。度量相容且无挠时，降指标曲率张量对前、后两对变元分别反对称，并在交换两对变元时不变；Weyl 张量满足相应的对称性及第一 Bianchi 恒等式。
]

对任意四线性形式 $T$，记 $op("ric")_g(T)$ 为 $T$ 在第一、第四变元上对 $g$ 的度量迹。下面的恒等式是 Weyl 分解的计算核心。

#lemma[Kulkarni–Nomizu 收缩恒等式][
设 $g$ 为对称非退化双线性形式，$B$ 为双线性形式，且 $n=dim V$。则
$ op("ric")_g(B dot.o g) = (n-2) B + op("tr")_g(B) g. $
特别地，当基域特征为零且 $n >= 3$ 时，映射 $B |-> B dot.o g$ 是单射；因此 $B dot.o g = 0$ 蕴含 $B=0$。
]

由上述恒等式，在 $n != 2$ 时 Schouten 张量与 Weyl 张量满足基本的分解关系。

#proposition[Weyl 张量的基本性质][
设 $n != 2$。则
$ op("tr")_g(P) = frac(op("Scal"), 2(n-1)), quad op("Ric") = (n-2)P + op("tr")_g(P) g, $
并且 $W$ 关于 $g$ 的 Ricci 收缩为零：
$ op("ric")_g(W)=0. $
在任意伪正交基 $(b_i)$ 中，这等价于 $sum_i epsilon_i W(b_i,u,v,b_i)=0$，其中 $g(b_i,b_j)=epsilon_i delta_(i j)$ 且 $epsilon_i^2=1$。此外，在 $n >= 3$ 时，常曲率点
$ R(w,u)v = kappa lr(( g(u,v)w - g(w,v)u )) $
的 Schouten 张量为 $P=frac(kappa,2)g$，从而 $W=0$。
]

三维情形可由带符号的度量迹消失得到：若四线性形式 $T$ 对首、末两对变元反对称，并在伪正交基下满足 $sum_i epsilon_i T(b_i,y,z,b_i)=0$，则 $T=0$。这给出以下低维消失定理。

#theorem[三维与四维 Weyl 消失][
在三维流形上，任意度量相容联络的 Weyl 张量恒为零，因而其曲率张量满足
$ op("Rm") = P dot.o g. $
在四维流形上，若联络度量相容且无挠，并且存在非零向量 $v$ 满足 $g_x(v,v) != 0$ 及
$ W_x(v,u,w,z)=0 quad (forall u,w,z), $
则 $W_x=0$。
]

#proof[
三维时取伪正交基 $(b_i)$，此时对 $W=op("Rm")-P dot.o g$ 的加权收缩恰为 $op("ric")_g(W)$，由基本性质它为零；对首、末变元的反对称性使上述三维加权迹消失引理适用，故 $W=0$，并立即得到 $op("Rm")=P dot.o g$。四维时把非零非零向量 $v$ 扩充为伪正交基，$W(v,dot.op,dot.op,dot.op)=0$ 与 Weyl 张量的迹自由性及成对对称性共同迫使其余全部分量消失，故 $W_x=0$。
]

在四维洛伦兹情形，Weyl 张量的特殊退化给出 Petrov 分类中的极端类型。

#definition[Petrov N 型][
设 $dim M=4$ 且 $g$ 为洛伦兹度规。若在点 $x$ 有 $W_x != 0$，并存在非零向量 $k$ 满足 $g_x(k,k)=0$ 以及
$ W_x(k,u,v,w)=0 quad (forall u,v,w), $
则称 $(g,nabla)$ 在 $x$ 为 Petrov N 型，称 $k$ 为该点的四重主零方向。若每一点均为 Petrov N 型，则称其在 $M$ 上处处为 Petrov N 型。当 $nabla$ 度量相容且无挠时，Petrov N 型点的主零方向在相差非零常数倍的意义下唯一。
]

#example[四维 Brinkmann pp-波][
四维平直 Minkowski 时空的 Weyl 张量为零，因而处处不是 Petrov N 型。与之相对，在 $bb(R)^4$ 上取 profile $H(x)=(x_2)^2-(x_3)^2$ 的四维 Brinkmann pp-波度规，它是处处具有洛伦兹签名 $(3,1)$ 的 Ricci 平坦度规。其 Weyl 张量精确为
$ W(u,v,w,z)=(u_0 v_2-u_2 v_0)(w_0 z_2-w_2 z_0)-(u_0 v_3-u_3 v_0)(w_0 z_3-w_3 z_0). $
取标准坐标向量 $e_0,e_1,e_2,e_3$，有 $W(e_0,e_2,e_2,e_0)=-1 != 0$，故 $W$ 处处非零；而沿主零方向 $e_1$ 的四重收缩恒为零，因此该时空处处为 Petrov N 型。
]

== 伪黎曼共形曲率与洛伦兹时空

设 $(M,g)$ 为 $n$ 维光滑伪黎曼流形，符号任意。记 $R(u,v,w,z)=g(R(u,v)w,z)$，$"Ric"$ 与 $"Scal"$ 分别为 Ricci 与数量曲率。

#definition[度量曲率与代数 Weyl 张量][
对双线性形式 $B$，定义无迹部分
$ B_"tf" = B - frac("tr"_g B, n) g . $
称四线性形式 $W$ 为代数 Weyl 张量，若它关于前两变量与后两变量分别反对称，交换变量对时对称，满足第一 Bianchi 恒等式，且关于 $g$ 无迹。当 $n != 2$ 时，令
$ P = frac(1, n-2) lr( "Ric" - frac("Scal", 2(n-1)) g ), quad W = R - P dot.o g , $
$ "Cot"(u,v,w) = (nabla_w P)(u,v) - (nabla_v P)(u,w) , $
分别称为 Schouten 张量、Weyl 曲率张量与 Cotton 张量；每点处的 $W$ 是代数 Weyl 张量。这里 $dot.o$ 表示 Kulkarni–Nomizu 积。若对某常数 $a$ 有 $"Ric"=a g$，则称 $g$ 为 Einstein 度量。
]

#theorem[四维 Lanczos 恒等式与 Weyl 散度][
设 $W$ 为代数 Weyl 张量。以 $Q_g(W)$ 记对 $W$ 的后三指标与首指标缩并所得的双线性形式，以 $abs(W)_g^2$ 记其 $g$-迹。若 $n=4$，则
$ Q_g(W) = frac(1, 4) abs(W)_g^2 g . $
该恒等式在五维失效：五维 Minkowski 空间存在满足第一 Bianchi 恒等式的代数 Weyl 张量，其二次标量非零而上述比例关系不成立。对流形上的 Weyl 张量，四维时同样有上述恒等式，并且
$ sum_i (nabla_(b_i) W)(d_i, u, v, w) = "Cot"(u, v, w) , $
其中 $(b_i)$ 为任意有限基，$(d_i)$ 为其 $g$-对偶基。特别地，在 $n in.not lr(\{2, 3\})$ 时，若 $W$ 在一点的邻域内恒为零，则该点 Cotton 张量为零；Einstein 度量的 Cotton 张量恒为零。
]

#proof[
关键是在一点取 $g$-伪正交基并展开缩并。四维时，Weyl 张量的反对称性、变量对对称性与无迹条件使中间项成对抵消，余下部分正比于 $g$，比例系数由取度量迹确定。五维多出一个独立分量，循环和不再完全抵消，故出现反例。收缩恒等式由第二 Bianchi 恒等式及 $W=R-P dot.o g$ 直接求和得到；若 $W$ 在邻域为零，其协变导数在该点为零，于是 Cotton 张量为零。
]

对 $1$-形式场 $eta$，令
$ Gamma_g(eta)(y,v) = eta(v)y + eta(y)v - g(y,v) eta^g , quad nabla^eta_v Y = nabla^g_v Y - Gamma_g(eta)(Y,v) , $
其中 $eta^g$ 为经 $g$ 提升所得的向量。则 $nabla^eta$ 无挠并满足 $(nabla^eta_v g)(u,w)=2 eta(v)g(u,w)$。对光滑正函数 $Theta$，令 $g=Theta^2 g_0$，并记 $Upsilon=Theta^(-1) dif Theta$。

#theorem[共形变换律][
若 $g=Theta^2 g_0$ 且 $Upsilon=Theta^(-1) dif Theta$，则 $nabla^Upsilon$ 是 $g_0$ 的 Levi-Civita 联络。当 $n>=3$ 时，
$ P_g(u,v) = P_(g_0)(u,v) - Upsilon(u)Upsilon(v) + frac(1,2) abs(Upsilon)_g^2 g(u,v) - (nabla^g_v Upsilon)(u) . $
当 $n != 2$ 时，$W_g = Theta^2 W_(g_0)$，$(1,3)$ 型 Weyl 自同态在此变换下不变，且
$ abs(W_(g_0))^2 = Theta^4 abs(W_g)_g^2 . $
Cotton 张量满足
$ "Cot"_(g_0)(a,e,b) = "Cot"_g(a,e,b) - W_g(a, Upsilon^g, b, e) . $
在四维且 $abs(W_g)_g^2 != 0$ 的点，由 $W_g$ 与 $"Cot"_g$ 构造的 Gover–Nurowski $1$-形式给出局部共形于 Einstein 度量的判别条件。
]

对实参数 $a,b$，在 $bb(R)^4$ 上取
$ g_(a,b) = -e^(-2 a x_1) dif x_0^2 + dif x_1^2 + e^(-2 b x_3) dif x_2^2 + dif x_3^2 . $
该度量的数量曲率为 $-2(a^2+b^2)$，二次 Weyl 标量为 $frac(4 (a^2+b^2)^2, 3)$，Ricci 与 Schouten 张量均平行，Cotton 张量为零；它是 Einstein 度量当且仅当 $a^2=b^2$。当 $a=b=1$ 时得到弯曲的四维洛伦兹 Einstein 时空。

#definition[Einstein 方程与能量条件][
定义 Einstein 张量
$ G = "Ric" - frac(1,2) "Scal" g . $
带宇宙常数 $Lambda$ 与应力-能量张量 $T$ 的 Einstein 方程为 $G + Lambda g = T$；$T=0$ 时为真空方程。对任意类光 $k$，条件 $T(k,k)>=0$ 称为零能量条件；对任意类时 $u$，条件 $T(u,u)>=0$ 称为弱能量条件；条件
$ T(u,u) - frac("tr"_g T, n-2) g(u,u) >= 0 $
对一切类时 $u$ 成立称为强能量条件。主能量条件要求由 $T$ 经 $g$ 提升所得的向量 $-T^g(u)$ 对所有未来指向因果向量 $u$ 保持零或未来指向。将 $T$ 换为 $"Ric"$ 即得零收敛条件与类时收敛条件。
]

#theorem[Einstein 方程的基本推论][
恒有
$ "tr"_g G = lr(1 - frac(n, 2)) "Scal" , quad "div"_g G = 0 . $
因此任何解 $G+Lambda g=T$ 自动满足 $"div"_g T=0$。当 $n != 2$ 时，场方程等价于
$ "Ric" = T - frac("tr"_g T, n-2) g + frac(2 Lambda, n-2) g , $
从而真空方程等价于 $g$ 为 Einstein 度量，比例常数为 $frac(2 Lambda, n-2)$。若满足零能量条件，则对任意 $Lambda$ 都有零收敛条件；当 $Lambda=0$ 且 $n != 2$ 时，强能量条件与类时收敛条件等价。此外，若 $n != 2$ 且 $"Ric"=a g$ 在整个预连通流形上成立，则 $a$ 为常数。
]

若 Killing 场 $xi$ 在某点 $x$ 类光且 $(nabla_xi xi)(x)=kappa xi(x)$，则称 $x$ 为表面重力 $kappa$ 的 Killing 视界点。

在时间定向洛伦兹流形上，无闭合未来类时曲线称为时序性；未来与过去时序集均为单射称为区分性；每点邻域内不存在返回的未来因果曲线称为强因果性。对无边界 Hausdorff 流形，存在连续时间函数蕴含强因果性，且
$ "强因果" => "区分" => "时序" , quad "因果" => "时序" . $
未来 Cauchy 视界 $H^+(S)$ 是非时序集。以未来因果曲线长度的上确界定义时间分离 $d(x,y)$，则 $d(x,y)>0$ 当且仅当 $x$ 时序先于 $y$，且 $d$ 满足洛伦兹反向三角不等式；二维 Minkowski 时空强因果。

== 平面波前、尖点分类与弱 Finsler 度量

本节先讨论平面曲线芽的局部光滑 $cal(A)$-等价与尖点分类，再述三维波前及其曲率结构，最后给出扩展弱度量、Minkowski 泛函与 Funk 弱度量。

#definition[曲线芽与尖点][
设 $gamma_1,gamma_2:bb(R)->bb(R)^2$ 分别在 $t_1,t_2$ 连续。若存在源空间与目标空间中的局部光滑微分同胚，将 $(t_1,gamma_1(t_1))$ 送到 $(t_2,gamma_2(t_2))$，并在邻域内把 $gamma_1$ 变为 $gamma_2$，则称两曲线芽局部光滑 $cal(A)$-等价。对 $1<=i<j$，称 $gamma$ 在 $t_0$ 为 $(i,j)$-尖点，若它等价于模型曲线 $t -> (t^i,t^j)$ 在 $0$ 处的芽；记该模型为 $bold c_(i,j)$。
]

#definition[Legendre 曲线与波前][
设 $I subset bb(R)$ 为非平凡凸区间，$gamma,nu:I->bb(R)^2$ 光滑且 $norm(nu(t))=1$。若 $lr(chevron.l gamma'(t), nu(t) chevron.r)=0$ 对所有 $t in I$ 成立，则称 $(gamma,nu)$ 为 $I$ 上的光滑 Legendre 曲线；若 $nu$ 可光滑选取，则称 $gamma$ 为 frontal。令 $mu(t)=J nu(t)$，其中 $J$ 为逆时针旋转 $pi/2$，并记第一 Legendre 曲率分量 $ell(t)=lr(chevron.l nu'(t), mu(t) chevron.r)$；第二分量记为 $beta$，当 $gamma$ 正则时满足 $abs(beta(t))=norm(gamma'(t))$。

在三维情形，设 $U subset bb(R)^2$ 为开集，$f,nu:U->bb(R)^3$ 光滑，$norm(nu(q))=1$，且 $nu$ 与 $f$ 的两个坐标切向量正交，称 $(f,nu)$ 为光滑 frontal。令 $lambda(q)=op("det")(f_u(q),f_v(q),nu(q))$。若 Legendrian 提升 $q -> (f(q),nu(q))$ 处处为浸入，即 $f$ 与 $nu$ 的微分没有公共非零核向量，则称其为波前。$lambda$ 的零集为奇点集；若 $lambda(q)=0$ 且 $lambda$ 在该点的微分非零，则奇点非退化。局部等价于标准折叠、燕尾、尖棱或燕尾波前模型的曲面芽，分别称为相应奇点。定向正则 frontal 的第一、第二基本形式给出形状矩阵 $S$，并置 $H=frac(1,2)op("tr") S$、$K=op("det") S$。切向活动标架可定义相对基本形式与相对曲率，在正则点退化为通常曲率。平行波前 $f+t nu$ 的奇点集称为焦点集；在正则点，其元素为 $f(p)+k^(-1)nu(p)$，其中 $k$ 取 $S$ 的非零特征值。
]

#theorem[平面尖点的有限阶判别][
连续曲线芽 $(f,t_0)$ 局部光滑 $cal(A)$-等价于 $(t^2,t^3)$ 当且仅当 $f$ 在 $t_0$ 光滑，$f'(t_0)=0$，$f''(t_0)!=0$，且 $op("det")(f''(t_0),f'''(t_0))!=0$。对 $(3,4)$、$(3,5)$ 与 $(2,5)$ 型，等价性同样由相应阶导数的消失条件与非零横截行列式刻画；这四种类型两两互斥。对于 $(4,5)$ 型，$C^1$ 分类仅需 $f'=f''=f'''=0$ 及 $op("det")(f^((4)),f^((5)))!=0$，而光滑分类还须考察相对七阶不变量，从而分为 $(t^4,t^5)$ 以及七阶项分别为正、负的三型。

Legendre 曲率给出相应判别：$3/2$ 与 $5/2$ 尖点分别由 $beta,ell$ 及其各阶导数的消失与非消失刻画；不同 $(2,3)$、$(2,5)$、$(3,4)$、$(3,5)$ 型在 Legendre 曲线上两两互斥。
]

#proof[
关键是先用源变量重参数化消去低阶项，再用目标空间的局部微分同胚将前两个非零导数向量化为标准基。相应阶数的消失条件保证各阶项按预期消失，而非零行列式保证两个主导向量线性无关；$(4,5)$ 情形余下的七阶模量由相对七阶不变量区分。由此得到上述有限阶判别与三种光滑标准形。
]

#definition[扩展弱度量、Minkowski 泛函与 Funk 度量][
设 $X$ 非空，$delta:X times X -> bb(R)_{>= 0}^infinity$。若 $delta(x,x)=0$ 且 $delta(x,z)<=delta(x,y)+delta(y,z)$，称 $delta$ 为扩展弱度量；它不要求对称性或分离性。对凸集 $Omega subset E$、基点 $x in E$ 与方向 $xi$，定义径向延伸 $r_Omega(x,xi)$ 为所有满足 $t>=0$ 且 $x+t xi in Omega$ 的 $t$ 的上确界，并置 Minkowski 泛函 $mu_{Omega,x}(xi)=r_Omega(x,xi)^(-1)$。

当 $Omega$ 为开凸集且 $x,y in Omega$ 时，令 $a^+(x,y)$ 为射线 $x+t(y-x)$ 离开 $Omega$ 的边界点，定义 Funk 弱度量
$ F_Omega(x,y)=log(frac(norm(x-a^+(x,y)), norm(y-a^+(x,y)))) $
（当射线留在 $Omega$ 内或 $x=y$ 时取 $0$）。它也可写成 $F_Omega(x,y)=-log(1-mu_{Omega,x}(y-x))$，反向公式为 $F_Omega(y,x)=log(1+mu_{Omega,x}(x-y))$。
]

#theorem[弱度量与 Funk 度量的性质][
若 $Omega$ 为含原点的凸集，则由 $mu_{Omega,0}$ 定义的 Minkowski 度量是扩展弱度量；其对称性等价于 $-Omega=Omega$，弱分离性等价于 $Omega$ 不含整条直线；在有限维情形，它处处有限等价于原点属于 $Omega$ 的内部，强分离等价于 $Omega$ 有界。开凸域上的 Funk 度量满足定向三角不等式，因而给出扩展弱度量；在有界开凸域上，其前向拓扑与欧氏子空间拓扑一致。当点列趋向边界时，前向 Funk 距离趋于无穷，而反向距离保持局部有界。对开凸集 $Omega_1,Omega_2$，有
$ F_{Omega_1 inter Omega_2}(x,y)=max(F_{Omega_1}(x,y),F_{Omega_2}(x,y)) $
（$x,y in Omega_1 inter Omega_2$）。在上半平面 $H^+=lr(\{x in bb(R)^2 | x_1>0\})$ 上，$F_(H^+)(x,y)=max(log(x_1/y_1),0)$，故其 Funk 扩展度量不对称且不强分离。
]

== 三维球面上的 Dirac 算子、谱分类与权分解

#definition[左不变标架流与微分 Dirac 算子][
设
$ S^3 = lr(\{ z in bb(C)^2 | norm(z) = 1 \}) $
为复二维欧氏空间中的单位球面，并赋予未归一化的球面测度。取三个左不变正交标架流 $Phi_0,Phi_1,Phi_2$，其中
$ Phi_0(t)(z_1,z_2) = lr(upright(e)^(i t) z_1, upright(e)^(-i t) z_2), $
$ Phi_1(t)(z_1,z_2) = lr(cos t\, z_1 - sin t\, z_2, sin t\, z_1 + cos t\, z_2). $
对旋量场 $psi=(psi_1,psi_2)$，以 $delta_a psi$ 记沿 $Phi_a$ 的零时刻导数，并定义零平移微分算子
$ D_0 psi = mat(delim: "(", -i delta_0 psi_1 - i delta_1 psi_2 + delta_2 psi_2; -i delta_1 psi_1 - delta_2 psi_1 + i delta_0 psi_2). $
圆 Dirac 算子为 $D = D_0 + frac(3, 2) I$。
]

#theorem[形式对称性][
对 $S^3$ 上足够光滑的旋量场 $psi,phi.alt$，有
$ integral_(S^3) lr(chevron.l D psi, phi chevron.r) dif S = integral_(S^3) lr(chevron.l psi, D phi chevron.r) dif S . $
]
#proof[
三个标架流保持球面测度，分部积分时边界项消失；一阶部分 $D_0$ 在形式 $L^2$ 内积下反对称，而乘以 $frac(3,2)$ 的零阶项对称，故得所述等式。
]

为得到代数实现，令
$ cal(P) = bb(C) lr([z_1,z_2,w_1,w_2]), $
并考虑多项式旋量空间 $cal(P)^2$。记 $E$ 为总次数算子，$r^2=z_1 w_1+z_2 w_2$，$Delta_(bb(C))$ 为复拉普拉斯。由三个标架流导出的多项式算子记为 $cal(D)_0$，并置 $cal(D)=cal(D)_0+frac(3,2)I$。

#theorem[平方恒等式][
对任意多项式旋量 $(p_1,p_2) in cal(P)^2$，
$ (cal(D)_0 + 1)^2 (p_1,p_2) = lr( ((E+1)^2 p_1 - 4 r^2 Delta_(bb(C)) p_1, (E+1)^2 p_2 - 4 r^2 Delta_(bb(C)) p_2) ). $
]
#proof[
在各单项式上直接作用并合并同次项；$cal(D)_0$ 的对角与升、降部分平方后，混合项相消，余下 $(E+1)^2$ 与 $-4r^2 Delta_(bb(C))$ 两项。
]

记 $H_(j,k) subset cal(P)$ 为双次数 $(j,k)$ 的双调和多项式空间，则对应的双调和旋量空间为 $H_(j,k) times H_(j,k)$。将多项式限制到 $S^3$ 得到球面赋值，其像包含于连续旋量场空间。

#definition[环面作用与特征空间][
对 $(u,v) in S^1 times S^1$，令其在 $S^3$ 上按
$ (z_1,z_2) |-> (u^(-2) z_1, v^(-2) z_2) $
作用，并在旋量场上置
$ (T_(u,v) psi)(z_1,z_2) = lr( (u^(-1) v) psi_1(u^(-2) z_1, v^(-2) z_2), (u v^(-1)) psi_2(u^(-2) z_1, v^(-2) z_2) ). $
对偶地得到多项式空间上的环面作用，它与 $cal(D)$ 交换。对 $k>=0$，令 $E_k^+$ 与 $E_k^-$ 分别为多项式上特征值 $k+frac(3,2)$ 与 $-(k+frac(3,2))$ 的特征子空间，其中正支由所有 $p+q=k$ 的双调和旋量空间与特征方程的交生成；其在球面赋值下的像记为 $cal(E)_k^+$ 与 $cal(E)_k^-$。
]

#theorem[特征向量的完备分类][
$S^3$ 上微分算子 $D$ 的任一 $C^1$ 特征向量都属于某个 $cal(E)_k^+$ 或 $cal(E)_k^-$，其中 $k>=0$；相应地，其特征值必为 $k+frac(3,2)$ 或 $-(k+frac(3,2))$。
]
#proof[
先由形式对称性分离不同特征值，再利用平方恒等式给出的双调和正交性确定特征向量所在的双调和次数。该次数唯一确定 $k$ 以及正、负特征值分支，合并所有球面双调和像即得完备分类。
]

对 $(c_1,c_2) in bb(Z)^2$，以 $cal(P)_((c_1,c_2))$ 记 $cal(P)$ 中按环面特征变换的权空间，并以 $cal(S)_((a_1,a_2))$ 记多项式旋量中的自旋权空间。

#theorem[权重数与内直和分解][
在 $H_(j,k)$ 中，任一权 $(2m_1,2m_2)$ 的重数恒为 $0$ 或 $1$。在每个 $E_k^+$ 及 $E_k^-$ 中，任一自旋权 $(a_1,a_2)$ 的重数也恒为 $0$ 或 $1$；并且两个特征空间均按其权空间分解为内直和。
]
#proof[
环面作用可对角化且与 $cal(D)$ 交换，故特征子空间保持权分解。在每个权空间内，双调和条件至多留下一个独立方向，因而重数只能是 $0$ 或 $1$。
]

== 莫尔斯时空的锥结构、因果性与梯度流

设 $M$ 为可能带边的光滑流形，$g$ 为其黎曼度量。若光滑函数 $f: M -> bb(R)$ 的全部临界点都位于内部且非退化，则称 $f$ 为无边界莫尔斯函数。临界点 $x$ 的莫尔斯余指标定义为 $-f$ 在 $x$ 处的莫尔斯指标。以下固定权参数 $ζ > 1$，并记 $∇ f$ 为 $f$ 的黎曼梯度。

#definition[莫尔斯--洛伦兹形式][记正则轨迹
$ U_f = lr(\{ x in op("int") M | upright("d")f_x != 0 \}). $
对 $x in U_f$，定义对称双线性形式
$ q_(f,ζ,x)(v,w) = norm(∇ f(x))^2 g_x(v,w) - ζ upright("d")f_x(v) upright("d")f_x(w). $
若 $q_(f,ζ,x)(v,v) < 0$，则称 $v$ 为莫尔斯类时的；若此外还有 $upright("d")f_x(v) > 0$，则称 $v$ 为莫尔斯未来类时的，反向不等式给出过去类时向量。]

#theorem[正则轨迹上的洛伦兹结构][设 $M$ 的维数为 $n$。若 $ζ > 1$，则 $q_(f,ζ)$ 在 $U_f$ 上限制为一个光滑、非退化的黎曼--洛伦兹度量，其符号差为 $(n-1,1)$。梯度 $∇ f$ 诱导 $U_f$ 上一个典范的未来时间定向，且该定向下的未来类时向量恰为上述莫尔斯未来类时向量。]
#proof[取 $ρ = norm(∇ f(x))^2 > 0$ 及单位向量 $e = ρ^(-1/2) ∇ f(x)$。在 $upright("d")f_x = 0$ 的正交补上，$q_(f,ζ,x)$ 等于正定的 $ρ g_x$；而
$ q_(f,ζ,x)(e,e) = ρ(1-ζ) < 0. $
故正交分解给出符号差 $(n-1,1)$，光滑性与非退化性也由 $ρ>0$ 立得。又因 $q_(f,ζ,x)(∇ f(x),∇ f(x)) < 0$ 且 $upright("d")f_x(∇ f(x))>0$，以 $∇ f$ 指向未来即得所述时间定向；连续变形保持锥的两个分支，从而类时向量的未来判别与定义一致。]

基本局部模型由对角二次函数 $frac(1,2) sum_i a_i z_i^2$ 及其在平坦闭球上的拉回给出。以下把带有 $q_(f,ζ)$ 的 $(M,f)$ 简称为莫尔斯时空。

#definition[破碎莫尔斯因果序][称曲线 $γ: [a,b] -> M$ 为莫尔斯未来类时弧，若 $a<b$，$γ$ 在 $[a,b]$ 上连续、在 $(a,b)$ 上光滑，且其内部速度处处为莫尔斯未来类时向量；过去类时弧由反向条件定义。若存在 $[a,b]$ 的有限严格分划，使 $γ$ 在每一子区间上都是未来类时弧，则称其为分段莫尔斯未来类时曲线。定义 $I^+(x)$ 为所有可由有限条首尾相接的未来类时弧从 $x$ 到达的点，$I^-(x)$ 为过去对应物。]

若 $I^+$ 与 $I^-$ 分别在点上单射，则称该时空为区分型。若对任意 $q$ 与紧集 $K$，只要 $K$ 不交于 $I^+(q)$ 的闭包，就存在 $q$ 的邻域 $U$，使 $K$ 与所有 $p in U$ 的 $I^+(p)$ 的闭包不交；过去情形亦然，则称为外连续型。若在 $I^-(q)$ 非空时
$ I^+(q) = op("int") \{ x | I^-(q) subset.eq I^-(x) \}, $
且过去情形对称成立，则称为逼近型。若
$ I^+(p) subset.eq I^+(q) <==> I^-(q) subset.eq I^-(p) $
对任意 $p,q$ 成立，则称为反射型。区分且外连续称为因果连续。每个内部正则点的任意邻域都与该点的未来集相交。

#theorem[因果连续性的判别与反例][设 $I^+$ 与 $I^-$ 如上。若 $I^+(p) subset.eq I^+(q)$，存在 $r in I^-(q)$ 不属于 $I^-(p)$ 的闭包，且 $p$ 的任意邻域都含有 $I^+(p)$ 中的点，则外连续性失效。在无边光滑流形的正则点处，外连续性蕴含相应的反射关系。在 $bb(R)$ 上取 $f(t)=t$ 时，所得莫尔斯时空对每个 $ζ>1$ 都是因果连续的。狭缝平面
$ bb(R)^2 without ((-infinity,0] times \{0\}) $
则同时否定外连续性、因果连续性、逼近性与反射性。]
#proof[非反射见证使过去集的闭包无法在 $p$ 附近与 $r$ 一致分离，故破坏外连续性。正则点附近的局部莫尔斯弧给出对两类因果集的双向控制，从而把未来的包含关系互推为过去的包含关系。实直线上的未来集是区间，区间交换性直接给出因果连续性；狭缝平面则在缝隙端点处使闭包失配，故各项相应性质均不成立。]

#definition[洛伦兹弧长与归一化梯度场][对曲线 $γ$ 定义其莫尔斯洛伦兹弧长
$ L_(f,ζ)(γ) = integral_a^b sqrt(-q_(f,ζ,γ(t))(γ'(t),γ'(t))) dif t. $
在 $U_f$ 上定义归一化梯度场
$ X(x) = norm(∇ f(x))^(-2) ∇ f(x), $
它满足 $upright("d")f_x(X(x)) = 1$。]

#theorem[弧长上界与测地性][任意分段莫尔斯未来类时曲线都满足
$ L_(f,ζ)(γ) <= sqrt(ζ-1) lr((f(γ(b)) - f(γ(a)))), $
此界对单段未来类时弧亦为锐界；等号成立当且仅当速度几乎处处是 $∇ f$ 的非负倍数。另一方面，在 $U_f$ 上有 $(∇_X X)(x)=0$，故任何速度满足 $γ'(t)=X(γ(t))$ 的分片 $C^2$ 曲线都是莫尔斯--洛伦兹度量下的类时测地线；$X$ 的每条积分曲线自动光滑并具有同样性质。]
#proof[令 $ρ=norm(∇ f)^2$、$e=ρ^(-1/2)∇ f$，将未来类时速度写成 $v=s e+w$，其中 $w$ 与 $e$ 关于 $g$ 正交。于是
$ q_(f,ζ,x)(v,v)=ρ((1-ζ)s^2+norm(w)_g^2), wide upright("d")f_x(v)=√ρ s. $
由 $q_(f,ζ,x)(v,v)<0$ 得 $norm(w)_g^2 < (ζ-1)s^2$，故
$ sqrt(-q_(f,ζ,x)(v,v)) <= sqrt(ζ-1) upright("d")f_x(v). $
沿各子弧积分并望远镜求和即得弧长上界；等号要求 $w=0$ 几乎处处，即速度为 $∇ f$ 的正倍数。最后，由列维--奇维塔联络的无挠性与度量相容性展开 $(∇_X X,Y)$，结合 $upright("d")f(X)=1$，可得 $(∇_X X)=0$，于是积分曲线的加速度为零，从而是类时测地线。]

== 树度量、四点条件与一致凸双组合

设 $X$ 为度量空间，$sigma$ 为其锥形测地双组合：对任意 $x,y in X$，映射 $t |-> sigma(x,y,t)$ 给出从 $x$ 到 $y$ 的匀速极小测地线段，并具有锥性。

#definition[一致凸模][
称 $sigma$ 关于模 $eta : (0, infinity) times (0, 2] -> (0, infinity)$ 一致凸，如果对任意 $r>0$、$epsilon in (0,2]$ 及 $x,y,a in X$，当
$ d(x,a) <= r, quad d(y,a) <= r, quad r epsilon <= d(x,y), $
时有
$ d(sigma(x,y,1/2),a) <= (1-eta(r,epsilon)) r. $
]

#theorem[一致凸双组合的基本性质][
上述定义与标准的一致凸性等价；把任意模截断为 $min(eta,1)$ 即可得到有界模。若存在这样的模，则对每个 $t in [0,1]$，度量 $t$-比点至多一个。每条从 $x$ 到 $y$ 的匀速极小测地线段都与 $sigma(x,y,dot.op)$ 在 $[0,1]$ 上重合，故端点相同的极小测地线唯一，空间因而是 Busemann 空间。此外有左半段重参数与反向公式
$ sigma(x,y,t)=sigma(x,sigma(x,y,1/2),2t) quad (0 <= t <= 1/2), $
$ sigma(x,y,t)=sigma(y,x,1-t) quad (0 <= t <= 1), $
并且对任意 $t in [0,1]$ 也有相应的凸组合模估计。
]

#proof[
关键是把中点收缩估计施于同一中心，并反复比较两条曲线。中点情形经二分递推控制所有比例 $t$，从而排除两个不同的 $t$-比点；将极小测地线与双组合曲线在中点处比较，任何偏离都会违反严格收缩。重参数、反向对称及 Busemann 性质随即由唯一性得到。
]

一致凸实半赋范空间上的标准仿射双组合是一致凸的；任意 $"CAT"(0)$ 空间的标准测地双组合也可取与 $r$ 无关的模 $eta(r,epsilon)=1-sqrt(1-epsilon^2/4)$。双曲平面同样如此，且不能等距等同于任何实赋范线性空间。相反，$ell^1$ 平面中度量中点不唯一，故其上不存在一致凸的锥形测地双组合。

#theorem[Laowang–Panyanak–Schu 引理][
设 $sigma$ 为一致凸锥形测地双组合，且 $eta(r,epsilon)$ 对每个固定的 $epsilon$ 关于 $r$ 单调不减。若 $t_n$ 一致落在紧区间 $[b,c] subset (0,1)$ 内，且点列 $u_n,v_n$ 到给定点 $x$ 的上极限满足 Schu 型的半径界，则中间点 $sigma(u_n,v_n,t_n)$ 收敛于 $x$；$t_n=1/2$ 时为中点形式。沿 $"CAT"(0)$ 空间标准测地线的版本及一致凸赋范空间中的经典 Schu 引理均成立，并可写成实数上极限下带显式有界性假设的形式。
]

证明时用模对 $r$ 的单调性把上极限估计化为统一半径，再由一致凸不等式排除中间点与极限点的正距离。若把真实的极限条件削弱为单纯的上极限等式，实数直线与非平坦的 $"CAT"(0)$ 空间上均有反例；取消一致凸性后，$ell^1$ 平面上即使取常点列也会失效。

#definition[四点条件][
称距离空间 $(X,d)$ 满足四点条件，如果对任意 $x,y,u,v in X$，
$ d(x,y)+d(u,v) <= max(d(x,u)+d(y,v), d(x,v)+d(y,u)). $
]

该条件沿等距拉回不变；在伪度量空间中两点重合时自动成立，故只须检验互相异的四点；它与 Gromov $0$-双曲性等价。

设 $T=(V,E)$ 为组合树，$w$ 为对称边权。任意 $u,v$ 间唯一简单路的边权之和记为 $d_w(u,v)$。

#theorem[加权树的度量、实现与手术][
非负边权下，$d_w$ 沿唯一简单路相加；若 $v$ 位于 $u$ 到 $z$ 的路径上，则 $d_w(u,z)=d_w(u,v)+d_w(v,z)$。边权严格为正时，$d_w$ 是度量，且相邻顶点的距离等于边权。以任一顶点为根粘合单点片所得的度量树，其片间距离正是 $d_w$；因此每个局部有限加权树都可等距嵌入度量树，并且是 Gromov $0$-双曲的。任意正边权树满足四点条件，其任意三点都有测地三脚架及共同中位点。手术方面，在顶点 $u$ 接上权为 $ell>0$ 的新叶 $p$ 保持树与边权正性，原有距离不变，且 $d_w(p,a)=ell+d_w(u,a)$；在以正权 $delta_1,delta_2$ 细分边 $u v$ 且 $delta_1+delta_2=w(u,v)$ 时，原有距离同样不变，而细分点 $s$ 满足
$ d_w(s,a)=min(delta_1+d_w(u,a), delta_2+d_w(v,a)). $
]

#proof[
唯一简单路给出距离的可加性。接叶只在新点到原顶点的路径上增加 $ell$；细分后经过被细分边的路径在两个候选长度中取较小者。逐片粘合的度量与路径长度一致，三脚架的中位点则是三条两两测地线公共支路的交点。
]

例如三点路径上边权 $2$ 与 $3$ 给出端点距离 $5$，是正例；单位权四环不是树，也不满足四点条件，因而不能等距嵌入任何度量树。

#theorem[Buneman 四点条件刻画][
设 $(X,d)$ 为有限度量空间。则 $d$ 满足四点条件，当且仅当 $X$ 可等距嵌入某个有限正边权组合树；这也等价于 $X$ 可等距嵌入度量树。
]

#proof[
关键是四点条件决定任意四点的树状分支关系。逐步接入新点时，这些关系保证新增分支长度非负，从而拼成一棵有限正边权树并保持所有距离；消去零长度边后即得组合树，添入连续点则得到度量树。反向断言来自树度量的四点不等式。
]

正例可见边长分别取 $1,2,3$ 的四叉树；单位权四环则给出反例，它既不满足四点条件，也不能嵌入任何度量树。

== 复 Monge–Ampère 方程的零阶振荡与高阶先验估计

设 $(M,sigma)$ 为紧连通凯勒流形，复维数为 $n >= 1$，其中 $sigma$ 是背景凯勒形式。记 $tau = sigma + i partial overline(partial) phi$，这里 $phi$ 为光滑实值函数；当 $tau$ 正定且凯勒时，称 $phi$ 为凯勒势。

#definition[复 Monge–Ampère 方程][
设 $F$ 为 $M$ 上的光滑实值函数。若凯勒势 $phi$ 满足体积形式方程
$ tau^n = e^F sigma^n, $
则称 $phi$（或相应的凯勒形式 $tau$）为复 Monge–Ampère 方程的一个光滑凯勒解。方程在凯勒势上不解定加性常数，故 $phi$ 与 $phi + c$ 表示同一凯勒形式。逐点而言，方程等价于正体积比
$ frac(tau^n, sigma^n) = e^F . $
]

该方程在局部全纯坐标变换下保持完全相同的体积比。确切地说，在任意局部双全纯映射下，两个埃尔米特矩阵同时作合同变换，其行列式乘以同一正因子，因而商不变。

#lemma[局部双全纯不变性][
设 $Psi: W -> M$ 为局部双全纯映射，$F$ 如定义所述。在 $W$ 的局部全纯坐标中，把 $tau$ 与 $sigma$ 的拉回埃尔米特矩阵分别记为 $(tilde(tau)_(i j))$ 与 $(tilde(sigma)_(i j))$。若 $phi$ 是方程的解，则
$ frac(op("det")(tilde(tau)_(i j))(w), op("det")(tilde(sigma)_(i j))(w))
 = frac(op("det")(tau_(i j)(Psi(w))), op("det")(sigma_(i j)(Psi(w))))
 = e^(F(Psi(w))) . $
]
#proof[
拉回矩阵由原埃尔米特矩阵与局部双全纯映射的雅可比矩阵作合同变换得到。两边行列式均乘以 $abs(op("det") J)^2$，此正因子在商中相消，故得到上述精确恒等式。
]

零阶估计的作用是在不预设势函数边界的情况下控制其整体振幅。以下记
$ "osc"_M phi = op("sup")_M phi - op("inf")_M phi . $

#theorem[零阶振荡估计][
在紧连通凯勒流形 $(M,sigma)$ 上固定 $n >= 1$。在背景几何、$F$ 的一致上界与体积归一化的一致性控制下，存在只依赖于这些数据的常数 $C_("osc") > 0$，使得每个光滑凯勒解 $phi$ 都满足
$ "osc"_M phi <= C_("osc") . $
]
#proof[
关键是把点态的 Monge–Ampère 体积比方程与接触集方法结合。先对略作扰动的势函数考察最大值点附近的接触集，在其上积分局部体积比恒等式，得到接触集的度量估计；再用紧流形上全局弱 Harnack 型 $L^1$ 下界控制方程所给出的体积测度。两者合并即可排除势函数出现更大的正、负偏差，从而得到一致振幅界。局部双全纯不变性保证上式在每个坐标片上的计算彼此相容。
]

得到零阶振荡界后，可将势函数归一化为 $op("sup")_M phi = 0$，并进一步建立高阶估计。证明的代数准备是：由 $tau$ 与 $sigma$ 的一致正定等价，得到 $tau$ 的埃尔米特矩阵元及其逆矩阵元的一致界；继而控制相应的 Calabi 内积与由 Wirtinger 导数给出的张量范数。

#theorem[全局三阶估计与 $C^(2, alpha)$ 先验界][
设 $phi$ 是上述方程的归一化光滑凯勒解，并已具有一致的二阶先验界，即 $tau$ 相对于 $sigma$ 的正定等价常数一致有界。则对任意固定 $alpha in (0,1)$，存在只依赖于背景几何、$n$、$F$ 的相应导数界、二阶界与 $alpha$ 的常数 $C_3$ 和 $C_(2,alpha)$，使得
$ norm(phi)_(C^3(M,sigma)) <= C_3, quad norm(phi)_(C^(2, alpha)(M,sigma)) <= C_(2,alpha) . $
]
#proof[
对各局部坐标中的行列式方程沿全纯方向微分，并以逆埃尔米特矩阵作为线性化算子的系数。前述矩阵元与逆矩阵元界保证该算子的一致椭圆性，张量范数估计则控制微分后出现的低阶项。对所得三阶导数张量应用极大值原理，先得到其全局一致界；再利用二阶导数的 Hölder 插值，便得到 $C^(2, alpha)$ 先验界。零阶归一化与二阶界共同保证这些常数不依赖于具体解。
]
#context metadata(counter(page).get().first()) <pages>
