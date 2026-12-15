== 闭辛流形的上同调阻碍与对称化

对闭光滑二形式 $sigma$，$sigma^(and k)$ 为闭形式。记
$ [sigma^(and k)] in H_("dR")^(2k)(M), quad "vol"_(sigma,k)=frac(1,k!)sigma^(and k), $
则 $["vol"_(sigma,k)]=frac(1,k!)[sigma^(and k)]$。由 $c$ 与 $[sigma]$ 的楔积给出上同调 Lefschetz 算子 $L_(sigma,r) colon H_("dR")^r(M) -> H_("dR")^(r+2)(M)$，且 $L_(sigma,2k)([sigma^(and k)])=[sigma^(and(k+1))]$，并与光滑拉回交换。

#theorem[闭辛流形的上同调阻碍][设 $M$ 为无边紧辛 $2n$ 维流形，$n >= 1$。则对 $1 <= k <= n$，$[sigma^(and k)] != 0$，故每个 $H_("dR")^(2k)(M)$ 非平凡，且 $sigma$ 非恰当。若 $H_("dR")^2(M)=0$，则 $M$ 不容纳辛形式。对 $n >= 2$，单位球面 $S^(2n)$ 不容纳辛形式；而 $S^2$ 上辛面积形式的类非零。]
#proof[关键是辛体积的定向积分为正。若 $sigma^(and n)$ 恰当，斯托克斯定理使积分为零；若 $sigma^(and k)$ 恰当，与闭形式 $sigma^(and(n-k))$ 楔乘仍得 $sigma^(and n)$ 恰当。$H_("dR")^2=0$ 的障碍直接排除 $sigma$；球面情形由 $H_("dR")^2(S^(2n))=0$ 得到，$S^2$ 的面积类由非零积分可见。]

在拉格朗日浸入的微分单射点附近，Weinstein 邻域定理给出与余切丛零截面邻域辛等价的开邻域，并有适配势 $theta$ 满足 $d theta=sigma$ 且沿浸入像消失。对余各向同性子流形 $i:C->M$ 及满足 $p^*eta=i^*sigma$ 的淹没 $p:C->Q$，逐点有 $op("ker")(i^*sigma)=op("ker") d p$，商分布给出 $Q$ 上的约化辛形式。约束 $chi_i$ 的 Poisson 矩阵 $C_(i j)=\{chi_i,chi_j\}$ 给出 Dirac 括号；图约束 $y=a(v)$、$p=0$ 时，Maskawa–Nakajima 约化将括号与向量场送回原系统。向量场 $X$ 若满足 $cal(L)_X sigma=c sigma$ 称为尺度 $c$ 的共形辛向量场；非退化时 $c$ 唯一。对一形式 $eta$，Lichnerowicz 微分 $d_eta alpha=d alpha-eta and alpha$ 满足 $d_eta(d_eta alpha)=-(d eta) and alpha$，并有规范公式 $d_(eta+d f)alpha=e^f d_eta(e^(-f)alpha)$。

#proposition[拉格朗日叶状结构与双拉格朗日][对切分布 $D$，记 $D^sigma$ 为其逐点辛正交补。若叶状结构 $F$ 满足 $F_x=F_x^sigma$，称其为拉格朗日叶状结构；若 $F^sigma$ 对合，称为 Libermann（辛完备）叶状结构。则拉格朗日叶状结构的秩 $k$ 满足 $2k=op("dim") M$，且必为 Libermann；在光滑情形，$F$ 为 Libermann 当且仅当两个叶上常值函数的 Poisson 括号仍叶上常值。两个互补的拉格朗日叶状结构构成双拉格朗日结构，等价于存在 para-Kähler 结构 $(sigma,K)$，即 $K^2="id"$、$sigma(K v,K w)=-sigma(v,w)$ 且 $K$ 的 Nijenhuis 张量为零。]
#proof[秩公式由 $F_x=F_x^sigma$ 得到。Poisson 括号判据来自 $X_f(x) in F_x^sigma$ 当且仅当 $d f_x$ 在 $F_x$ 上为零。双拉格朗日情形在 $F_1,F_2$ 上分别取 $K=+1,-1$，对合性等价于可积性，各向同性给出仿 Hermitian 关系。]

#theorem[Kashiwara–Maslov 与 Meyer 指标][设 $(V,omega)$ 为有限维实辛空间。对拉格朗日子空间 $L_1,L_2,L_3$，定义
$ Q(x_1,x_2,x_3)=omega(x_1,x_2)+omega(x_2,x_3)+omega(x_3,x_1), $
令 $tau_omega(L_1,L_2,L_3)$ 为 $Q$ 的签名。则四拉格朗日余循环
$ tau_omega(L_2,L_3,L_4)-tau_omega(L_1,L_3,L_4)+tau_omega(L_1,L_2,L_4)-tau_omega(L_1,L_2,L_3)=0 $
成立，且 $abs(tau_omega(L_1,L_2,L_3)) <= frac(1,2)op("dim") V$。对线性辛同构 $A,B$，Meyer 余循环 $tau_omega(A,B)$ 等于扭积辛空间中图 $(Gamma_(A^(-1)),Delta,Gamma_B)$ 的三重指标，满足 $tau(A,B)+tau(A B,C)=tau(A,B C)+tau(B,C)$ 及对称性与共轭不变性，且 $abs(tau_omega(A,B)) <= op("dim") V$。]
#proof[沿全迷向子空间取辛正交补并商去该子空间，二次型签名不变；取同时横截的拉格朗日补空间后化为 Wall 型相加，即得余循环与维数界。]

在有限维实内积空间上，满足二次纤维增长、Euler 强制性和梯度界的 $C^1$ Hamilton 量，经 Fourier–Galerkin 离散和有限维鞍点定理，存在连接任意不同两点的 $C^1$ Hamilton 弦；纤维 Minkowski 尺度的平滑化将其约化为正时余切 Reeb 弦。

对有限维实内积空间 $E$ 中的凸体 $K$，记 $R_u$ 为关于 $u^(perp)$ 的正交反射。Minkowski 对称化为 $M_u K=frac(1,2)(K+R_u K)$；Steiner 对称化 $S_u K$ 保持每条平行于 $u$ 的弦长并使其关于 $u^(perp)$ 居中。记 $d_N(K,L)$ 为对称差的体积，$L(K)$ 为支撑函数在单位球面上的平均，$r(K)=("vol" K / "vol" B)^(1/d)$，其中 $d=op("dim") E$。

#theorem[对称化的度量与逼近][两凸体的 Hausdorff 距离等于单位球面上支撑函数之差的上确界；Nikodym 距离在满维凸体上是度量，其拓扑与 Hausdorff 拓扑一致，且每个 Steiner 对称化 $S_u$ 关于 $d_N$ 为 $1$-Lipschitz。Urysohn 不等式 $r(K) <= L(K)$ 成立。对任意稠密方向集，有限次 Steiner 对称化可使任一满维凸体任意接近同体积球；若该凸体不是球，则其中某一步使惯性矩严格下降。]
#proof[支撑函数公式来自支撑超平面；Nikodym 与 Hausdorff 的等价性由坐标长条比较和球冠估计给出，$1$-Lipschitz 性来自纤维重排保持对称差体积。Urysohn 不等式由 Brunn–Minkowski 定理和球面积分得到；稠密逼近由非球处惯性矩的严格下降及体积保持下的紧性推出。]

#example[平均半径的 Steiner 下降][在平面中，斜线段 $[0,e_0+e_1]$ 沿 $e_0$ 方向作 Steiner 对称化后平均半径严格下降，故平均半径不具有 Steiner 不变性。]
