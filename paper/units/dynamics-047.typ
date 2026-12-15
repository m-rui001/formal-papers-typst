== 相位约化与分段线性动力系统

#definition[渐近相位与等时集][
设 $X$ 为赋范空间，$Phi: bb(R) times X -> X$ 为演化，记 $Phi_t(x)=Phi(t,x)$。若
$ lim_(t -> infinity) norm(Phi_t x_1 - Phi_t x_2) = 0, $
则称 $x_1,x_2$ 渐近同相。对参考轨道 $chi: bb(R) -> X$ 及相位 $psi in bb(R)$，定义等时集
$ I_psi = lr(\{ x in X | lim_(t -> infinity) norm(Phi_t x - Phi_t chi(psi)) = 0 \}). $
]

渐近同相是等价关系，故等时集仅依赖参考点的渐近相位：两个等时集相同当且仅当相应参考点渐近同相；由 $A x+b$ 给出的仿射坐标变换通过共轭保持此关系。沿未扰轨道，若相位函数 $phi$ 在 $x(t)$ 处满足 $D phi(x(t))F(x(t))=omega$，则 $t -> phi(x(t))$ 在 $t$ 处的导数为 $omega$；相应的 Malkin 伴随方程给出双线性守恒，且 $L^2$ 伴随算子与线性变分算子满足分部积分对偶。

记 $[0,T]$ 上的周期平均与相位平均分别为 $T^(-1) integral_0^T g(t) dif t$ 和 $(2 pi)^(-1) integral_0^(2 pi) g(theta) dif theta$；正角频率对应的时间重标度使二者一致。有限振子群的库拉莫托复平均场 $n^(-1) sum_(j=0)^(n-1) e^(i phi_j)$ 的模不超过 $1$，全体同相时取 $1$。对极限环坐标 $chi$、相位灵敏度 $Z$ 与耦合 $G$，一阶平均相互作用函数为
$ Gamma(psi) = frac(1, 2 pi) integral_0^(2 pi) chevron.l Z(theta), G(chi(theta), chi(theta + psi)) chevron.r dif theta. $
受周期强迫时，慢相位差 $delta phi=phi-Omega t$ 满足平均方程 $(delta phi)'=Delta+Gamma(delta phi)$，其中 $Delta=omega-Omega$；其平衡即锁相态。

#theorem[锁相平衡与阿德勒舌][
设 $Gamma$ 在 $[0,2 pi]$ 上连续。平均方程存在锁相平衡 $delta phi^* in [0,2 pi]$ 当且仅当 $-Delta$ 位于 $Gamma$ 在该区间上的最小值与最大值之间。对阿德勒方程 $(delta phi)'=Delta-K sin delta phi$（$K>0$），存在锁相平衡当且仅当 $abs(Delta) <= K$；当 $abs(Delta)<K$ 时，稳定平衡为 $op("arcsin")(Delta/K)$，另一个平衡不稳定。
]

中间值定理给出存在性，端点对应鞍结分岔，导数符号判定稳定性。对时滞偶合振子，特征拟多项式为
$ Delta_(a,b)(z; eta)=z^2+eta(a+b)z+eta^2 a b lr((1-e^(-2 z))). $
非零指数解存在当且仅当 $Delta_(a,b)(z;eta)=0$；当 $eta !=0$ 时，$U_j(s)=u_j(eta s)$ 把原系统与缩放系统精确对应。虚轴上除 $z=0$ 外没有根；零根的一次项系数为 $eta(a+b+2eta a b)$，二阶导数为 $2(1-2eta^2 a b)$。

#theorem[时滞偶合对的谱三分][
设 $eta>0$。系统谱稳定当且仅当
$ a+b>0, quad a+b+2eta a b>0. $
存在严格正实根当且仅当
$ a+b<0 quad "或" quad a+b+2eta a b<0. $
其余情形为零根临界情形；当 $a b !=0$ 时唯一临界比值为 $eta_c=frac(-(a+b), 2 a b)$，此时零根为二重根。
]

#proof[
关键是把虚轴根的排除与零点展开结合。将 $z=i y$ 代入虚实部分可见 $y !=0$ 时无根，故稳定性只能由根穿越 $z=0$ 改变；一次项系数 $a+b+2eta a b$ 的符号给出穿越方向，二阶导数在临界比值处非零则保证零点恰为二重。正实根判据由实轴上 $x>0$ 的符号分析得到。
]

当时滞很小时，缩放特征多项式一致趋于 $mu(mu+a+b)$；若 $a+b>0$，则 $a b>=0$ 时任意时滞保持谱稳定，$a b<0$ 时只需 $eta<eta_c$。若 $abs(H'(x))<=M$ 且 $abs(epsilon eta)M<1$，同相锁相频率唯一。

平面连续两区 Liénard 系统为
$ x' = f_(t_L,t_R)(x) - y, quad y' = x - z_0, $
其中 $f_(t_L,t_R)(x)=cases(t_L x & x <= 0, t_R x & x > 0)$。考虑相反稳定性的焦点—焦点区制 $-2<t_L<0<t_R<2$，记 $xi(s)=sqrt(4-s^2)/2$ 与 $w(s)=s/sqrt(4-s^2)$（$abs(s)<2$）。

#theorem[平面两区焦点回归][
在 $-2<t_L<0<t_R<2$ 且 $z_0=0$ 时，截面 $lr(\{0\}) times (0, infinity)$ 上的左右半回归分别历时 $pi/xi(t_L)$ 与 $pi/xi(t_R)$，完整庞加莱回归映射为
$ y -> e^(pi(w(t_L)+w(t_R))) y. $
因此 $t_L+t_R=0$ 时每个非平衡点均为周期点，周期为 $pi/xi(t_L)+pi/xi(t_R)$；$t_L+t_R<0$ 时闭轨不存在，且正半轴上的回归迭代趋于 $0$。
]

对跨切换面 $h=0$ 的分段系统，记重置雅可比为 $R$、切换前后向量场为 $f^-$ 与 $f^+$。盐跃矩阵在切向扰动 $w$ 上的作用为
$ S w = R w + frac(nabla h^T w, nabla h^T f^-) (f^+ - R f^-). $
当横截条件 $nabla h^T f^- != 0$ 成立时，$S f^-=f^+$，切向扰动只受 $R$ 作用；若 $R$ 可逆，则
$ op("det") S = op("det") R frac(nabla h^T R^(-1) f^+, nabla h^T f^-). $
由各段的指数传播子 $e^(T_i A_i)$ 与盐跃矩阵 $S_i$ 依次相乘得到 $M$ 段单值矩阵 $Psi$，其行列式为
$ op("det") Psi = lr((product_(i=0)^(M-1) op("det") S_i)) e^(sum_(i=0)^(M-1) T_i op("tr") A_i). $
伴随单值矩阵等于 $(Psi^T)^(-1)$。在耦合网络中，加权外拉普拉斯对角化把变分算子分解为独立模态 $A-beta B$，单值矩阵也按模态块对角化，故其行列式是各模态行列式之积。

#theorem[分段线性 Hopf 型边界分岔][
在 $-2<t_L<0<t_R<2$ 中，若 $t_L+t_R<0$，则 $z_0=1$ 处存在穿过 $lr(\{0\}) times (0, infinity)$ 的周期轨道 $p_1$；把 $p_1$ 的轨道点按任意 $c>0$ 缩放，得到 $z_0=c$ 的周期轨道，故对一切 $z_0>0$ 有超临界 Hopf 型分岔且振幅随 $z_0$ 线性缩放。若 $t_L+t_R>0$，则对一切 $z_0<0$ 存在穿越同一半轴的周期轨道，给出亚临界分岔；反射与时间反演把两种情形互换。
]

半回归参数曲线在端点处分别趋于零与无穷，其单调性给出周期轨道的唯一性及相反侧的不存在性；稳定焦点情形下相应极限环渐近吸引，而平衡点不稳定。
