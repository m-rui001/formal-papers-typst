== 无模型控制、单调方程与矩对偶

#definition[超局部模型与滑动窗口估计][
设 $alpha != 0$。若 $y'=F+alpha u$ 在一区间上成立，称 $y$ 为一阶超局部解；二阶模型为 $y'=v$、$v'=F+alpha u$。记 $e=y-y_r$，一阶与二阶智能控制律取
$ u_("iP")(t)=-frac(hat(F)(t)-y_r'(t)+K_P e(t), alpha), quad
  u_("iPD")(t)=-frac(K_P e(t)+K_D e'(t)+hat(F)(t), alpha). $
对一阶模型，核 $w_tau(s)=frac(6 s (tau-s), tau^3)$ 在窗口 $lr([t-tau,t])$ 上给出代数余项估计；箱形平均记为 $cal(B)_tau g(t)=frac(1,tau) integral_(t-tau)^t g(s) dif s$。二阶模型以四次核 $frac(30 (T-s)^2 s^2, T^5)$ 作相应滑动平均。
]

#theorem[闭环误差与低通估计][
沿一阶模型，跟踪误差满足 $e'=F-hat(F)-K_P e$。当 $hat(F)=F$ 时，解为
$ e(t)=e(t_0) op("exp")(-K_P(t-t_0)), $
非零初值渐近消失当且仅当 $K_P>0$；有界扰动下误差满足指数输入状态估计。二阶模型在 $hat(F)=F$ 时的闭方程为 $e''=-K_D e'-K_P e$，其渐近稳定当且仅当 $K_D>0$ 且 $K_P>0$，能量
$ V(e,e')=frac(1,2)lr(e'+frac(K_D,2)e)^2+frac(1,2)lr(K_P+frac(K_D^2,4))e^2 $
沿解满足 $V'=-frac(K_D,2)lr((e')^2+K_P e^2)$，从而指数衰减。滑动窗口估计经分部积分等于核与余项的平均，因而精确恢复常余项，并具有单位 $L^infinity$ 增益、$frac(L tau,2)$ 的 Lipschitz 误差界及高频正弦衰减；箱形平均和二阶核具有同类性质。
]

#proof[
将控制律代入模型即得误差方程；一阶用积分因子求解，二阶由 Routh–Hurwitz 判据并配方构造能量函数。估计量经分部积分消去状态与控制项，常余项由核的零矩恢复，一阶矩给出 Lipschitz 界，卷积形式给出低通增益与正弦衰减。
]

对连续线性算子 $A$，记 $nu(A)=inf_(norm(v)=1)norm(A v)$。若存在 $theta,delta>0$ 使当 $op("dist")(x,Z)<delta$ 时 $theta op("dist")(x,Z)<=norm(E x)$，则称 $E$ 关于 $Z$ 满足局部误差界。称 $F$ 为 $(L_0,L_1)$-Lipschitz，若任意线段上 $norm(F u)$ 有上界，记其上确界为 $M_(x,y)$，且
$ norm(F x-F y)<=(L_0+L_1 M_(x,y))norm(x-y). $
对 $z,v$，令 $H(z,v)=lr(\{ y | lr(chevron.l y-z, v chevron.r)<=0 \})$ 及
$ P(z,v)x=x-frac(lr(chevron.l x-z, v chevron.r), norm(v)^2)v. $
关于集合 $Z$ 的 Fejér 单调序列指 $norm(x_(n+1)-z)<=norm(x_n-z)$ 对所有 $n$ 与 $z in Z$ 成立。

#theorem[误差界、投影收敛与耗散比较][
设 $E$ 在 $x_0$ 的 Fréchet 导数为 $J$ 且 $E(x_0)=0$。若 $nu(J)>0$，则 $E$ 在 $x_0$ 附近满足局部误差界且零点是局部唯一的；有限维非平凡空间中 $nu(J)>0$ 等价于 $J$ 单射。若 $norm(D F(x))<=L_0+L_1 norm(F x)$ 且 $L_1>=0$，则 $F$ 为 $(L_0,L_1)$-Lipschitz，并有指数增量界
$ norm(F x-F y)<=(L_0+L_1 norm(F x))op("exp")(L_1 norm(x-y))norm(x-y). $
连续单调算子的零点集为凸集并满足 Minty 刻画。对 $z$ 及 $y in H(z,F z)$，当 $lr(chevron.l x-z, F z chevron.r)>0$ 时，
$ norm(P(z,F z)x-y)^2<=norm(x-y)^2-frac(lr(chevron.l x-z, F z chevron.r)^2, norm(F z)^2). $
若关于零点集的 Fejér 单调序列满足 $norm(F x_n)->0$，则在真赋范空间中它收敛到某个零点；Hilbert 空间中由绝对连续曲线的 Bochner 积分刻画与 Opial 引理得到相应连续时间唯一性。又耗散不等式 $h'+epsilon h<=epsilon g$ 在 $integral_(t_0)^infinity epsilon(t) dif t = infinity$ 时推出 $op("limsup") h<=op("limsup") g$。
]

证明要点：局部误差界由 Fréchet 余项被线性下界的一半吸收得到；Lipschitz 判据沿线段积分并使用 Grönwall 增长界；投影不等式由勾股恒等式展开，Fejér 单调性把距离下降的耗散项变为可和序列，Opial 引理再锁定极限点；耗散比较由积分因子直接积分微分不等式。

#definition[矩模糊集与极端分布][
对支撑集 $S$、矩函数 $g_i$ 和上界 $c_i$，矩模糊集为
$ cal(M)(S,g,c)=lr(\{ mu | mu(S^c)=0, quad integral g_i dif mu <= c_i \}), $
其中 $mu$ 遍历 $S$ 上的概率测度，且各不等式对所有指标 $i$ 成立；若所有不等式严格，称 $mu$ 为 Slater 点。在 $lr([a,b])$ 上固定均值 $m$ 与平均绝对偏差 $sigma$ 所得子集记作 $cal(M)_(a,b)(m,sigma)$；当 $a<m<b$ 时，其候选极值测度支撑于 $lr(\{a,m,b\})$，权重为
$ p_a=frac(sigma,2(m-a)), quad p_b=frac(sigma,2(b-m)), quad p_m=1-p_a-p_b. $
此外，以正定矩阵 $hat(S)$ 为中心、半径 $epsilon$ 的 Gelbrich 协方差球用于最坏线性协方差问题。
]

#theorem[矩对偶、极端分布与离散比较][
对偶目标为 $D(psi)=sum_i psi_i c_i+sup_(xi in S)(f(xi)-sum_i psi_i g_i(xi))$。对任意可行 $mu$ 与非负 $psi$ 有弱对偶 $integral f dif mu<=D(psi)$；若指标有限且存在 Slater 点，$f$ 在可行集上可积且有界期望，则强对偶成立且对偶可达。在强制参考矩与尾支配下，矩模糊集弱紧且上确界达到。任一可行测度可不减小 $f$ 的期望地换为至多 $abs(I)+1$ 个原子的可行分布；紧度量空间上的等式矩集由 Bauer 最大原理及 Douglas–Karr 极值点定理得到极值分布与稀疏支撑表示。平均绝对偏差情形在 $sigma>=0$ 且 $p_a+p_b<=1$ 时非空，且任一凹函数的期望下确界由上述三点测度达到。Gelbrich 协方差球上的最坏线性期望满足精确半定强对偶。离散方面，若 $a_(k+1)<=a_k-gamma_k a_k^4$ 且 $gamma_k$ 最终有正下界，则 $a_k=O(k^(-1/2))$；非增可平方和序列满足 $k a_k^2->0$，前缀平方和一致有界给出最佳迭代 $O(k^(-1/2))$、达到精度 $epsilon$ 需 $O(epsilon^(-2))$ 步，而几何 $R$ 线性衰减需 $O(op("log")(epsilon^(-1)))$ 步。Polyak 幂律递推在临界情形给出 $O(frac(op("log") k,k))$ 型界，在次临界情形给出 $O((k+b)^(-c))$ 界；Suzuki 序列引理的两个边界条件均不可去，Chambolle–Dossal 型加权平均在相应可和条件下迫使极限为零。
]

以上结论的证明思路是：弱对偶由逐点不等式积分；强对偶由矩锥分离和 Slater 内点；有限支撑化来自凸包重心及等式单纯形的迭代；极值点由支撑点扰动与 Bauer 原理刻画；离散界则用比较递推、望远镜求和及加权极限。
