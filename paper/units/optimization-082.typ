== 逐次凸近似的二次代理、对偶与收敛

#definition[二次型与递归代理][
设 $E$ 为实内积空间，$epsilon in RR$，$p in E$，$q in RR$。记
$ Q_(epsilon,p,q)(y) = epsilon norm(y)^2 + lr(chevron.l p, y chevron.r) + q . $
给定权 $tau_r$、初始参数 $(p_0,q_0)$、迭代点 $x_r$、值估计 $v_r$ 与梯度 $g_r$，令
$ p_(r+1)=(1-tau_r)p_r+tau_r(g_r-2 epsilon x_r), $
$ q_(r+1)=(1-tau_r)q_r+tau_r lr( v_r-lr(chevron.l g_r, x_r chevron.r)+epsilon norm(x_r)^2 ), $
并定义 $f_r(y)=Q_(epsilon,p_r,q_r)(y)$。等价地，$f_0=Q_(epsilon,p_0,q_0)$，且
$ f_(r+1)(y)=(1-tau_r)f_r(y)+tau_r lr( v_r+lr(chevron.l g_r, y-x_r chevron.r)+epsilon norm(y-x_r)^2 ) . $
当 $0<tau_r<=1$ 时，这一凸组合保持对目标函数的下界；若局部模型在一点严格下界，则递归代理在该点也严格下界。
]

递归代理在严格凹情形具有闭式极大化公式。以下闭球均写为
$B(c,R)=lr(\{ y in E | norm(y-c)<=R \})$。

#theorem[闭球极大化与最优性间隙][
设 $epsilon<0$，$R>=0$，并令无约束中心 $c_0=-frac(p,2 epsilon)$。定义
$ z^* = cases( c_0 & "若" norm(c_0-c)<=R, c+frac(R,norm(c_0-c))(c_0-c) & "否则" ) . $
则 $z^*$ 是 $Q_(epsilon,p,q)$ 在 $B(c,R)$ 上的唯一极大点，且对任意 $y in B(c,R)$，
$ Q_(epsilon,p,q)(y) <= Q_(epsilon,p,q)(z^*) + epsilon norm(y-z^*)^2 . $
同样结论对每个 $f_r$ 成立。若约束为非空闭二次超水平集 $lr(\{ y in E | eta <= Q_(epsilon_1,p_1,q_1)(y) \})$ 且 $epsilon<0$、$epsilon_1<0$，则极大点也存在且唯一。
]

#proof[
配方给出
$ Q_(epsilon,p,q)(y)=Q_(epsilon,p,q)(z^*)+lr(chevron.l 2 epsilon z^*+p, y-z^* chevron.r)+epsilon norm(y-z^*)^2 . $
当 $c_0$ 落在球内时第一项为零；否则 $z^*$ 是球面上的径向投影，沿任意可行方向的内积不超过零。结合 $epsilon<0$ 即得不等式与唯一性。严格凹二次型的闭超水平集为空集或闭球，故归结为前一句。
]

#theorem[随机代理跟踪][
设 $0<tau<=1$。对任意 $u,delta$，
$ norm((1-tau)u+delta)^2 <= (1-tau)norm(u)^2 + frac(norm(delta)^2,tau) . $
在概率空间上，若适应的扰动误差满足
$ e_(r+1)=(1-tau_r)e_r+tau_r xi_r+delta_r $
且条件二阶矩受控，则 $e_r -> 0$ 几乎必然。由此，对 $epsilon<0$、在凸集上梯度 Lipschitz 的目标函数，若迭代点可预测且代理梯度与值的条件二阶矩有界，则递归二次代理序列几乎必然跟踪目标函数的一阶信息。
]

#proof[
第一式由凸组合展开并加上非负项 $tau(1-tau)norm(u-tau^(-1)delta)^2$ 得到。对条件期望求和后，第二式控制扰动平方和，罗宾斯–西格蒙德引理给出 $e_r -> 0$ 几乎必然。代入二次代理的递推即得跟踪结论。
]

在凸集上，可微凹函数的极大点恰由一阶变分不等式刻画；这一事实在下述对偶与路径收敛中反复使用。

#theorem[乘子存在与强凹稳定性][
设 $S$ 为凸集，$f_0,f_1$ 在 $S$ 上凹。若 $hat x in S$ 在
$S inter lr(\{ y in E | f_1(y)>=0 \})$ 上最大化 $f_0$，且斯莱特条件
$exists x_s in S, thin f_1(x_s)>0$ 成立，则存在 $lambda>=0$ 使 $lambda f_1(hat x)=0$，且对一切 $y in S$，
$ f_0(y)+lambda f_1(y) <= f_0(hat x) . $
若 $f_0,f_1$ 在 $hat x$ 可微，这等价于
$ lr(chevron.l nabla f_0(hat x)+lambda nabla f_1(hat x), y-hat x chevron.r) <= 0 . $
此外，若 $f$ 在 $S$ 上 $m$-强凹，$hat x$ 最大化 $f$，$y$ 最大化 $g$，且 $abs(f(z)-g(z))<=Delta$ 于 $S$，则
$ norm(y-hat x)^2 <= frac(8 Delta,m) . $
受斯莱特约束的同类问题也满足由同一余量控制的扰动界。
]

#proof[
乘子存在性由二维哈恩–巴拿赫分离得到：将 $(f_1(y),f_0(y))$ 的像与通过 $(0,f_0(hat x))$ 的支撑线分离，斜率的相反数即 $lambda$；约束不活跃时取 $lambda=0$。扰动界由强凹极大点的二次增长估计对 $f$ 与 $g$ 各用一次，再与 $abs(f-g)<=Delta$ 合并，消去线性项即可。
]

称 $x^*$ 为约束 $S$ 与 $f_1>=0$ 的 KKT 驻点，若 $x^* in S$、$f_1(x^*)>=0$，存在 $lambda>=0$ 使 $lambda f_1(x^*)=0$，且对一切 $y in S$ 有
$ lr(chevron.l nabla f_0(x^*)+lambda nabla f_1(x^*), y-x^* chevron.r) <= 0 . $

#theorem[内逼近与路径 CSSCA 的 KKT 收敛][
若内逼近子问题与原问题在试探点具有相同目标值与约束值，且子问题约束梯度为原约束梯度的正常数倍，则子问题的 KKT 点经乘子缩放后是原问题的 KKT 点；比例全为一时即单位转移。进一步，若目标连续、$x_n$ 有子列收敛到 $x^*$、$f(x_n)$ 单调不增，且每个 $x_(n+1)$ 极小化在 $x_n$ 处与 $f$ 相切的内逼近模型，则 $x^*$ 为极限最优；当目标凸且约束光滑时，$x^*$ 满足 KKT 条件。对于有界凸集 $C$ 中的路径轨迹，若
$ x_(r+1)=(1-gamma_r)x_r+gamma_r hat(x)_r , $
每个 $hat(x)_r$ 是近似二次子问题的 KKT 点，且代理梯度与值跟踪 $(f_0,f_1)$，则相应评价函数下降，每个聚点为 KKT 驻点；当 $gamma_r -> 0$ 且聚点唯一时，整列收敛到该驻点。
]

#proof[
转移结论直接比较 KKT 条件并按比例缩放乘子。极限最优性来自内逼近模型在 $x_n$ 处与目标相切且始终不低于目标，单调下降的量在极限处迫使一阶最优性。路径情形将阈值上穿引理用于评价函数，先得子列 KKT 驻点，再由紧性与聚点唯一性推出整列收敛。
]
