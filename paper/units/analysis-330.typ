== 反应扩散系统、定常 Navier–Stokes 方程与一维 Sturm–Liouville 谱

设 $Omega subset bb(R)^n$（$n >= 1$）为有界非空开集。若每个边界点附近存在把边界拉平为半空间的 $C^2$ 微分同胚，则称 $Omega$ 为有界 $C^2$ 区域；开球与有界开区间都是此类区域，有界 $C^{2,alpha}$ 区域也必如此。此时 $Omega$ 是正则开集，外法向量由局部图刻画且与图的选取无关。

在其上考虑弱耦合的 $m$ 分量反应扩散系统
$ partial_t u_i - d_i Delta u_i = F_i(x, u), quad u = 0 "on" partial Omega. $

#definition[容许反应与准正性][反应场 $F(x, z)$ 称为容许的，若存在 $alpha > 0$，使在每个状态盒 $abs(z_i) <= R$ 上，$F$ 关于 $x$ 为 $alpha$-Hölder 连续、关于 $z$ 为 Lipschitz 连续，且相应常数只依赖于 $R$。若对分量非负的 $z$ 及 $z_i = 0$ 恒有 $F_i(x, z) >= 0$，则称 $F$ 准正。]

容许反应在 $overline(Omega) times bb(R)^m$ 上联合连续，并在每个有界状态盒上一致有界；与逐分量截断 $z mapsto max(z_i, 0)$ 复合保持容许性与准正性。经典解关于时间区间单调，正时间平移仍是解。

平面上的奇异摄动问题为 $-epsilon^2 Delta u + b u = f$，在 $partial Omega$ 上取零边值；实解析边界可由周期参数化给出内法向领口坐标。

#proposition[奇异摄动边值问题的适定性][设 $Omega subset bb(R)^2$ 为有界开集，$epsilon > 0$，$b$ 连续且 $0 < c_b <= b <= C_b$。则该问题在 $H_0^1(Omega)$ 中存在唯一弱解；若 $b > 0$，则任意两个光滑经典解相等；光滑经典解与相应的弱解几乎处处一致。]

#proof[$b$ 的正下界给出双线性形式的强制性与连续性，由 Lax–Milgram 定理得到存在性与唯一性；经典解的唯一性来自极大值原理，光滑解经分部积分即为弱解。]

多孤波理论在伪度量空间 $X$ 中进行：给定波形 $Q_i$ 与调制参数 $gamma_i in G$，多孤波和 $sum_i gamma_i Q_i$ 在 $G$ 的对角作用下等变；参数集的像称为构型集。若参数组中不同指标的两两距离均不小于 $L$，则称其为 $L$-分离的；实直线上的算术级数给出非空的分离构型，常值构型则不是 $L$-分离的。群 $G$ 等距作用时，到轨道的距离下确界在 $G$ 下不变。

#theorem[管状 Lyapunov 判据][设 $phi$ 为 $X$ 上的连续实流，$S subset X$ 非空。若泛函 $W$ 在 $S$ 的 $r_0$-管上满足 $c d(u, S)^2 <= W(u)$（$c > 0$），在 $d(u, S) -> 0$ 时一致趋于零，且沿正向轨道非增，则 $S$ 是正向轨道稳定的。取 $S$ 为 $G$ 的轨道即得单个波形的轨道稳定性。]

#proof[若轨道离开 $S$ 的 $epsilon$-管，则 $W$ 在该处有正下界；由 $W$ 的单调性与它在 $S$ 附近的一致消失性，这和初值足够靠近 $S$ 矛盾。]

恒等流下任何非空子集都双向轨道稳定，而指数膨胀流下零平衡点不是正向轨道稳定的。

下面转向定常不可压 Navier–Stokes 方程。记 $H_0^1(Omega; bb(R)^d)$ 为零边值速度空间，散度为零的子空间记为 $V(Omega)$；零边值场的弱散度具有零均值。

#lemma[速度空间中的嵌入与紧性][设 $Omega subset bb(R)^d$ 为有界开集，$1 <= d <= 3$。则 $norm(u)_(L^2(Omega)) <= C norm(gradient u)_(L^2(Omega))$，嵌入 $H_0^1(Omega) arrow.r.hook L^6(Omega)$ 连续，且 $norm(u)_(L^3(Omega)) <= C sqrt(norm(u)_(L^2(Omega))) sqrt(norm(gradient u)_(L^2(Omega)))$。向量值情形有同样的 $L^6$ 嵌入与 $L^3$ 插值，而 $L^2$ 值嵌入 $H_0^1(Omega; bb(R)^d) -> L^2(Omega; bb(R)^d)$ 紧。]

对流项取 Temam 的反对称三线性形式 $b^*$，它满足 $b^*(w, v, v) = 0$，可由 $L^3$ 范数或 $L^2$–$H_0^1$ 插值范数控制；当 $v$ 无散时它与标准对流形式一致。全空间上的 Leray 投影符号为 $delta_(j k) - xi_j xi_k / norm(xi)^2$，它对称、零次齐次、与 $xi$ 横截且幂等；相应算子在 $L^2$ 上幂等、自伴且不扩张，并可延拓到 $1 < p < infinity$ 的 $L^p$。

#theorem[定常 Navier–Stokes 方程弱解的存在性][设 $Omega subset bb(R)^d$（$1 <= d <= 3$）为有界开集，$nu > 0$，$V_h$ 为 $H_0^1(Omega; bb(R)^d)$ 的完备子空间，$f$ 为其上的连续线性泛函。则方程 $nu (gradient u, gradient v) + b^*(u, u, v) = f(v)$ 在 $V_h$ 中有解，且 $norm(gradient u) <= nu^(-1) norm(f)_(V_h^*)$；$f = 0$ 时只有零解，无量纲参数 $M nu^(-2) norm(f)_(V_h^*) < 1$ 时解唯一。]

#proof[先由 Lax–Milgram 定理解出 Oseen–Picard 线性化步并得一致能量界；再由三线性形式的紧性估计与 Schaefer 不动点定理得到解。唯一性则将两个解相减，此时对流项因反对称性而消失。]

抽象地说，只需双线性形式 $A$ 为内积形式且 $b^*(w, v, v) = 0$；Oseen–Picard 步在有限维空间与 Hilbert 空间中唯一可解，并在小数据时给出压缩映射。反之，对任意 $nu > 0$ 都存在这样的抽象形式使解不唯一，故小数据条件不可去除。离散子空间上，离散 Stokes 算子与离散 Agmon 条件给出更精细的对流项估计，并在 inf–sup 条件下恢复压力。

最后考虑区间 $[0, ell]$（$ell > 0$）上的一维算子 $-d phi'' - b phi' = lambda phi$。Liouville 规范变换 $phi mapsto e^(b x/(2 d)) phi$（$d != 0$）消去一阶项，把方程化为自伴形式；Wronskian 的 Abel 恒等式给出初值唯一性与特征空间的单维性。

#theorem[一维对流扩散算子的谱][设 $ell > 0$，$d > 0$。在 Dirichlet 条件下，特征值恰为 $lambda_n = b^2/(4 d) + d n^2 pi^2 / ell^2$（$n >= 1$），相应特征函数为 $e^(-b x/(2 d)) sin(n pi x/ell)$；基态在 $(0, ell)$ 内严格为正，$n >= 2$ 的模态在 $(0, ell)$ 内变号。在外法向 Robin 条件 $phi(0) - sigma phi'(0) = phi(ell) + sigma phi'(ell) = 0$（$sigma > 0$）下，特征值严格为正，在每个区间 $(lambda_(n+1), lambda_(n+2))$ 中恰有一个，相应的激发态特征函数在 $(0, ell)$ 内变号。]

#proof[Dirichlet 情形由 Liouville 变换化为常系数方程，再由 Wronskian 的单调性排除其他谱点。Robin 情形用满足 $phi(0) = sigma$、$phi'(0) = 1$ 的射击解，其右端残差在相邻 Dirichlet 特征值处变号；加权 Wronskian 恒等式给出零点个数与根的唯一性。]

周期情形中，$b = 0$ 时 $2 pi$-周期特征值为 $d n^2$，正特征值的特征空间由 $cos(n x)$ 与 $sin(n x)$ 张成；$b != 0$ 时周期谱坍缩为 $lambda = 0$，特征函数为常数。$d = 0$ 时除平凡情形外没有 Dirichlet 与 Robin 特征值。
