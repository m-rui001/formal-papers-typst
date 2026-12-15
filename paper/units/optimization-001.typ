== 优化中的变分刻画与结构性质

设 $I$ 为有限指标集，$alpha >= 0$。$alpha$-公平效用 $psi_alpha$ 在 $t>0$ 上取
$ psi_alpha(t) = cases(op("log") t & alpha = 1, t^(1-alpha)/(1-alpha) & alpha != 1), $
并按 $t=0$ 时 $alpha<1$ 取 $0$、其余情形取 $-infinity$ 延拓到实轴；相应可分离目标为 $Psi_alpha(x)=sum_(k in I)psi_alpha(x_k)$。其导数为 $psi_alpha'(t)=t^(-alpha)$，延拓后上半连续。

#theorem[α-公平最优性的变分刻画][设 $S subset.eq bb(R)_(>= 0)^I$ 为凸集，$x^* in S$，且 $alpha=0$ 或所有 $x_k^*>0$。则 $x^*$ 在 $S$ 上最大化 $Psi_alpha$ 当且仅当
$ sum_(k in I) frac(x_k - x_k^*, (x_k^*)^alpha) <= 0, quad forall x in S. $
若 $alpha>0$ 且 $S$ 含有严格正点，则每个最大点都严格正；只要最大点存在，它便唯一。]

#proof[关键在切线上界：对 $u,v>0$ 有 $psi_alpha(v)-psi_alpha(u) <= (v-u)/u^alpha$，边界情形由延拓保持。最大性给出沿线段 $x^*+t(x-x^*)$ 的右导数非正，令 $t -> 0^+$ 即得必要条件；反之，将该不等式求和并逐坐标应用切线上界即得充分性。当 $alpha>0$ 时 $psi_alpha$ 在正半轴严格凹；将含零坐标的候选点与严格正可行点作凸组合会严格提高目标，故最大点必为正点，随后严格凹性给出唯一性。]

闭超矩形 $B=product_(i=1)^n[l_i,u_i]$ 凸且闭，直径为 $norm(u-l)_2$；沿最长边二等分所得两个闭子盒覆盖 $B$，且严格缩小平方直径。若固定其余坐标后，$g$ 的每个坐标切片都在对应区间上凹，则称 $g$ 在 $B$ 上边凹。凹函数、仿射函数及非负线性组合均为边凹，但 $x_1x_2$ 在 $[-1,1]^2$ 上边凹而不凹。两个非空紧实区间的 Hausdorff 距离等于其对应端点距离的最大值。

#theorem[Tardella 顶点极小定理][设 $g$ 在闭超矩形 $B$ 上边凹，无需连续。则对每个 $y in B$，存在顶点 $v$ 使 $g(v)<=g(y)$；因此 $g$ 在 $B$ 上的下确界等于它在全部角点上的有限最小值。]

对正权重 $w_k$、正增益 $g_k$ 与预算 $P>0$，水位 $lambda>0$ 唯一满足 $sum_(k in I)op("max")(0,w_k/lambda-1/g_k)=P$。

#proposition[可分离资源分配的水位解与 KKT 刻画][由上式定义的 $p_k=op("max")(0,w_k/lambda-1/g_k)$ 是在 $sum_(k in I)p_k<=P$、$p_k>=0$ 下 $sum_(k in I)w_k op("log")(1+g_k p_k)$ 的唯一全局最大点。对 $sum_(k in I)b_k x_k$ 在 $sum_(k in I)a_k x_k^2<=P$、$x_k>=0$ 下的问题，唯一最大点为 $x_k^*=b_k/(2 nu a_k)$，其中 $nu=frac(sqrt(sum_(k in I)frac(b_k^2,a_k)), 2 sqrt(P))$。更一般地，在非负约束与 $sum_(k in I)phi.alt_k(y_k)<=P$ 下最大化 $sum y_k$ 时，可微严格凸代价的 KKT 条件既必要又充分，并给出唯一解。]

设 $E$ 为实内积空间，$K:E->2^E$，$F:E->E$。称 $x$ 解拟变分不等式 $Q V I(K,F)$，若 $x in K(x)$ 且 $lr(chevron.l F(x), y-x chevron.r)>=0$ 对所有 $y in K(x)$ 成立。常值 $K$ 时它退化为 $V I(C,F)$；当各 $K(x)$ 非空闭凸时，解又等价于隐式投影不动点 $x=P_(K(x))(x-lambda F(x))$。

#theorem[Noor–Oettli 与 Nesterov–Scrimali 唯一可解性][设 $H$ 为实 Hilbert 空间，$F$ 为 $L$-Lipschitz 且 $rho$-强单调，$0<rho<=L$，每个 $K(x)$ 非空闭凸，且投影映射 $z |-> P_(K(x))(z)$ 关于 $x$ 一致 $l$-Lipschitz。记 $gamma=L/rho$ 与
$ theta(gamma)=frac(1, gamma(gamma+sqrt(gamma^2-1)))=1-sqrt(1-1/gamma^2). $
若 $l<theta(gamma)$，则 $Q V I(K,F)$ 有唯一解；进一步，将条件放宽为 $l L<rho$ 时，对每个 $x$ 解 $V I(K(x),F)$ 所得映射的压缩比为 $(L/rho)l$，其唯一不动点即唯一解。]

标量状态触发约束 $q<0=>c=0$ 等价于存在 $sigma>=0$ 使 $0<=q+sigma$ 且 $sigma c=0$，也等价于 $-op("min")(0,q)c=0$；双向互补 $q<0<=>c=0$ 是其严格加强。对有限指标集 $I,J$，合取型 $(forall i in I, q_i<0)=>(forall j in J,c_j=0)$ 可用二值变量 $zeta_i$ 与大 $M$ 线性化：
$ -zeta_i M <= q_i <= (1-zeta_i)M, quad -(1-product_(i in I)zeta_i)M <= c_j <= (1-product_(i in I)zeta_i)M. $
当 $M$ 任意时该条件充分；若 $abs(q_i),abs(c_j)<=M$，则它与原约束等价。其光滑逼近取
$ R_kappa(q)=product_(i in I)(1+e^(kappa q_i))^(-1), quad C_kappa(q)=product_(i in I)lr((1/2)(1-op("tanh")(kappa q_i)))=R_(2kappa)(q). $
当 $kappa -> +infinity$ 时，$R_kappa(q)$ 在所有 $q_i<0$ 时趋于 $1$，若某个 $q_i>0$ 则趋于 $0$；若所有 $q_i<=0$ 且恰有 $r$ 个零坐标，则趋于 $2^(-r)$。

设 $E$ 为实内积空间。若对所有 $x,y in K$，$lr(chevron.l g(x), y-x chevron.r)>=0=>f(x)<=f(y)$，则称 $(f,g)$ 在 $K$ 上伪凸；$K=E$ 时为全局伪凸。可微凸函数的梯度场给出伪凸对；对处处可微 $f$，全局伪凸等价于其梯度 $g$ 全局伪单调（Karamardian）。此外，伪凸对的驻点 $g(x^*)=0$ 是全局最小点。

#theorem[锚定 Baillon–Haddad 不等式][设 $f$ 的 Fréchet 梯度 $g$ 为 $L$-Lipschitz，$0<L$，$(f,g)$ 在 $E$ 上全局伪凸，且 $g(x^*)=0$。则对所有 $x in E$，
$ norm(g(x))^2 <= L lr(chevron.l g(x), x-x^* chevron.r). $]

例如 $f_0(x)=1-e^(-norm(x)^2/2)$ 的梯度 $g_0(x)=e^(-norm(x)^2/2)x$ 是 $1$-Lipschitz 且全局伪单调，故 $f_0$ 全局伪凸；在非平凡空间中 $f_0$ 并不凸，说明伪凸严格宽于凸性。相反，$-norm(x)^2/2$ 不全局伪凸。
