== 非自治与非阿基米德动力系统

研究局部映射向对角线性部分的逐次形式共轭时，核心障碍来自非线性单项式与目标特征值之间产生的多指标共振。

#definition[多指标共振][
设 $I$ 为有限指标集，$R$ 为交换环，$lambda:I-> R$，$m:I-> bb(N)$ 为多指标。记
$ abs(m)=sum_(i in I) m_i $，
$ lambda^m=product_(i in I) lambda_i^(m_i) $，
并令 $Delta_(m,j)(lambda)=lambda^m-lambda_j$。若 $abs(m)>=2$ 且 $Delta_(m,j)(lambda)=0$，则称 $(m,j)$ 为共振；若不存在这样的多指标与目标坐标，则称 $lambda$ 非共振。若所有 $Delta_(m,j)(lambda)$ 在 $R$ 中可逆，则称其具有单位分母性。
]

相应的齐次方程 $lambda^m c=lambda_j c+b$ 在 $u=Delta_(m,j)(lambda)$ 为可逆元时有唯一解 $c=u^(-1)b$。因此域上非共振恰好等价于所有分母非零，而在交换环上非共振与分母可逆并不相同：例如常数元组 $(2,dots.h,2)$ 在 $bb(Z)$ 上非共振，但 $2^(abs(m))-2$ 不总是单位；任何素数常数元组也非共振。

设 $G$ 为交换群，称 $lambda:I-> G$ 乘法独立，若由 $lambda^a=1$（$a in bb(Z)^I$）可推出 $a=0$。不同的素数在 $bb(Q)^times$ 中给出乘法独立组。

#theorem[线性轨道的 Zariski 稠密性][
设 $I$ 有限，$R$ 为整环，$lambda:I-> R^times$ 乘法独立，且 $y:I-> R$ 的各分量均非零。对对角线性迭代 $Phi_lambda^k(y)_i=lambda_i^k y_i$，任一多项式 $P$ 若在前向轨道的所有点上为零，则 $P=0$。特别地，当 $R=K$ 为域时，该前向轨道在 $K^I$ 中 Zariski 稠密。
]

#proof[
把 $P$ 写成有限和 $sum_m c_m X^m$，代入轨道得到 $sum_m c_m y^m lambda^(k m)$。乘法独立性保证不同的 $m$ 给出互异的 Laurent 单项式，故这些几何序列线性无关；Vandermonde 消元表明每个系数 $c_m y^m$ 均为零，再由 $y_i!=0$ 得到 $c_m=0$。
]

沿 $r$ 维固定子流形时，只需对横向次数 $abs(m)_perp>=2$ 要求横向分母非零；例如 $(1,1,-2,-2)$ 对 $r=2$ 横向非共振，因而若多项式在前向迭代上为零，就沿整条直线 $(y_0,y_1,t y_2,t y_3)$ 恒为零。

非自治标量仿射递推 $x_(t+1)=c x_t+b$ 在 $c!=1$ 时有闭式解
$ x_t=c^t x_0+b frac(1-c^t,1-c) $，
而 $c=1$ 时为 $x_0+t b$。当 $0<=c$ 且初值受控时，一步不等式给出离散比较原理；当 $0<lambda<=1$ 时，耗散递推 $x_(t+1)<=(1-lambda)x_t+b$ 满足统一上界 $x_t<=max(x_0,b/lambda)$，并最终进入 $b/lambda$ 的任意小邻域。$lambda=0$ 且 $b>0$ 时轨道无界，而 $lambda>1$ 可破坏正性，说明这些条件不可随意放宽。

在容量抑制中，Beverton--Holt 响应 $r/(1+alpha x/K)$ 与线性截断 $r max(1-x/K,0)$ 均给出非负且不超过基率 $r$ 的速率，并分别使补充通量 $x r/(1+alpha x/K)$ 不超过 $r K/alpha$、使 $x r max(1-x/K,0)$ 不超过 $r K/4$。对需求 $c_j$ 与总容量 $V$，实现总流为 $min(V,sum_j c_j)$，第 $i$ 个流量按 $c_i/sum_j c_j$ 比例分配；各分量之和恢复总流，超载时恰饱和于 $V$，且每个分量不超过自身需求。

对离散系统 $x_(k+1)=A x_k+B w_k$、$y_k=C x_k+D w_k$，未知输入观测器的线性矩阵不等式解 $(P,Z,mu)$ 要求 $P>0$、$mu>0$，并使相应的耗散块矩阵与性能块矩阵半负定。

#theorem[未知输入观测器与输入重构][
设 $0<alpha<1$，且 $(P,Z,mu)$ 为观测器线性矩阵不等式解。令 $L=P^(-1)Z$、$Q=A-L C$，以 $e_k=hat(x)_k-x_k$ 记误差，则沿 $e_(k+1)=Q e_k+(L D-B)w_k$ 有二次耗散不等式，并成立输出估计 $norm(H e)^2<=mu chevron.l e,P e chevron.r$。因此零初值时 $norm(H e_k)<=sqrt(mu) norm(w)_(infinity)$，一般初值时其前向上极限也不超过该量。以 $J$ 记把 $B,D$ 上下堆叠所得矩阵的 Moore--Penrose 左逆，则估计量 $hat(w)_k=J((hat(x)_(k+1)-A hat(x)_k),(y_k-C hat(x)_k))$ 具有精确误差表示，且当 $k->infinity$ 时误差上极限不超过 $norm(J)(1+norm(A)+norm(C))sqrt(mu)norm(w)_(infinity)$。此外，若 $C$ 有左逆 $K$，则取 $p_0=alpha/(norm(A K D-B)^2+1)$、$P=p_0 I$、$Z=p_0 A K$ 可显式构造解，其增益水平随性能矩阵统一缩放。
]

对预定时间稳定性，令 $V_p(x)=1-upright("e")^(-abs(x)^p)$，其非零点的导数系数为
$ D_p(x)=p upright("e")^(-abs(x)^p) abs(x)^(p-1) op("sgn") x $，
并取反馈 $phi.alt_p(x)=upright("e")^(abs(x)^p)/p abs(x)^(1-p)op("sgn") x$，则恒有精确抵消 $D_p(x)phi.alt_p(x)=1$。当 $p=1$ 时退化为不连续滑模反馈 $upright("e")^(abs(x))op("sgn") x$。

#theorem[预定时间消去与稳定化][
设 $p>0$、$T_c>0$。若连续轨道在 $x(t)!=0$ 处满足 $D_p(x(t))x'(t)<=-1/T_c$，则 $V_p(x(t))$ 在时间 $T_c$ 内降至零，原点随后保持不变，因而相应系统全局固定时间稳定且收敛时间界为 $T_c$；把轨道限制在区域 $D$ 内即得区域相对版本。对 vanishing 扰动 $abs(Delta)<=beta abs(x)$，若 $(p/upright("e"))beta<=k$，则控制器 $-(1/T_c+k)phi.alt_p(x)$ 保持上述消去不等式；对一致有界扰动 $abs(Delta)<=delta<=k$，控制器 $-(1/T_c)phi.alt_p(x)-k op("sgn") x$ 同样有效，$p=1$ 时可用单不连续项实现。
]

最后，对具有强指数二分的非自治线性余循环，谱带条件排除了非双曲的共振交互作用，使非线性移位可与线性部分共轭。

#theorem[谱带线性化][
设实 Banach 空间 $X$ 上的线性等价列关于一列范数具有强指数二分。若线性化的模谱满足谱带、中心谱隙与窄带条件，则充分小的非自治扰动存在全局保纤维 $C^1$ 共轭，将非线性移位化为线性余循环；若只要求在原点可微且局部 Hölder 连续，则在相应谱隙与模条件下仍存在共轭，并在原点处以指定阶相切于恒等映射。零扰动时恒等同胚即为共轭；Hölder 指数上界 $alpha_1<=1$ 以及双曲性条件均不能去掉。
]
