== 分数阶 Caputo 差分与谱配置方法

#definition[Caputo 差分权与算子][
设 $alpha<1$，$tau>0$。归一化 L1 权定义为
$ a_k^((alpha)) = frac((k+1)^(1-alpha)-k^(1-alpha), Gamma(2-alpha)), quad k in bb(N), $
其未归一化形式为 $b_k^((alpha))=Gamma(2-alpha)a_k^((alpha))$。对节点值 $v:bb(N)->bb(R)$，令
$ D_tau^alpha v^n = tau^(-alpha) sum_(k=0)^(n-1) a_(n-1-k)^((alpha))(v_(k+1)-v_k). $
类似地，对 $beta<2$ 取修正 L2 权
$ c_k^((beta)) = frac((k+1)^(2-beta)-k^(2-beta), Gamma(3-beta)), $
并在 $beta=2$ 时对端点作连续约定；修正 L2 算子由二阶差商与初速度修正复合而成。当 $alpha=1$ 时 L1 算子退化为后向差商，当 $beta=2$ 时修正 L2 算子退化为中心二阶差商。
]

#theorem[L1 截断误差与分段线性插值精确性][
设 $0<alpha<1$，$n>=1$。权 $a_k^((alpha))$ 严格为正且严格递减。对 $v in C^2(lr([0, n tau]))$，L1 截断残差 $R^n(v)$ 满足
$ abs(R^n(v)) <= C_alpha (sup_(0 <= t <= n tau) abs(v''(t))) tau^(2-alpha), $
其中
$ C_alpha = frac(1, Gamma(2-alpha)) + frac(1, 8 Gamma(1-alpha)). $
该阶数在 $v(t)=t^2$ 上不可改进，而仿射函数上残差为零。若 $Pi_tau u$ 为节点值的连续分段线性插值，则 $Pi_tau u$ 的左 Caputo 导数在 $n tau$ 处恰等于 $D_tau^alpha u^n$。
]

#proof[
在每一子区间 $[t_(k-1),t_k]$ 上用线性插值误差的二阶积分表示，并将 Caputo 积分拆成单元积分后交换求和，即得权 $a_k^((alpha))$ 与残差的卷积表示。由此得到权的正性、单调性及望远镜部分和；再对核函数用二阶导数上界积分，便得到 $C_alpha tau^(2-alpha)$ 估计。取 $v(t)=t^2$ 时首步残差为 $frac{alpha}{(2-alpha)Gamma(2-alpha)}tau^{2-alpha}$，故阶数尖锐。
]

当 $0<alpha<1$ 时，未归一化权还给出任意实内积空间中序列 $w_0,...,w_N$ 的记忆不等式
$ frac(1,2) sum_(k=0)^N norm(w_k)^2 <= sum_(k=0)^N sum_(j=0)^k b_(k-j)^((alpha)) lr(chevron.l w_j, w_k chevron.r). $
常数 $1/2$ 在 $alpha in (0,1)$ 上一致最优；其核心是指数 Toeplitz 矩阵 $(upright("e")^(-abs(i-j)tau))_(i,j)$ 的 Cholesky 平方和恒等式，该矩阵对每个 $tau>0$ 严格正定。

对扩散波阶 $beta in (1,2)$，修正 L2 权 $c_k^((beta))$ 严格为正且递减，其残差在 $C^2$ 且内部 $C^3$ 的函数上为 $O(tau)$，在所有二次多项式上为零，而在 $v(t)=t^3$ 上非零；并有阶移关系 $c_k^((beta))=a_k^((beta-1))$。

#theorem[Numerov 紧致空间差分][
在步长 $h$ 的均匀网格上令
$ delta_x^2 u_i = frac(u_(i-1)-2u_i+u_(i+1), h^2), quad cal(A)_x u_i = frac(u_(i-1)+10u_i+u_(i+1), 12). $
对 $w in C^6(lr([x_(i-1),x_(i+1)]))$，残差 $R_x[w(x_i)]=cal(A)_x w''(x_i)-delta_x^2 w(x_i)$ 有 Peano 表示
$ R_x[w(x_i)] = frac(h^4,360) integral_0^1 (w^((6))(x_i-s h)+w^((6))(x_i+s h)) theta(s) dif s, $
其中 $theta(s)=(1-s)^3(5-3(1-s)^2)>=0$ 且 $integral_0^1 theta(s) dif s=3/4$。若 $abs(w^((6)))<=M_6$，则
$ abs(R_x[w(x_i)]) <= frac(M_6,240) h^4. $
此界尖锐：$w(x)=x^6$ 时残差为 $3h^4$。算子 $mu cal(A)_x-delta_x^2$ 在齐次 Dirichlet 网格函数上强制，故相应三对角边值问题唯一可解。
]

#theorem[投影与迭代投影的误差分解][
设 $E$ 为 Banach 空间，$P,K$ 为连续线性算子。令 Kulkarni 修正算子 $K^M=P K+K P-P K P$。若 $I-P K$ 可逆，配置解 $u^C$ 与 Sloan 迭代解 $u^S=K u^C+f$ 分别满足
$ (I-P K)(phi-u^C)=(I-P)phi, quad (I-K P)(phi-u^S)=K(I-P)phi, $
而修正投影误差满足 $(I-K^M)(phi-u^M)=(I-P)K(I-P)phi$。此外 $I-P K$ 可逆当且仅当 $I-K P$ 可逆，且
$ (I-K P)^(-1)=I+K(I-P K)^(-1)P. $
对算子列 $P_n$，若 $I-K$ 可逆、$norm((I-P_n)K)->0$ 且 $P_n$ 最终有界，则 $I-P_n K$、$I-K P_n$、$I-K_n^M$ 最终均可逆，并存在与 $n$ 无关的常数 $C$，使配置解与 Sloan 迭代解满足
$ norm(phi-u_n^C)<=C norm((I-P_n)phi), quad norm(phi-u_n^S)<=C norm(K(I-P_n)phi), $
Kulkarni 迭代投影也给出以 $norm((I-P_n)K(I-P_n)phi)$ 控制的同类估计。
]

#proposition[谱配置与不定积分矩阵][
Chebyshev–Lobatto 节点上的离散余弦变换给出 Vandermonde 矩阵的精确双侧逆，因此物理微分矩阵 $D_n=V_n D_n^((m))C_n$ 对次数不超过 $n$ 的多项式精确；经 $C^1$ 单调映射复合后，可用链式法则在像点恢复一阶导数。加权 Lagrange 向前、向后不定积分矩阵 $A^+$、$A^-$ 满足 $A^++A^-$ 为秩一常列矩阵，且在区间反射对称下互为共轭，故具有相同的复谱。对正权与正交多项式零点，Stenger 谱正性猜想断言相应向前积分矩阵的谱位于右半平面；其秩一、二情形已无条件成立。Gauss–Legendre 情形给出全阶右半平面谱定位、非奇异性以及低秩严格谱正性，而五点等距节点给出尖锐反例。正弦配置中，离散正弦变换正交化，Dirichlet Laplace 逆的谱矩阵 $Theta_m$ 对称正定；奇 $2b$-周期正弦三角插值存在唯一，三角反导数空间由等距半周期网格上的第一、二阶数据双射决定，所得一阶谱微分矩阵精确作用于相应模态与仿射函数。
]
