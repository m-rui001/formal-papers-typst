== 表演性优化与分段线性凸优化

本节讨论决策依赖分布下的表演性优化，以及分段线性凸函数的上境图、对偶与逼近。

#definition[分布敏感度][
设 $X$ 为伪度量空间，$Z$ 为带可测结构的伪度量空间，$D:X -> cal(M)(Z)$ 为测度值映射。若 $epsilon >= 0$ 且对一切 $x,x' in X$ 有
$ W_1(D x, D x') <= epsilon op("dist")(x,x'), $
则称 $D$ 为 $epsilon$-敏感，其中 $W_1$ 为基于耦合的 $1$-Wasserstein 距离。
]

#theorem[敏感期望界][
当 $W_1(mu,nu)<=r$ 时，对任意 $L$-Lipschitz 且关于 $mu,nu$ 可积的 $phi$，有
$ abs(integral phi dif mu - integral phi dif nu) <= L r. $
对 $epsilon$-敏感族 $D$，右端为 $L epsilon op("dist")(x,x')$。在实内积空间中，均值向量 $integral z dif mu$ 的平移也不超过同一上界。此外，对测度取期望保持强凸性与梯度 Lipschitz 性。
]

#proof[
对任意耦合 $pi$，由 $phi$ 的 Lipschitz 性逐点估计 $abs(phi(z)-phi(z'))$，积分后取下确界即得。均值向量界取向量值 $phi(z)=z$；保持性由积分的线性与单调性直接推出。
]

设 $E$ 为完备实内积空间，$l:E times Z -> bb(R)$。定义表演风险与解耦风险
$ V(theta)=integral l(theta,z) dif (D theta), quad F(theta_1,theta_2)=integral l(theta_1,z) dif (D theta_2). $
若 $theta_*$ 最小化 $theta -> F(theta,theta_*)$，则称 $theta_*$ 表演稳定；记 $G(theta)=op("argmin")_(theta') F(theta',theta)$ 为重复风险最小化映射。

#theorem[表演稳定性与压缩][
若 $D$ 为 $epsilon$-敏感，每个 $l(dot,z)$ 为 $mu$-强凸且其梯度 $L$-Lipschitz，并且 $epsilon L < mu$，则存在唯一表演稳定点，且 $G$ 为 $L epsilon / mu$-Lipschitz。阈值 $epsilon L = mu$ 处唯一性可失效。
]

#proof[
冻结目标仍强凸光滑，故极小点唯一。在两个极小点处使用一阶变分不等式，并由敏感期望界比较梯度，得到 $mu norm(G theta-G theta') <= L epsilon norm(theta-theta')$。
]

在乘积希尔伯特空间上，相应表演鞍点问题在同样条件下存在唯一均衡；投影原始—对偶迭代的收缩因子为
$ rho = sqrt(1-2 eta mu + eta^2 L^2)+eta epsilon L, $
当 $eta$ 使 $0<rho<1$ 时线性收敛。半径 $c$ 的范数截断把期望偏差控制在 $max(B-c,0)$ 内；总变差敏感时，有界检验函数的期望差由 $2M beta$ 乘距离控制。

转向分段线性凸优化。对有限指标集 $K$、斜率 $mu_k$ 与阈值 $theta_k$，令
$ p(u)=max(0, max_(k in K) mu_k (u-theta_k)). $
称 $x$ 满足 $p$ 的线性上境图，若 $0<=x$ 且 $mu_k(u-theta_k)<=x$ 对所有 $k in K$ 成立。

#theorem[分段线性上境图与 BPR 切线下界][
对任意 $K$，$p(u)<=x$ 当且仅当上述线性上境图条件成立；若 $x_i$ 是各分量延迟的上境图变量，则
$ sum_i p_i(u_i) <= sum_i x_i, $
且正权重下等号成立当且仅当每个 $x_i=p_i(u_i)$。对 BPR 延迟 $q(u)=tau(1+alpha(u/c)^4)$，其切线 $q(u_0)+q'(u_0)(u-u_0)$ 处处不超过 $q(u)$，严格正参数下仅于 $u=u_0$ 接触。
]

#proof[
上境图等价是最大值的定义；和式界由逐项相加得到，等号条件来自非负权与松弛非负。BPR 切线界即凸性，由四阶项的非负平方分解可见切触唯一性。
]

再设有限指标集 $s$、单价 $c_j$、容量 $C_j$ 与负载 $o$，令
$ L_a(o)=a o - sum_(j in s) max(0,a-c_j) C_j, quad m(o)=max_(j in s) L_(c_j)(o), $
空集时 $m(o)=0$。这是箱约束分配 $0<=phi_j<=C_j$、$sum_(j in s) phi_j=o$ 的线性代价最小值函数。

#theorem[箱约束线性最小化的强对偶][
若 $C_j>=0$ 且 $0<=o<=sum_(j in s) C_j$，则 $m(o)$ 等于所有可行分配 $phi$ 的代价 $sum_(j in s) c_j phi_j$ 的下确界，并由按单价排序的贪心分配达到；任意斜率的支撑线 $L_a(o)$ 在可行负载区间上均不超过 $m(o)$。
]

#proof[
弱对偶由 $L_a(o)<=sum_(j in s) c_j phi_j$ 得到。在断点 $a=c_j$ 处按 $c_j<a$ 取满、$c_j>a$ 取零可实现互补松弛并取等；任意 $a$ 的线位于相邻断点线之下，故最大值 $m$ 控制所有支撑线。
]

对称绝对值包络的正价格 KKT 系统同样迫使上境图变量等于包络值；有限最大仿射函数的最大凸下包络及其极大—极小格表示给出凸表示的闭包性质。最后，紧区间上的连续函数可由分段线性函数一致逼近，相应凸组合混合整数松弛的投影紧致，并且在细分加密下自适应算法有限终止。
