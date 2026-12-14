== 评分规则、Stein 位置信息与高斯极值

评分规则是定义在观测与候选分布上的函数，其在真实分布下的期望值不小于在候选分布下的期望值时称为恰当，若唯一则称严格恰当。

#definition[恰当评分与 Hyvärinen 评分][
设 $cal(A)$ 是某可测空间上的一族概率测度。映射 $S$ 称为相对于 $cal(A)$ 的恰当评分规则，如果对所有 $P,Q in cal(A)$ 有
$ integral S(x,P) dif P(x) <= integral S(x,Q) dif P(x) $；
若 $Q != P$ 时严格不等，则称为严格恰当。设 $q$ 为 $bb(R)^m$ 上的严格正光滑密度，令 $nabla "log" q$ 为对数密度梯度，$Delta "log" q$ 为其拉普拉斯。定义 Hyvärinen 评分
$ S_H(x,q) = frac(1,2) norm(nabla "log" q(x))^2 + Delta "log" q(x) $
及 Fisher 散度
$ D_F(p parallel q) = integral frac(1,2) norm(nabla "log" p(x) - nabla "log" q(x))^2 p(x) dif x $。
]

#theorem[得分匹配与严格恰当性][
在 Hyvärinen 正则条件下，期望评分差与 Fisher 散度一致：
$ integral (S_H(x,q)-S_H(x,p)) p(x) dif x = D_F(p parallel q) >= 0 $。
因此真实密度的期望评分不大于任意候选密度；当 $D_F(p parallel q)>0$ 时严格小于。该评分及散度的第二变量均对常数缩放不变。这一恒等式来自高斯分部积分中二阶项与梯度平方项的抵消。
]

在实直线上，平移敏感性由 Stein 恒等式刻画。

#definition[Stein 位置得分][
设 $mu$ 为 $bb(R)$ 上的概率测度。若存在 $rho in L^2(mu)$ 使得对所有有界的 $C^1$ 函数 $phi$（其导数亦有界）有
$ integral phi'(x) dif mu(x) = integral phi(x) rho(x) dif mu(x) $，
则称 $rho$ 为 $mu$ 的 Stein 位置得分，并定义非参数位置 Fisher 信息 $J(mu)=norm(rho)^2$；若不存在则令 $J(mu)=infinity$。
]

位置得分唯一且位置信息严格为正；在仿射变换下按 $a^(-2)$ 缩放。对光滑密度 $f dif x$ 有 $J(f dif x)=integral (f')^2/f$，非退化高斯律满足 $J(N(m,v))=v^(-1)$，点质量的信息为无穷大。更一般的 Stein 权重产生条件期望权重与 Stein 密度，并在 $L^1$ 与 $L^2$ 两种情形分别给出绝对连续表示和唯一的平方可积得分。

#theorem[位置 Cramér–Rao 界与高斯刚性][
设 $mu$ 有 Stein 位置得分且 $id in L^2(mu)$，记 $m=integral x dif mu$ 与 $v="Var"(id;mu)>0$。则
$ integral (x-m) rho(x) dif mu(x) = 1 $，且 $ 1 <= J(mu) v $。
等号成立当且仅当 $mu$ 是均值 $m$、方差 $v$ 的高斯分布。更精确地，
$ integral (rho(x)-frac(x-m,v))^2 dif mu(x) = J(mu) - frac(1,v) $。
]

#theorem[Blachman–Stam 不等式][
设 $mu,nu$ 为 $bb(R)$ 上具有 Stein 位置得分的概率测度，则
$ J(mu)^(-1) + J(nu)^(-1) <= J(mu * nu)^(-1) $，
等价地 $J(mu * nu) <= frac(J(mu)J(nu), J(mu)+J(nu))$；在扩展实数中该式无条件成立。等号当且仅当卷积得分几乎处处等于按逆 Fisher 信息加权的边际得分凸组合。此外，与概率测度作卷积不会增大位置信息，并存在相应的加权 $L^2$ 精确缺陷恒等式。
]

参数模型中，局部平方可微性使 Fisher 信息等于得分函数的 $L^2$ 范数；自然指数族中它等于充分统计量的方差与累积量母函数的二阶导数。广义正态尺度族在 $s,p>0$ 时信息为 $p/s^2$，$n$ 个独立样本为 $n p/s^2$；指数率族对应 $theta^(-2)$ 与 $n theta^(-2)$。多元高斯的 Fisher 矩阵由 Slepian–Bangs 项与协方差项组成，在位置模型中正定当且仅当位置导数单射，并等于高斯 KL 散度沿参数曲线的 Hessian；适当复高斯位置模型具有相同结构。先验与贝叶斯 Fisher 信息给出 van Trees 型下界，余弦平方先验的信息为 $pi^2/r^2$，结合 $L^p$ 最大熵界得到 Efroimovich 与贝叶斯 $L^p$ van Trees 不等式。

在复标量高斯白噪声信道中，转移核为 $K_v(z)=(pi v)^(-1) exp(-norm(z)^2/v)$。均匀有限星座的混合输出确定信道互信息与后验均值最优估计，从而有：

#theorem[复 AWGN 的 I–MMSE 恒等式][
对任意有限非空复星座 $x$ 及 $gamma>0$，以纳特计的互信息 $I(x,gamma)$ 在 $gamma$ 处可导且
$ frac("d","d" gamma) I(x,gamma) = "MMSE"(x,gamma) $。
零信噪比处右极限为零，互信息在 $[0,infinity)$ 上连续且凹；当星座至少取两个不同值时严格递增，并满足 $0 <= I(x,gamma) <= "log" abs(iota)$。该恒等式由后验均值正交性与热核半群性质推出。
]

任意概率测度的高斯卷积在正时间给出归一化光滑密度，满足热方程 $partial_t f_t = frac(1,2) Delta f_t$；即使原测度无矩，对数梯度的各阶矩与 Fisher 信息仍有限，并满足加权拉普拉斯表示。有限混合的拉回信息矩阵保持对称半正定，高斯尾密度上界与占优分量极限控制小尺度行为。
