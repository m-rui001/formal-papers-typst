== 尖峰样本协方差与 Marchenko–Pastur 谱理论

设 $gamma >= 0$，记 $a_-(gamma) = (1 - sqrt(gamma))^2$，$a_+(gamma) = (1 + sqrt(gamma))^2$。

#definition[Marchenko–Pastur 律与主势函数][
参数为 $gamma$ 的 Marchenko–Pastur 律在 $(a_-(gamma), a_+(gamma))$ 上的密度为 $frac(sqrt((x - a_-(gamma))(a_+(gamma) - x)), 2 pi gamma x)$，其余处为零；当 $0 < gamma < 1$ 时它在 $0$ 处还带有质量 $1 - gamma^(-1)$。其 Stieltjes 变换在 $z > a_+(gamma)$ 处由
$ m_gamma(z) = -frac(z + gamma - 1 - sqrt((z - a_-(gamma))(z - a_+(gamma))), 2 gamma z) $
给出（$gamma = 0$ 时取 $m_0(z) = (1 - z)^(-1)$），并定义主势函数 $psi_gamma(z) = -z m_gamma(z)$。
]

该测度是概率测度当且仅当 $gamma >= 0$；其支集含于 $[0, a_+(gamma)]$，一阶矩恒为 $1$。

#lemma[主势函数的二次恒等式与值域][
若 $0 <= gamma$ 且 $z > a_+(gamma)$，则 $gamma z m_gamma(z)^2 + (z + gamma - 1) m_gamma(z) + 1 = 0$。函数 $m_gamma$ 在 $(a_+(gamma), infinity)$ 上严格递增，$psi_gamma$ 严格递减；当 $gamma > 0$ 时
$ psi_gamma((a_+(gamma), infinity)) = (1, 1 + gamma^(-1/2)) $，
而 $gamma = 0$ 时该值域为 $(1, infinity)$。
]
#proof[将密度代入积分即得二次恒等式；对它求导并利用根式在区间内的正性得到单调性，再由两端极限定出值域。]

设 $v$ 为 $bb(R)^p$ 中的单位向量。秩一尖峰总体协方差矩阵为 $Sigma(sigma^2, theta, v) = sigma^2 I + theta v v^*$，其对称着色算子为 $L = sqrt(sigma^2) I + (sqrt(sigma^2 + theta) - sqrt(sigma^2)) v v^*$，满足 $L^2 = Sigma$。二者的逆由 Sherman–Morrison 公式显式给出，行列式与正半定性的刻画同样可以显式写出。当 $theta >= 0$ 时，$Sigma$ 的最大特征值为 $sigma^2 + theta$，其余特征值均为 $sigma^2$；有限个尖峰的情形由 $sigma^2 I + V D V^*$ 给出，其中 $D$ 为对角阵，其谱结构与行列式公式是秩一情形的直接推广。

#theorem[尖峰样本矩阵的长期方程][
设 $S$ 为 $p times p$ 矩阵，$v$ 为单位向量，$theta > -1$ 且 $theta != 0$，并令 $hat(S) = L(1, theta, v) S L(1, theta, v)$。若 $z$ 不属于 $S$ 的谱，则 $z$ 属于 $hat(S)$ 的谱当且仅当
$ -z lr(chevron.l v, (S - z I)^(-1) v chevron.r) = 1 + theta^(-1) $。
若 $S$ 为厄米矩阵，$lambda$ 为 $hat(S)$ 的特征值且不在 $S$ 的谱中，则相应的特征向量都落在 $L^(-1)(S - lambda I)^(-1) v$ 张成的一维子空间内，与 $v$ 的内积非零；对单位特征向量 $u$ 有
$ abs(lr(chevron.l v, u chevron.r))^2 = frac(1 + theta, theta (theta lambda^2 norm((S - lambda I)^(-1) v)^2 - (1 + theta))) $。
]
#proof[着色算子可逆，故 $hat(S)$ 与 $S Sigma(1, theta, v)$ 相似，特征多项式相同；再按 Weinstein–Aronszajn 恒等式分解秩一扰动的行列式即得长期方程。特征向量的结论由解线性方程组并对预解式二次型求导得到。]

在有限样本上，着色扰动满足 $norm(hat(S) - Sigma) <= (sigma^2 + theta) norm(S - I)$，结合 Weyl 不等式与 Davis–Kahan 定理即给出特征值与主特征向量的稳定性。

一般总体谱分布的情形由 Silverstein 方程刻画：设 $H$ 为支撑紧含于 $[0, infinity)$ 的概率测度，$c >= 0$，则
$ -frac(1, m(z)) = z - c integral frac(t, 1 + t m(z)) dif H(t) $
在上半平面有唯一满足 $op("Im") m(z) > 0$ 的解，该解全纯并唯一确定广义 Marchenko–Pastur 概率测度。当 $c > 0$，且 $x_0$ 位于 $H$ 的上支撑边缘右侧并满足 $c integral (t / (x_0 - t))^2 dif H(t) < 1$ 时，$x_0$ 是该测度上边缘的一个上界。

#theorem[各向异性 Marchenko–Pastur 律与广义 BBP 相变][
设 $p_k / n_k -> c > 0$ 且样本量严格递增，$Z_k$ 为条目相互独立、零均值、单位方差且四阶矩一致有界的随机矩阵，$A_k$ 为半正定总体协方差矩阵，其算子范数一致有界且经验谱分布收敛于 $H$。令 $S_k = A_k^(1/2) S(Z_k) A_k^(1/2)$，则几乎必然地 $S_k$ 的经验谱分布弱收敛于参数为 $c$ 与 $H$ 的广义 Marchenko–Pastur 律。若 $A_k$ 另有 $r$ 个固定尖峰 $alpha_1 >= dots >= alpha_r$ 位于 $H$ 的上支撑边缘之上，则超临界尖峰对应的样本特征值几乎必然收敛到由 Silverstein 方程在实轴上确定的离群位置，临界与亚临界尖峰以及最大的非尖峰特征值则收敛到广义 Marchenko–Pastur 律的上边缘。
]
#proof[先逐元素截断并标准化，把问题化为有界四阶矩情形；借助留一列分解、二次型的高阶矩不等式与 Efron–Stein 方差估计得到预解式的确定性等价。随后在谱边缘附近用差分 Poisson 核控制支撑外的特征值个数，并以三十二阶矩的鞅 Rosenthal 估计完成自举。]

去掉条目独立性，或去掉“最大的非尖峰总体特征值收敛到 $H$ 的上支撑边缘”这一无离群条件，结论均不成立；相应的反例由所有条目取同一个 Rademacher 变量的矩阵给出。

当 $H$ 为 $1$ 处的点质量时，临界尖峰强度为 $theta_c(gamma) = sqrt(gamma)$。对 $theta > sqrt(gamma)$，离群位置为 $lambda_"BBP" = (1 + theta)(1 + gamma / theta)$，特征向量对齐度为 $frac(theta^2 - gamma, theta(theta + gamma))$，二者由 $m_gamma(lambda_"BBP") = -(theta + gamma)^(-1)$ 与长期方程相互刻画。映射 $theta |-> lambda_"BBP"$ 是 $(sqrt(gamma), infinity)$ 到 $(a_+(gamma), infinity)$ 的严格递增保序同构，其逆为 $hat(theta)(gamma, lambda) = frac(lambda - 1 - gamma + sqrt((lambda - a_-(gamma))(lambda - a_+(gamma))), 2)$。

#corollary[最优秩一收缩][
设 $gamma > 0$ 且 $theta > sqrt(gamma)$。用方向 $u$ 的秩一尖峰逼近方向 $v$ 的尖峰时，Frobenius 风险在幅度 $theta abs(lr(chevron.l v, u chevron.r))^2$ 处取得唯一最小值；相应的特征值收缩估计在 $lambda_"BBP"$ 处取 $1 + frac(theta^2 - gamma, theta + gamma)$，它严格小于总体尖峰特征值 $1 + theta$，而 $lambda_"BBP"$ 严格大于 $1 + theta$。
]
