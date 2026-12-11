== Wald、Rao 与 Wilks 统计量的渐近等价

设 $I_0$ 为有限指标集，其基数记为 $p$，参数空间为 $bb(R)^(I_0)$，赋标准欧氏内积。对实矩阵 $A$ 与向量 $x$ 记 $Q_A(x) = chevron.l x, A x chevron.r$；当 $S$ 对称正定时，称 $q_S(x) = chevron.l x, S^(-1) x chevron.r$ 为 $S$ 相应的 Mahalanobis 二次型。若 $S^(1/2)$ 为 $S$ 的正定平方根，则 $S^(-1/2)$ 对称正定，并有白化表示
$ q_S(x) = norm(S^(-1/2) x)^2 . $
因此 $q_S$ 处处非负，且仅在 $x = 0$ 处取零值。

#definition[经典二次型统计量][
设 $theta_0$ 为零假设下的参数值，$hat(theta)$ 为估计量，$hat(I)$ 为信息矩阵的估计，$Delta$ 为得分向量，$ell$ 为对数似然函数，$r > 0$ 为局部化速率。分别称
$ W = chevron.l r (hat(theta) - theta_0), hat(I) r (hat(theta) - theta_0) chevron.r , $
$ R = chevron.l Delta, hat(I)^(-1) Delta chevron.r , $
$ L = 2 (ell(hat(theta)) - ell(theta_0)) $
为 Wald 统计量、Rao 得分统计量与 Wilks 似然比统计量。
]

#theorem[高斯 Mahalanobis 型的精确卡方分布][
设 $S$ 对称正定，$X$ 服从均值为 $m$、协方差为 $S$ 的多元高斯分布。则 $q_S(X)$ 服从自由度为 $p$、非中心参数为 $q_S(m)$ 的非中心卡方分布；特别地，当 $m = 0$ 时，$q_S(X)$ 服从自由度为 $p$ 的中心卡方分布。
]
#proof[映射 $x mapsto S^(-1/2) x$ 把该高斯分布推前为均值 $S^(-1/2) m$、协方差为单位阵的高斯分布，于是 $q_S(X)$ 是 $p$ 个独立高斯分量平方之和，其非中心参数为 $norm(S^(-1/2) m)^2 = q_S(m)$。]

以下设 $(P_i)$ 为一列概率测度，下标 $i$ 沿一条趋于无穷的指标列取值；依分布收敛记作 $arrow.r.squiggly$，依概率收敛记作 $arrow.r^(P)$。有限维矩阵的逐元素依概率收敛与按元素范数的依概率收敛互相等价，并且逐元素收敛满足连续映射定理；依概率收敛到零的量对加法封闭，差值收敛的传递性也成立。

#lemma[二次型的随机矩阵扰动][
若 $X_i arrow.r.squiggly Z$，且矩阵列 $A_i$ 逐元素依概率收敛于 $A_0$，则
$ chevron.l X_i, A_i X_i chevron.r - chevron.l X_i, A_0 X_i chevron.r arrow.r^(P) 0 . $
]
#proof[差值等于 $chevron.l X_i, (A_i - A_0) X_i chevron.r$。依分布收敛保证 $norm(X_i)$ 依概率有界，再对二次型应用逐元素收敛的连续映射即得。]

#theorem[三类统计量的渐近等价][
设 $Delta_i arrow.r.squiggly Z$；信息矩阵估计 $hat(I)_i$ 逐元素依概率收敛于对称正定矩阵 $I_0$；有效 Bahadur 展开 $r_i (hat(theta)_i - theta_0) - I_0^(-1) Delta_i arrow.r^(P) 0$ 成立；并设对数似然具有二次展开。则 $W_i$、$R_i$ 与 $L_i$ 均与先知得分二次型 $chevron.l Delta_i, I_0^(-1) Delta_i chevron.r$ 相差依概率趋于零的量，因而三者两两之差均依概率趋于零。
]
#proof[连续映射定理给出 $hat(I)_i^(-1) arrow.r^(P) I_0^(-1)$，结合上一引理即得 $R_i$ 的结论。将 Bahadur 展开代入 $W_i$ 并使用 $hat(I)_i arrow.r^(P) I_0$ 得 $W_i$ 的结论；二次展开把 $L_i$ 写成关于 $r_i (hat(theta)_i - theta_0)$ 的二次型，再代入同一展开即可。]

#theorem[Pitman 局部备择下的极限分布][
若进一步 $Delta_i arrow.r.squiggly N(I_0 h, I_0)$，则 $W_i$、$R_i$ 与 $L_i$ 均依分布收敛于自由度为 $p$、非中心参数为 $chevron.l h, I_0 h chevron.r$ 的非中心卡方分布。特别地，在零假设 $h = 0$ 下，三者均依分布收敛于自由度为 $p$ 的中心卡方分布。
]
#proof[先知二次型正是 $q_(I_0)(Delta_i)$，由精确卡方分布定理及非中心卡方族的极限稳定性得到它的极限；再用渐近等价性，并把极限变量替换为具有相同分布的随机变量。]

最后考虑光滑的复合约束。设 $psi : bb(R)^(I_0) -> bb(R)^(K_0)$ 在 $theta_0$ 处 Fréchet 可微，导数为 $J$，记 $V_psi = J I_0^(-1) J^T$。相应的复合约束 Wald 统计量为
$ W_psi = chevron.l r (psi(hat(theta)) - psi(theta_0)), hat(V)^(-1) r (psi(hat(theta)) - psi(theta_0)) chevron.r , $
其中 $hat(V)$ 是 $V_psi$ 的相合估计。

#theorem[复合约束 Wald 统计量的极限][
设 $V_psi$ 非奇异，$hat(V)_i$ 逐元素依概率收敛于 $V_psi$，且 $Delta_i arrow.r.squiggly N(I_0 h, I_0)$。则 $W_psi$ 依分布收敛于自由度为 $|K_0|$ 的非中心卡方分布，其非中心参数是 $J h$ 关于 $V_psi$ 的 Mahalanobis 二次型；当 $h = 0$ 时该极限是自由度为 $|K_0|$ 的中心卡方分布。
]
#proof[由 $psi$ 在 $theta_0$ 处的可微性，$psi(hat(theta)_i) - psi(theta_0)$ 与 $J (hat(theta)_i - theta_0)$ 相差高阶小量。代入 Bahadur 展开与 $Delta_i$ 的极限分布，并对二次型应用随机矩阵扰动引理即可。]
