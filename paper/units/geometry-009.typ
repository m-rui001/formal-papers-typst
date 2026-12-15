== 复几何中的蒙日–安培方程与 $k$-Hessian 理论

设 $M$ 为复 $n$ 维流形。在局部复基 $(e_alpha)$ 下，Wirtinger 导数为
$ partial_alpha f = frac(1,2)(D_(e_alpha) f - i D_(i e_alpha) f), quad partial_(overline(beta)) f = frac(1,2)(D_(e_beta) f + i D_(i e_beta) f). $
它们满足乘积法则与混合偏导交换性。对实二形式 $eta$，定义其埃尔米特矩阵
$ H_(alpha beta)(eta) = eta(e_alpha, i e_beta) - i eta(e_alpha, e_beta). $
当 $eta$ 为 $J$-不变且驯服复结构时，$H(eta)$ 正定；在基变换下它按 $P^T H(eta) overline(P)$ 变换。这一表示把外幂的积分与逐点比值化为行列式和迹的计算。

#definition[复 Hessian 与 $k$-正性][
设 $(M,sigma)$ 为复 $n$ 维凯勒流形。对实值光滑函数 $phi$，令 $sigma_phi = sigma + i partial overline(partial) phi$；若 $H(sigma_phi)$ 正定，则称 $phi$ 为凯勒势，并定义体积比
$ R_sigma(tau) = frac(tau^n, sigma^n). $
在局部坐标中，$H(i partial overline(partial) phi)_(alpha beta) = 2 partial_alpha partial_(overline(beta)) phi$。对 $J$-不变实二形式 $alpha$ 及 $1 <= k <= n$，令
$ F_k(alpha) = frac(alpha^k and sigma^(n-k), sigma^n). $
在同时对角化下，若 $alpha$ 的特征值为 $lambda$，则 $F_k(alpha) = e_k(lambda) \/ binom(n, k)$，其中 $e_j$ 是 $j$ 次初等对称多项式。称 $alpha$ 为 $k$-正，若 $F_j(alpha)>0$ 对所有 $1 <= j <= k$ 成立；这等价于 $lambda$ 逐点属于 Gårding 锥
$ Gamma_k = lr(\{ lambda in bb(R)^n | e_j(lambda)>0, thin 1 <= j <= k \}). $
]

#lemma[楔积比的基本性质][
记 $F_k(beta, alpha) = (beta and alpha^(k-1) and sigma^(n-k)) \/ sigma^n$。若 $alpha,beta$ 为 $k$-正，则 $alpha + t beta$ 在 $t=0$ 处仍为 $k$-正，且 $F_k(alpha + t beta)$ 在该处的导数为 $k F_k(beta, alpha)$。进一步，
$ F_k(alpha)^((k-1)/k) F_k(beta)^(1/k) <= F_k(beta, alpha), $
并且对 $r in [0,1]$，
$ (1-r) F_k(alpha)^(1/k) + r F_k(beta)^(1/k) <= F_k((1-r)alpha + r beta)^(1/k). $
若 $beta$ 为 $J$-不变非负形式，则 $k$-正性与 $F_k$ 均关于 $alpha$ 单调不减。
]

#theorem[Aubin–Yau 先验估计与负一阶陈类情形][
设 $(M,sigma)$ 为紧致连通凯勒流形。考虑连续路径上的复蒙日–安培方程
$ log R_sigma(sigma_phi) = phi + t f, quad t in [0,1]. $
对所有光滑解，存在与 $t$ 及解无关的常数，使 $abs(phi) <= C$、$C^2$ 拉普拉斯估计及 $C^(2,alpha)$ 估计成立；任一 $C^(2,alpha)$ 解必自动光滑。若 Ricci 形式满足 $[rho_sigma] = lambda [sigma]$ 且 $lambda < 0$，则存在唯一凯勒势（相差常数）使所得凯勒形式具有常负 Ricci 因子 $lambda$。
]

#proof[
关键是先建立与路径参数无关的估计，再用连续性方法处理解集。最大原理给出 $C^0$ 界；Aubin–Yau 逐点拉普拉斯不等式控制复 Hessian，结合 Krylov–Safonov 与 Evans–Krylov 振荡估计得到 $C^(2,alpha)$ 界，而 Schauder 估计与差商迭代把正则性提升到任意阶。令 $S$ 为存在光滑解的 $t$ 之集合：$0 in S$；线性化算子的可逆性给出开性；一致先验估计与紧性经 Arzelà–Ascoli 给出闭性。由于 $[0,1]$ 连通，$S=[0,1]$，解的唯一性由蒙日–安培方程的最大原理得到。
]

#theorem[Calabi 猜想与 Ricci 平坦唯一性][
设 $(M,sigma)$ 为紧致连通凯勒流形，$rho$ 为与 $rho_sigma$ 同调的光滑闭实 $(1,1)$ 形式。则在同一凯勒类中存在唯一凯勒形式 $tau$，其 Ricci 形式为 $rho$。特别地，若 $c_1(M)=0$，则存在唯一 Ricci 平坦凯勒形式；它保持归一化总体积，且数量曲率恒为零。若 $rho_sigma = lambda sigma$ 且 $lambda < 0$，则得到唯一的负常数凯勒–爱因斯坦形式。
]

#corollary[$k$-Hessian 方程的解与比较][
对 $1 <= k <= n$，$k$-Hessian 方程具有质量不变性：闭 $J$-不变形式的 $i partial overline(partial)$-扰动不改变相应楔积比的积分。其线性化算子自伴且零均值；若方程存在光滑解，则解在相差全局常数的意义下唯一，并满足子水平集比较原理。其中 $k=1$ 与 $k=n$ 情形无条件可解，而 $k=n$ 正是蒙日–安培方程。
]
