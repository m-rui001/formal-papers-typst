== 多元随机微分方程的欧拉–丸山格式与强解

设 $(Omega, cal(F), P)$ 为带滤流的概率空间，$W^{(1)}, dots, W^{(m)}$ 为 $m$ 个相互独立且适应于该滤流的布朗运动。考虑 $bb(R)^d$ 上的随机微分方程
$ dif X_t = a(t, X_t) dif t + b(t, X_t) dif W_t , quad X_0 = x_0 , $
其中漂移 $a(t, x)$ 取值于 $bb(R)^d$，扩散 $b(t, x)$ 为 $d times m$ 矩阵，矩阵空间以 Frobenius 范数度量。对矩阵值的被积过程 $Phi$，记 $I_t(Phi) = integral_0^t Phi_s dif W_s$ 为向量值 Itô 积分；它按坐标定义，并可由初等增益过程逼近。

#definition[强解][过程 $X : [0, infinity) times Omega -> bb(R)^d$ 称为上述方程的强解，若它几乎必然具有连续样本轨道、逐坐标强可预测、每个时刻属于 $L^2(P)$，$X_0 = x_0$ 几乎必然成立，并且对每个坐标 $i$ 与每个 $t >= 0$，
$ X_t^i = x_0^i + integral_0^t a_i(s, X_s) dif s + sum_k integral_0^t b_(i k)(s, X_s) dif W_s^{(k)} quad "a.s." $
]

以下设系数不显含时间。给定 $[0, T]$ 的单调分割 $tau_0 = 0 < tau_1 < dots < tau_n = T$，记 $Delta tau_k = tau_(k+1) - tau_k$，$Delta W_k = W_(tau_(k+1)) - W_(tau_k)$。

#definition[欧拉–丸山格式][由 $Y_0 = X_0$ 出发，网格迭代定义为
$ Y_(k+1) = Y_k + a(Y_k) Delta tau_k + b(Y_k) Delta W_k . $
在每个子区间 $[tau_k, tau_(k+1)]$ 上令
$ bar(Y)_t = Y_k + a(Y_k)(t - tau_k) + b(Y_k)(W_t - W_(tau_k)) , $
所得过程称为连续时间的欧拉–丸山插值；它在每个网格点 $tau_k$ 处与网格迭代逐点相等，扩散项消失时则退化为初值加漂移之和。
]

格式的分析依赖于两类工具。其一是向量值的矩估计：若 $2 <= p$，由坐标分量上的 Burkholder–Davis–Gundy 不等式与范数比较，存在只依赖于 $d, m, p$ 的常数 $C_(d m p)$，使得
$ bb(E) norm(I_t(Phi))^p <= C_(d m p) bb(E) lr(( integral_0^t norm(Phi_s)_F^2 dif s ))^(p / 2) . $
其二是积分型 Grönwall 不等式。

#lemma[积分型 Grönwall 不等式][设 $phi : bb(R) -> bb(R)$ 单调且在 $[0, T]$ 上有上界，$B >= 0$。若对一切 $t in [0, T]$ 有
$ phi(t) <= A + B integral_0^t phi(s) dif s , $
则 $phi(t) <= A e^(B t)$。
]

#proof[对积分不等式作 Picard 迭代，逐步代入，并利用 $phi$ 的单调性与有界性控制余项。]

设 $a, b$ 满足线性增长条件 $norm(a(x)) <= C_a (1 + norm(x))$ 与 $norm(b(x))_F <= C_b (1 + norm(x))$，其中 $C_a, C_b >= 0$。则每个网格迭代与连续插值都适应于滤流，并且属于 $L^p$（$2 <= p$）。

#theorem[一致 $L^p$ 矩界][在上述线性增长条件下，存在只依赖于 $d, m, p, T, C_a, C_b$ 与 $bb(E) norm(X_0)^p$ 的常数 $M$，使得对 $[0, T]$ 的任意单调分割与任意 $t in [0, T]$ 都有
$ bb(E) norm(bar(Y)_t)^p <= M ; $
其指数增长速率由 $6^(p-1)(T^(p-1) C_a^p + C_(d m p) T^(p / 2 - 1) C_b^p)$ 给出。
]

#proof[将一步增量分为漂移与扩散两部分，漂移部分用 Hölder 不等式，扩散部分用向量值 Burkholder–Davis–Gundy 不等式，再对所得积分不等式应用 Grönwall 引理。]

若 $a, b$ 还全局 Lipschitz，Lipschitz 常数分别为 $L_a, L_b$，且 $X_0 in L^p$，则强解本身满足 $X_t in L^p$ 并具有与网格无关的一致矩界。

#theorem[强 $L^p$ 收敛][设 $2 <= p$，$a, b$ 全局 Lipschitz 且具有线性增长。对最大步长不超过 $h$ 的任意单调分割，误差的漂移部分为 $O(h^p)$，扩散部分为 $O(C_b^p h^(p / 2))$。特别地，在均匀网格 $t_k = k T / n$ 上存在只依赖于 $d, m, p, T, L_a, L_b, C_a, C_b$ 与初值矩的常数 $K$，使得
$ bb(E) norm(bar(Y)_t - X_t)^p <= K n^(-p / 2) , quad t in [0, T] ; $
在终端网格点 $T$ 处，网格迭代满足同样的估计。
]

#proof[将误差按时间区间分解；漂移部分用 Lipschitz 条件与 Hölder 不等式，扩散部分用向量值 Burkholder–Davis–Gundy 不等式与 Itô 等距，再结合强解与格式的一致矩界并应用 Grönwall 不等式。]

#theorem[强解的存在唯一性][设系数关于 $(t, x)$ 连续，并在每个紧时段 $[0, T]$ 上关于空间变量满足局部 Lipschitz 条件。则任两个具有相同初值的强解不可区分；并且由 $X^{(0)} = x_0$ 与
$ X^(n+1)_t = x_0 + integral_0^t a(s, X^(n)_s) dif s + integral_0^t b(s, X^(n)_s) dif W_s $
给出的 Picard 迭代在每个紧时段上一致 $L^2$ 收敛，其极限是原方程的强解。
]

#proof[唯一性由两个解之差的 $L^2$ 估计、Doob 的 $L^2$ 极大不等式与 Grönwall 不等式得到；存在性则对 Picard 迭代作一致的 $L^2$ 估计以得到柯西列，取极限后验证积分方程。]

在典范维纳空间上，上述 Picard 极限给出具体的强解，且任一强解与它不可区分。若扩散系数恒为零，则格式退化为确定性的欧拉格式，其强 $L^p$ 误差在均匀网格上改进为 $O(n^(-p))$。
