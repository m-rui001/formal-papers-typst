== 布朗随机积分的 $theta$-点近似、随机指数与稳定极限定理

设 $(Omega, cal(F), P)$ 为概率空间，$(cal(F)_t)_(t in bb(R)_(>=0))$ 为滤子，$W$ 为关于该滤子的标准一维布朗运动。固定 $T > 0$，称满足 $tau_0 = 0$、$tau_n = T$ 的递增点列 $tau_0 <= ... <= tau_n$ 为 $[0, T]$ 的单调网格，其网格宽度为 $op("max")_i (tau_(i+1) - tau_i)$；等距二进网格是其中最常用的例子。

#definition[$theta$-点随机和][
对过程 $g$、$X$、网格 $tau$ 与 $theta in bb(R)$，令
$ S^theta (g, X; tau) = sum_(i=0)^(n-1) ((1 - theta) g(tau_i) + theta g(tau_(i+1))) (X(tau_(i+1)) - X(tau_i)) . $
$theta = 0$ 给出左端点 Itô 和，$theta = 1 / 2$ 给出中点 Stratonovich 和，$theta = 1$ 给出右端点和。与之相伴的离散协变差和为
$ C(g, X; tau) = sum_(i=0)^(n-1) (g(tau_(i+1)) - g(tau_i)) (X(tau_(i+1)) - X(tau_i)) . $
]

#lemma[代数分解][
对任意 $theta$ 都有 $S^theta (g, X; tau) = S^0 (g, X; tau) + theta C(g, X; tau)$。取 $g = X$ 得
$ S^theta (X, X; tau) = (X(tau_n)^2 - X(tau_0)^2) / 2 + (theta - 1 / 2) C(X, X; tau) , $
特别地，中点和恰为平方差之半，二次修正项恒为零。
]
#proof[逐项展开即可看出左端点和与右端点和之差正是离散协变差和；对 $g = X$ 再作平方伸缩求和。]

#theorem[布朗运动的 $theta$-点积分与 Itô 公式][
设网格序列的宽度趋于零。则依概率有
$ S^theta (W, W; tau) arrow.r W_T^2 / 2 + (theta - 1 / 2) T , $
并且对任意 $f in C^2(bb(R))$，
$ S^theta (f' (W), W; tau) arrow.r f(W_T) - f(W_0) + (theta - 1 / 2) integral_0^T f''(W_s) dif s . $
取 $theta = 1 / 2$ 即得 Stratonovich 链式法则。若 $X$ 在 $[a, b]$ 上具有路径二次变差，则同样的公式对 $X$ 逐轨道成立；若 $X$ 几乎必然有界变差而 $Y$ 几乎必然连续，则 $C(X, Y; tau) arrow.r 0$，因而 $theta$-点和的极限与 $theta$ 无关。
]
#proof[由分解引理，只需分别确定左端点和的极限与离散协变差和的极限；前者是 Itô 积分的通常逼近，后者由 Taylor 展开与布朗增量的独立增量性给出。等距网格上的均方误差可以精确计算，一般网格再由可加性逼近。]

对局部布朗可积过程 $H$，记 $M_t = integral_0^t H_s dif W_s$，$A_t = integral_0^t H_s^2 dif s$，后者即 $M$ 的二次变差。

#definition[Doléans–Dade 随机指数][
$ cal(E)(H)_t = exp(M_t - A_t / 2) . $
它处处严格为正；常值被积函数的情形与指数鞅一致；停止与取随机指数可交换，即 $cal(E)(H)_(t and tau)$ 与以 $H 1_(lr([0, tau]))$ 为被积函数的随机指数不可区分。乘法恒等式与实幂恒等式同样成立。
]

#theorem[Novikov 判别法][
随机指数 $cal(E)(H)$ 是非负局部鞅，也是超鞅，且 $bb(E) cal(E)(H)_t <= 1$。若
$ bb(E) exp(A_T / 2) < infinity , $
则停止在 $T$ 的过程 $(cal(E)(H)_(t and T))_(t <= T)$ 是期望恒为 $1$ 的真鞅，并在 $L^1(P)$ 中一致可积；若该条件对每个有限的 $T$ 都成立，则 $cal(E)(H)$ 是整体鞅。若 $A_t <= K$ 几乎必然成立，则 $cal(E)(H)$ 是 $L^2$ 鞅且 $bb(E) cal(E)(H)_t^2 <= exp(K)$；更一般地有 $bb(E) cal(E)(H)_T^p <= exp(p (p - 1) K / 2)$。
]
#proof[先由截断与指数矩估计处理二次变差有界的情形；对一般情形取 $r in (0, 1)$ 的缩放指数并作局部化，再由 $L^p$ 界推出 $L^1$ 一致可积性。]

作为随机指数的特征刻画，$Z = cal(E)(H)$ 满足线性随机微分方程 $Z_t = 1 + integral_0^t Z_s H_s dif W_s$，等式在不可区分意义下成立，其中乘积过程 $Z H$ 仍局部布朗可积。

#theorem[稳定鞅中心极限定理][
设 $H^n$ 为局部布朗可积过程。若 $A_T^n = integral_0^T (H_s^n)^2 dif s$ 依概率收敛，而相应的积分与终端 $sigma$-代数 $cal(F)_T^W$ 的协变差消失，则随机积分序列 $(integral_0^t H_s^n dif W_s)_(t <= T)$ 在 $cal(F)_T^W$-稳定意义下收敛到 $sqrt(A_T) B$，其中 $B$ 为与 $cal(F)_T^W$ 独立的布朗运动。多维情形：若各分量间的协变差矩阵收敛到关于子 $sigma$-代数 $cal(G) subset cal(F)_0$ 可测的矩阵 $S$，则向量积分稳定收敛到以 $S$ 为条件协方差的条件高斯混合律；对 $F in cal(G)$ 与 $u in bb(R)^d$，
$ integral_F exp(i lr(chevron.l I_T, u chevron.r)) dif P = integral_F exp(- lr(chevron.l u, S u chevron.r) / 2) dif P . $
]
#proof[关键是自然滤子下布朗指数鞅的 $L^1$ 密度：一致有界的随机变量列若与所有有限线性组合的指数函数 $exp(i sum_j eta_j W_(t_j))$ 的积分都收敛，则它对 $cal(F)_T^W$ 中任意事件以及任意有界可测乘子的积分也收敛。由此可用条件特征函数刻画稳定极限；与独立 $sigma$-代数或独立滤子作滤子扩大不改变布朗运动性质，Itô 积分在更细的滤子下也不变。]

最后，向量值情形的基础设施包括 Itô 分部积分、Carathéodory 可预测性判别与 $L^2$ 极限理论；结合任意 $C^2$ 函数在紧盒上与一、二阶偏导同时被多元多项式一致逼近，以及光滑有界截断与开集的光滑穷竭，可把多布朗驱动的 Itô 过程的乘积法则与多项式 Itô 公式推广到紧立方体上的一致极限，从而得到一般的多元 Itô 公式。
