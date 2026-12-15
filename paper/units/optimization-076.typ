== 鲁棒控制与黎曼优化中的证书

在鲁棒优化中，线性约束对不确定集的全体验证可转化为支撑函数不等式。对 $S subset.eq RR^iota$ 与 $a in RR^iota$，定义
#definition[支撑函数][
$ delta^*(a|S) = op("sup")_(xi in S) a^T xi. $
]
当 $S$ 非空且线性像上有界时，$forall xi in S, a^T xi <= b$ 等价于 $delta^*(a|S) <= b$。记
$ Delta_Gamma = {delta in [0,1]^iota | sum_i delta_i <= Gamma}, quad U(c_0,d,Gamma) = {c_0 + (d_i delta_i)_i | delta in Delta_Gamma}. $
这两类集合分别称为预算多面体与预算不确定集；它们凸、随预算单调，零预算时退化为原点或名义点，整数预算时极点为 $0$-$1$ 向量。一般极点在 $[0,1]$ 中至多有一个分数坐标，并可作互不相交的 $0$-$1$ 分解，故极点集有限；线性最大化在极点上达到。离散预算的子集最大化可化为阈值最小化，Lee--Kwon 约化进一步把阈值指标压缩为 $m$ 及满足 $Gamma <= k < m$ 且 $k-Gamma$ 为偶数的指标，最优值不变。

#theorem[交集支撑函数的精确对偶][
设 $S_1,S_2 subset.eq RR^iota$ 为紧凸集且 $S_1 inter op("int") S_2 != emptyset$。则对任意 $a$，有
$ delta^*(a|S_1 inter S_2) = op("inf")_w (delta^*(w|S_1)+delta^*(a-w|S_2)). $
]
因此交集上的鲁棒线性约束等价于存在 $w$ 使右端不超过 $b$；对变换后的 $l_p$ 球与箱体的交，这一对偶给出有限维线性规划重构。预算多面体上的线性最大化也有强弱对偶，并在极点处达到。

控制方面，连续时间状态空间实现 $(A,B,C,D)$ 的传递矩阵为
$ G(s)=C(s I-A)^(-1)B+D, $
其频率响应为 $G(i omega)$，$H_infinity$ 范数为 $op("sup")_omega norm(G(i omega))$。有限频率网格上的最大值结合 Katz 一阶区间界，可把连续频率上确界化为有限个区间证书；有限个实解析分支的最大值在局部极大点处具有 $C^2$ 正则性。设 $X$ 对称，令
$ M(X)=mat(delim: "(", X A + A^T X + C^T C, X B + C^T D; B^T X + D^T C, D^T D - gamma^2 I). $
#theorem[有界实引理][
对 $gamma>0$，$A$ 为 Hurwitz 稳定且 $op("sup")_omega norm(G(i omega))<gamma$，当且仅当存在对称 $X$ 使 $X$ 正定且 $M(X)$ 负定。严格真情形 $D=0$ 时，三块线性矩阵不等式与两块形式等价。
]

对严格真系统，平方 $H_2$ 范数等于脉冲响应在 $[0,infinity)$ 上的平方 Frobenius 积分，也等于 $op("tr")(C W_c C^T)$，其中 $W_c$ 为可控 Gramian；Hurwitz 稳定性可由严格 Lyapunov 不等式判定，并给出 $H_2$ 上界。全块 $S$-过程则断言：在非空紧致的不确定块集合上，受约束的二次负定性等价于存在分块乘子；空集或非紧致时结论可失效。实解析 Hermitian 矩阵族的 Rellich 局部对角化、全局延拓以及 Puiseux 幂代换分裂，为上述频率证书提供了谱分支的解析基础。

黎曼优化部分考察光滑黎曼流形 $M$。若 $M$ 嵌入有限维欧氏空间，则 $f$ 的黎曼梯度是环境梯度在切空间上的正交投影；沿极小测地线的平行移动定义梯度的 Lipschitz 常数。下述二次上界是核心结果。
#theorem[黎曼下降引理][
若 $M$ 完备且 $f$ 具有 $L$-Lipschitz 黎曼梯度，则对任意 $x in M$ 与 $v in T_x M$，有
$ f(exp_x v) <= f(x) + chevron.l "grad" f(x), v chevron.r + L/2 norm(v)^2. $
]
这里 $exp_x$ 为黎曼指数映射；同一估计对任意径向测地线成立。若进一步满足黎曼 Polyak--Łojasiewicz 不等式
$ 2m(f(x)-f^*) <= norm("grad" f(x))^2 $
且 $m>0$，则临界点给出全局下界，梯度范数控制函数值差距。嵌入子流形的收缩界把欧氏二次上界转为黎曼下降；单位球面上的径向归一化与斜流形上的逐列正交投影给出具体实例。Stiefel 流形上的 Moreau 包络满足一步下降，配合步长 $1/sqrt(t+1)$ 得到非光滑子梯度法的收敛；Bregman Euler--Lagrange 流在 Hessian 上界与径向测地凸性下能量单调，并推出 $O(t^{-p})$ 的收敛速率。
