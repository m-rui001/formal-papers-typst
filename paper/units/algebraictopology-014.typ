== 抽象单纯复形上的离散 Morse 理论

设 $V$ 为顶点集。$V$ 的非空有限子集构成的下闭族称为单纯预复形；若每个顶点各自张成一个零维面，则称其为抽象单纯复形。面 $alpha$ 的余维一上界面是指满足 $alpha subset.eq beta$ 且 $abs(beta) = abs(alpha) + 1$ 的面 $beta$。

#definition[离散 Morse 函数与临界单形][设 $f$ 是 $K$ 的面上的实值函数。对面 $alpha in K$，令 $U(alpha)$ 为满足 $f(beta) <= f(alpha)$ 的余维一上界面 $beta$ 所成的集合，$L(alpha)$ 为满足 $f(gamma) <= f(alpha)$ 的余维一面 $gamma$ 所成的集合。若对每个面 $alpha$ 都有 $U(alpha)$ 与 $L(alpha)$ 均至多含一个元素，则称 $f$ 为离散 Morse 函数；若更有 $U(alpha) = L(alpha) = emptyset$，则称 $alpha$ 为 $f$ 的临界单形。]

Forman 排除引理断言，离散 Morse 函数的任一面不能同时具有上、下两类违规。由此 $f$ 诱导的配对 $W_f = lr(\{ (alpha, beta) | f(beta) <= f(alpha) \})$ 是良定义的。反过来，配对 $W$ 的非平凡 Forman 路径是交替序列 $alpha_0, beta_0, alpha_1, dots.h, beta_r, alpha_(r+1) = alpha_0$，其中 $(alpha_i, beta_i) in W$，而 $alpha_(i+1)$ 是 $beta_i$ 的余维一面且不同于 $alpha_i$；无非平凡闭路径的配对称为离散梯度向量场。

#theorem[Forman 等价定理][设 $W$ 是 $K$ 上的余维一配对。则以下条件等价：存在离散 Morse 函数以 $W$ 为梯度场；$K$ 中不存在非平凡的闭 Forman $W$-路径；由 $W$ 修正的 Hasse 有向图无环。]

#proof[若 $W$ 来自 $f$，则沿任何非平凡 Forman 路径函数值严格下降，路径不可能闭合。反之，由修正 Hasse 图的无环性可对路径长度归纳，构造出沿每条有向边严格下降的实值函数，其梯度场恰为 $W$。]

在抽象复形上，梯度向量场也可表述为面与余维一上界面之间的匹配，其诱导的 Hasse 梯度有向图无环；这一无环性只需排除全部顶点落在相邻两维中的闭有向环。有限复形上的每个离散梯度向量场都由某个离散 Morse 函数实现。若在顶点上取线性序并在增广面偏序集上逐步把 $(sigma, sigma union \{v\})$ 配对，便得到一个无环的贪心匹配：当存在顶点 $x$ 严格小于 $sigma$ 的每个顶点且 $sigma union \{x\}$ 仍是面时，$sigma$ 在贪心匹配中不是临界的。于是满单形没有临界面，而单形边界恰有一个临界面。

设 $R$ 为结合含幺环，$C_q(K; R)$ 为有序单纯链群。梯度提升 $V_q$ 把被配对的 $q$-胞腔 $alpha$（其伴侣为 $beta$）送到 $- lr(chevron.l beta, alpha chevron.r) beta$，未配对边缘 $U_q$ 从 $partial beta$ 中删去已配对低维面的贡献。交替步 $S_q = U_q V_q$ 是幂零的，其指数不超过 $q$-胞腔的个数，故流算子 $F_q = sum_(n=0)^(c_q) S_q^n$ 是 $id - S_q$ 的逆。$F_q(alpha)$ 在 $beta$ 处的系数等于从 $alpha$ 到 $beta$ 的全部下-上交替梯度路径的 Forman 权之和；离散 Morse 边缘系数同样由全体 Morse 边界路径的权相加得到。

#theorem[离散 Morse 链复形][设 $K$ 为有限抽象单纯复形，$V$ 为其离散梯度向量场。以 $V$ 的临界 $q$-胞腔为自由基的链群 $C_q^V(K; R)$ 连同离散 Morse 边缘构成链复形，并且它与有序单纯链复形链同伦等价。]

#proof[取 $P_q$ 为流算子与临界投影的复合，$I_q$ 为临界链的包含，$H_q = V_q F_q$。恒等式 $I P = id - partial H - H partial$ 由交替步的定义逐项验证，而 $P I = id$ 来自流算子在临界链上为恒等。]

#corollary[Morse 不等式与 Euler–Poincaré 恒等式][设 $bb(F)$ 为除环，$c_q$ 为 $V$ 的临界 $q$-胞腔数，$beta_q$ 为 $K$ 关于 $bb(F)$ 的 $q$ 次 Betti 数。则 $beta_q <= c_q$，且 $sum_q (-1)^q c_q = sum_q (-1)^q beta_q = chi(K)$。]

#proof[链同伦等价保持同调，故 $H_q(K; bb(F))$ 是 Morse 链复形同调的商；两个交替和等式则由 Euler–Poincaré 公式分别作用于两个链复形得到。]

可坍缩性有同样的刻画：有限非空预复形可坍缩，当且仅当其增广面集承认无环匹配；此时其多面体可缩，约化 Euler 特征为零。完全匹配给出一个奇偶性障碍，因为承认完全匹配的有限族基数必为偶数；例如三角形边界有七个增广面，因而不可坍缩。

#example[棋盘复形][设 $Delta_(m, k)$ 的顶点为 $m times k$ 棋盘上的方格，面为两两不同行且不同列的非空方格组。它是旗复形，其 $p$-单形个数为 $binom(m, p+1) binom(k, p+1) (p+1)!$，且 $chi(Delta_(m, 2)) = m(3 - m)$。当 $m >= 5$ 时 $beta_2(Delta_(m, 3)) = m(m-2)(m-4) - 1$。]

二元关系也给出这类复形的重要来源：关系左右两侧的 Dowker 复形在每个次数上同调同构，且该同构对关系的包含是自然的。
