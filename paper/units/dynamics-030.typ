== 双曲动力系统中的锥场、分裂与线性化

设 $E_s,E_u$ 为实 Banach 空间。对 $gamma>0$，定义 $gamma$-不稳定锥及不稳定 Lipschitz 图
$ cal(C)_gamma^u = lr(\{ (v_s,v_u) in E_s times E_u | norm(v_s) <= gamma norm(v_u) \}), quad Gamma^u(sigma) = lr(\{ (x,y) | x = sigma(y) \}). $
稳定图类似。若两图的 Lipschitz 常数乘积小于 $1$，则其横截相交于唯一点。称映射 $F$ 为 $(gamma,mu)$-锥扩张，若它把锥内点对的差仍送入该锥，并把 $E_u$ 分量之差至少放大 $mu$ 倍。

考察分块扰动
$ F(x,y) = lr(A_s x + N_1(x,y), A_u y + N_2(x,y)). $

#theorem[全局 Hadamard–Perron 图变换][
  设 $0 < gamma <= 1$，$N$ 为 $epsilon.alt$-Lipschitz，$norm(A_s) <= alpha$，且对一切 $y_1,y_2$ 有 $norm(A_u y_1 - A_u y_2) >= beta norm(y_1-y_2)$。若 $beta - epsilon > 1$ 且 $theta = alpha + epsilon (1+gamma) < 1$，则 $F$ 具有均匀不稳定锥扩张；图变换在有界 $gamma$-Lipschitz 函数空间上以 $theta$ 压缩，其唯一不动点 $sigma_0$ 给出 $F$ 不变的唯一不稳定图 $Gamma^u(sigma_0)$。
]
#proof[
  关键是把一个图送到其 $F$-像所确定的图。锥条件保证像仍横截，$beta-epsilon$ 的下界控制新斜率的 Lipschitz 常数，而 $A_s$ 与扰动估计给出压缩率 $theta$；不动点方程正是图的不变性。
]

在双曲不动点附近，径向截断把 $C^1$ 余项化为全局有界 Lipschitz 扰动，故得到与线性稳定、不稳定子空间相切的局部流形。若中心方向不必收缩，只需 $norm(A_(c s)) <= alpha < beta$、$norm(A_u^(-1)) <= beta^(-1)$ 且 $beta > 1$；此时图不变性仍成立，且一切 $E_u$ 分量有界的正轨道都落在所得中心稳定图上。

称自同构 $T$ 与幂等投影 $P$ 具有离散指数二分，若 $T P = P T$，且存在 $C >= 1$、$0 < lambda < 1$ 使
$ norm(T^n(P v)) <= C lambda^n norm(v), quad norm((T^(-1))^n (v-P v)) <= C lambda^n norm(v) $
对所有 $n in bb(N)$、$v in E$ 成立。

#theorem[指数二分、适应范数与 Green 算子][
  此时 $op("range") P$ 恰为前向轨道有界的向量集合，$op("ker") P$ 恰为后向轨道有界者，而双边有界轨道只有零轨道。Mather 适应范数在 $lambda <= rho$ 时与原有范数等价，并使一步收缩不超过 $rho$。对有界双边序列上的差分算子 $Delta_T eta(n) = eta(n) - T eta(n-1)$，由前向、后向两个收敛级数拼成的 Green 算子是它的连续线性逆。
]

对双无限线性自同构余循环 $T(i)$ 及参考分裂 $Phi : E_s times E_u -> V$，若存在 $(alpha,beta,mu)$-不变锥场，其中 $0<alpha<1$、$0<beta<1$、$mu>1$，则有如下分裂。

#theorem[Alekseev 锥场分裂][
  存在 $delta>0$ 及双无限 $T$-不变直和分裂 $V = E_u(i) + E_s(i)$。不稳定空间由 $alpha$-有界极限斜率 $L : E_u -> E_s$ 生成，维数保持，并在反向以 $mu$ 收缩；稳定空间由时间反演得到。时间反演交换 $alpha,beta$ 而保持 $mu$，两类子空间具有统一角分离 $delta$。
]

#theorem[Moser 同伦与 Hartman–Grobman 线性化][
  设 $T$ 具有离散指数二分，$phi$ 为有界 $L$-Lipschitz 扰动。若 $L norm(T^(-1)) < 1$ 且 $kappa = C frac(1+lambda, 1-lambda) L < 1$，则存在唯一有界连续位移 $w$，使 $H = "id" + w$ 把 $T$ 与 $x -> T x + phi(x)$ 拓扑共轭。相应伪轨道有唯一有界双无限轨道，其偏差不超过 $C frac(1+lambda, (1-lambda)(1-kappa)) delta$。
]
#proof[
  同伦方程通过余边界算子 $w -> w circle.small g - T circle.small w$ 化为不动点问题；二分给出的级数逆使其连续，而 $kappa<1$ 使其成为压缩。沿同伦参数延拓即得所要求的共轭。
]

连续时间版本以连续指数二分和 Duhamel 变分公式替代上述离散工具，时间 $1$ 采样把连续二分化为离散二分。$C^1$ 向量场在双曲平衡点附近经光滑截断化为全局 Lipschitz 扰动，因此局部流与该线性流拓扑共轭；非双曲情形如 $f(u)=-u^3$ 则不然。

紧致 $C^1$ 黎曼流形上的 Anosov 微分同胚具有连续且 $D f$-不变的稳定、不稳定子丛，并满足
$ norm(D f^n v_s) <= C lambda^n norm(v_s), quad norm(D f^(-n) v_u) <= C lambda^n norm(v_u). $
若只要求中心稳定方向相对于不稳定方向受支配，即对 $v in op("ker") P$、$v_u in op("range") P$ 有
$ norm(D f^n v) norm(v_u) <= C lambda^n norm(D f^n v_u) norm(v), $
则称 $f$ 部分双曲。

#theorem[Anosov 与部分双曲性][
  Anosov 性在取逆下保持，补充投影为 $"id" - P$；Anosov 性与部分双曲性均在受控直积下封闭。紧致流形上每个 $C^1$ 自映射及每个 Anosov 微分同胚都全局 Lipschitz。阿诺德猫映射给出非恒等 Anosov 例子，其与恒等映射的直积是部分双曲而非 Anosov 的例子；恒等映射在任何非平凡流形上均不满足这两类双曲性。
]

有限维空间还可按特征根位于闭单位圆内外作谱分裂，并借助适应范数把稳定与不稳定尺度分离到 $1<rho<beta$；极小多项式有单位圆外根时不稳定部非平凡。此分裂给出局部中心稳定图。特征根全在开单位圆盘内时为 Schur 稳定，相应不动点局部吸引，这是离散间接 Lyapunov 定理。

#theorem[鞍点避免][
  设 $F$ 是有限维实赋范 Borel 空间上的 $C^1$ 映射，导数处处可逆，且某不动点的线性化在单位圆外有复特征根。则关于任意加法 Haar 测度，该不动点的收敛吸引域为零测集；对绝对连续测度亦然。连续流中把条件换为正实部特征根，乘积球面上的相应均匀测度也满足同样结论。
]

例如线性鞍点 $(x,y) -> (x/2, 2y)$ 的吸引域确实零测；恒等映射说明严格不稳定假设不可省。逆跟踪则研究伪轨与真轨的相互逼近：$delta$-方法为每个起点指定一条从它出发的 $delta$-伪轨，方法类完备性保证此类非空；$cal(T)$-逆跟踪要求任一方法逼近每条真轨，兼有通常跟踪即双跟踪。连续步方法类总完备，尺度离散化与 Baire 判据把性质化为可数交的剩余集；区间上常零映射双跟踪，而恒等映射既无通常跟踪也无连续步逆跟踪。
