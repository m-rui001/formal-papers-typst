== 锥对偶、多面体分解与半正定松弛

#definition[正规锥与对偶锥][
设 $E$ 为实内积空间，$K subset E$ 为闭凸锥。其内积对偶锥与极锥分别为
$ K^* = lr(\{ y in E | forall x in K, 0 <= lr(chevron.l x, y chevron.r) \}), quad K^circle.small = lr(\{ y in E | forall x in K, lr(chevron.l x, y chevron.r) <= 0 \}) . $
若 $K inter (-K) = \{0\}$，称 $K$ 为尖锥；若 $op("int") K != emptyset$，称其为实心锥；二者兼具时称为正规锥。满足 $f(x)>0$ 对所有非零 $x in K$ 成立的泛函组成严格对偶锥 $K^{*s}$。
]

对锥约束规划 $op("inf") \{ F(tau) | tau in C, G(tau) in -P \}$，其中 $P$ 为闭凸锥，像空间集合为
$ cal(E)_* = lr(\{ (F(tau)-F^*+r, G(tau)+p) | tau in C, r >= 0, p in P \}) . $
它的分离性质控制拉格朗日对偶的间隙。

#theorem[像空间强对偶][
设在实局部凸空间 $Y$ 中 $C$ 非空，且上述像空间集合满足适当的闭性与分离条件，则锥约束规划的原问题与拉格朗日对偶具有相同最优值，并在有限值情形给出乘子。对乘积锥 $K_1 times bb(R)_+^m$，若存在 $x_1 in op("int") K_1$ 与 $x_2 in bb(R)_+^m$ 使 $A(x_1,x_2)=b$，且对偶可行，则在完备 Hilbert 空间中强对偶成立且有限最优值可达。对 $bb(R)_+^m times S_+^n$ 上的有限维锥规划，只要求半正定块存在严格可行点，也可得到零对偶间隙。
]

多面体是由有限个线性不等式切出的集合：
$ P = lr(\{ x | ell_i(x) <= b_i, i=1,...,m \}) . $
在有限维情形，它同时具有内描述与外描述。

#theorem[多面体分解][
在有限维实向量空间中，多面体 $P$ 等于有限点集的凸包与有限射线锥包的 Minkowski 和；反之，这样的和也是多面体。若 $H$ 为实 Hilbert 空间，由连续线性泛函定义的多面体具有正交分解
$ P = V^perp + op("conv")(y) + op("cone")(z) , $
其中 $V$ 是法泛函张成的闭子空间，$y,z$ 为有限族。Banach 情形由闭核的有限维补空间得到同样结论；由旋转二阶锥和第二阶锥在线性原像下的凸性，可得相应的二阶锥表示。
]

#theorem[Moreau 分解与严格对偶][
设 $K$ 为完备实内积空间中的闭凸锥，$P_K$ 为到 $K$ 的度量投影。每个向量 $z$ 唯一分解为 $z = P_K z + P_(K^circle.small) z$，且两个分量正交；同时 $norm(P_K z) <= norm(z)$，并且到 $K$ 的距离等于 $lr(chevron.l u, w chevron.r)$ 在 $K^circle.small$ 的单位球上的上确界。在反射实赋范空间中，若强对偶锥 $K^*$ 有非空范数内部，则
$ op("int") K^* = K^{*s} . $
]

#theorem[二次 S-程序与不确定性引理][
在 Loewner 序下，若存在非负乘子 $tau_i$ 使 $M_0 - sum_i tau_i M_i <= 0$，则每个满足 $x^top M_i x <= 0$ 对所有 $i$ 成立的向量 $x$ 都满足 $x^top M_0 x <= 0$。若有线性等式约束 $Psi x = 0$，取零空间矩阵 $Psi_perp$ 作合同，可把条件归约为 $Psi_perp^top M Psi_perp <= 0$。相应的矩阵 Finsler 引理在严格 Slater 条件下给出带正乘子的 Loewner 不等式；块 Schur 补则把 $mat(delim: "(", P, Y; Y^top, S) >= 0$（$P$ 正定）化为 $S - Y^top P^(-1) Y >= 0$。Petersen 不确定性引理断言：若 $Y + gamma H H^top + gamma^(-1) E^top E <= 0$ 且 $gamma>0$，则对每个满足 $F^top F <= 1$ 的 $F$，有 $Y + H F E + (H F E)^top <= 0$。
]

另一类半正定松弛来自多项式。若对每个方向 $x$，一元多项式 $p(s x)$（视 $s$ 为变量）全实分裂且 $p(0)>0$，则称 $p$ 为实零多项式；它的闭刚性凸集由 $p(s x) != 0$ 对所有 $s in [0,1)$ 刻画，并包含于由 Schweighofer 对数线性泛函构造的线性矩阵铅笔所定义的谱面体中。

#theorem[非负最小二乘][
设 $A in bb(R)^(m times n)$，$b in bb(R)^m$，$f(x) = 1/2 norm(A x - b)^2$，约束为 $x in bb(R)_+^n$。可行点 $x$ 全局最优当且仅当存在 $nu$ 使 $x in bb(R)_+^n$、$nu = A x - b$、$A^top nu >= 0$ 且 $x_j (A^top nu)_j = 0$ 对所有 $j$ 成立；此时相应的对偶向量也是全局对偶最优。MRNSD 方向为 $s = -op("diag")(x) nabla f(x)$。只要 $x in bb(R)_+^n$ 且 $s != 0$，就有 $norm(A s)^2 > 0$，无需 $A$ 满列秩。沿保持非负的可行射线作精确线搜索得到唯一步长；单步更新与整个迭代轨迹都保持非负、保持零坐标为 $0$，并使目标函数单调下降。
]
