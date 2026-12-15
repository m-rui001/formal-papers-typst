== 二次随机算子与随机吸引子

#definition[三次随机遗传张量与二次随机算子][
设 $iota$ 为有限状态集，$R$ 为线性序交换环。三次张量 $P=(P_(i j k))_(i,j,k in iota)$ 若满足
$ P_(i j k) >= 0, quad sum_(k in iota) P_(i j k) = 1 quad (i,j in iota) $
则称为三次随机的。若 $P_(i j k)=P_(j i k)$，称其在双亲指标下对称；若 $k != i$ 且 $k != j$ 时 $P_(i j k)=0$，则称其满足 Volterra 条件。张量诱导齐次二次映射
$ Q_P(x)_k = sum_(i,j in iota) P_(i j k) x_i x_j $
及标准概率单纯形 $Delta(iota)=lr(\{x in R^iota | x_i >= 0, sum_i x_i = 1\})$ 上的二次随机算子 $V_P=Q_P|_(Delta(iota))$。在特征零域上，对称化 $tilde(P)_(i j k)=frac(P_(i j k)+P_(j i k), 2)$ 保持二次映射、随机性及 Volterra 条件。
]

#theorem[基本性质][
在线性序域上，三次随机张量构成凸集，且任一二次随机算子都可由对称三次随机张量表示。有限标准单纯形上的二次随机算子连续；其不动点集闭，并且任何收敛轨道的极限都是不动点。Volterra 算子保持每个顶点不动。在坐标空间 $R^iota$ 上写成分量形式时，二次随机算子可微，其雅可比矩阵为
$ J_(k l)(x) = 2 sum_(i in iota) P_(i l k) x_i . $
]

#definition[双曲不动点][
设 $F: R^iota -> R^iota$ 在 $p$ 可微，记 $J_F(p)$ 为其弗莱歇导数在标准基下的矩阵。不动点 $p$ 称为双曲的，如果 $J_F(p)$ 复化后的所有特征值 $mu$ 都满足 $abs(mu) != 1$。若这些特征值均满足 $abs(mu)<1$，称为谱吸引不动点；若均满足 $abs(mu)>1$，称为谱排斥不动点；其余双曲不动点称为鞍点。
]

#theorem[谱分类与局部吸引][
当 $iota$ 非空有限时，双曲不动点恰分为谱吸引、谱排斥与鞍点三类，且吸引与排斥互斥。点 $p$ 为谱吸引不动点当且仅当 $J_F(p)$ 的幂收敛到零；此时存在 $delta>0$、$C>0$ 及 $gamma in (0,1)$，使
$ norm(F^n(x)-p) <= C gamma^n norm(x-p) $
对所有 $norm(x-p)<delta$ 与 $n>=0$ 成立。因而谱吸引不动点在离散时间下局部渐近稳定，并存在含 $p$ 的开邻域，其中每条轨道的迭代都收敛到 $p$。
]

#definition[随机动力系统与拉回吸引子][
设 $(Omega,cal(F),P)$ 为概率空间，$theta_t: Omega -> Omega$ $(t in bb(R))$ 为保测可测流，满足 $theta_(s+t)=theta_s theta_t$。连续随机动力系统是映射 $phi: [0,infinity) times Omega times E -> E$，满足余循环律 $phi_(t+s)(omega,x)=phi_t(theta_s omega, phi_s(omega,x))$、初值条件及联合连续性。对由非空逐点有界集合族构成且关于逐点包含封闭的宇宙 $cal(D)$，$K in cal(D)$ 称为 $cal(D)$-拉回吸收集，如果对任意 $B in cal(D)$、$omega in Omega$，存在 $T>0$，当 $t>=T$ 时 $phi_t(theta_(-t)omega)(B) subset.eq K(omega)$；若各纤维闭且非空、$omega -> K(omega)$ 可测，并在拉回意义下吸引每个 $B in cal(D)$ 且满足相应不变性，则称为 $cal(D)$-拉回吸引子。
]

在完备可分度量空间中，闭非空随机集由距离函数的可测性刻画，并具有 Castaing 可测选择；紧值随机集具有紧性集中与可测修正，其本质下确界仍是闭随机集。

#theorem[吸引子存在唯一性与判据][
在完备可分度量空间中，若连续随机动力系统存在 $cal(D)$-拉回吸收集且拉回渐近紧，则存在唯一 $cal(D)$-拉回吸引子，其纤维由拉回 $omega$-极限集
$ A(omega) = inter.big_(T>=0) overline(union.big_(t>=T) phi_t(theta_(-t)omega)(K(theta_(-t)omega))) $
给出。对强吸引子，波兰空间上存在可测强吸引子当且仅当存在紧的强吸引随机集；存在性、紧尾吸收与最终有界等五条条件等价。在 $l^2(bb(Z),bb(R))$ 的缓增宇宙中，若余循环的尾部平方能量一致趋于零，则拉回渐近紧性成立，从而上述吸引子存在唯一，其 Kolmogorov $epsilon$-熵可由有限盒覆盖估计控制。
]

上述假设的尖锐性可由换位矩阵与剪切矩阵分别说明谱间隙和单特征根的必要性，由仅具余正性的二次映射说明单纯形不变性不足以保证二次随机性，并由径向单位球收缩余循环说明渐近趋零条件不能省略。
