== 遍历平均、中心分解与元胞自动机

设 $(Omega, cal(F), mu)$ 为有限测度空间，$T$ 为保测自映射，$V$ 为实 Banach 空间。对 $f in L^1(mu; V)$，置
$ "S"_n^T f(x) = sum_(k=0)^(n-1) f(T^k(x)), quad "A"_n^T f(x) = frac(1, n) "S"_n^T f(x). $
若 $phi.alt$ 为联合可测的保测半流，则相应连续时间轨道积分与平均为
$ "I"_T^(phi.alt) f(x) = integral_0^T f(phi.alt_t(x)) dif t, quad "A"_T^(phi.alt) f(x) = frac(1, T) "I"_T^(phi.alt) f(x). $
记 $cal(I)_T$ 为 $T$ 不变集合所成的 $sigma$-代数，$cal(I)_(phi.alt) = inter.big_(t >= 0) cal(I)_(phi.alt_t)$；若其中每个集合的测度为 $0$ 或满测度，则称 $T$ 或 $phi.alt$ 遍历。

#definition[伯克霍夫水平集与不规则集][设 $T:X -> X$，$phi:X -> E$ 取值于拓扑实模。对 $alpha in E$，置
$ L_T(phi, alpha) = lr(\{ x in X | lim_(n -> infinity) "A"_n^T phi(x) = alpha \}), quad "Ir"_T(phi) = X without union.big_(alpha in E) L_T(phi, alpha). $
对观测族取各水平集之交，得到同时水平集。于是所有水平集与不规则集构成相空间的分割。]

在 Hausdorff 模中不同层的水平集互不相交，且沿半共轭取原像；它们在有界上边缘、平移及非零伸缩下按相应规律变化。周期点属于由周期平均决定的水平集；不规则集与周期点不交，包含满足两子列平均趋于不同极限的点，并对半共轭和有界上边缘稳定。

#theorem[Bochner–Birkhoff 遍历定理][设 $T$ 保测，$f in L^1(mu; V)$。则 $"A"_n^T f$ 几乎处处并向 $L^1$ 收敛到条件期望 $bb(E)(f | cal(I)_T)$；若 $T$ 遍历，极限为 $integral_Omega f dif mu$。对联合可测保测半流 $phi.alt$，$"A"_T^(phi.alt) f$ 有相同结论，且对几乎每个 $x$，$t |-> f(phi.alt_t(x))$ 局部可积；对每个 $T >= 0$，$x |-> "I"_T^(phi.alt) f(x)$ 属于 $L^1$。]

#proof[关键想法是用范数控制把向量值平均归约到标量极大函数：$norm("S"_n^T f(x)) <= "S"_n^T norm(f)(x)$，再由弱 $(1,1)$ 界与稠密性得到几乎处处收敛，保测算子的压缩性给出 $L^1$ 及 $L^p$ 收敛。连续时间情形先按单位块离散化，分数余项由局部可积性和 Fubini 定理控制趋零，最后在不变集上积分以识别条件期望。]

对自映射 $f:X -> X$ 及 $S subset X$，记 $cal(N)(x)$ 为 $x$ 的邻域族，并置
$ Omega(f|_S) = \{ x in S | forall U in cal(N)(x), exists n >= 1, (U inter S) inter f^(-n)(U inter S) != emptyset \}. $
令 $Omega_0(f)=X$，后继取限制非游荡集，极限序数取交，并置 $Omega_infinity(f)=inter.big_(alpha) Omega_alpha(f)$。记 $op("Rec")(f)$ 为正向轨道反复返回自身的点集，伯克霍夫中心为 $C(f)=op("cl")(op("Rec")(f))$。

#theorem[伯克霍夫中心定理][设 $X$ 为第二可数正则空间且每个闭子空间均为 Baire 空间；Polish 空间及第二可数紧 Hausdorff 空间均属此类。若 $f:X -> X$ 连续，则
$ Omega_infinity(f) = C(f). $
此外，在任意第二可数空间中，该超限层次在某个可数序数处稳定。]

证明的关键是 Baire 纲论与可数基：外点产生逐级传递的开集，逆向包含由各层的闭性和前向不变性给出。

取 $w(t)=e^(-frac(1, t(1-t)))$ 于 $(0,1)$，其余处为 $0$，并令
$ W_N = sum_(j=0)^N w(j/N), quad omega_(N,n)=frac(w(n/N), W_N), quad cal(B)_N^T F(x)=sum_(n=0)^(N-1) omega_(N,n) F(T^n(x)). $

#theorem[Diophantine 旋转的超多项式收敛][设 $T=R_rho$ 为圆周上满足 Diophantine 条件的旋转，$F$ 为 $1$-周期光滑观测。则 $cal(B)_N^T F(x)$ 收敛到 $integral_0^1 F(t) dif t$，且对每个 $M$ 有误差 $O_M(N^(-M))$。更一般地，若 $(Delta_T^M g)(y)=F(y)-c$ 且 $norm(g(y)) <= B$，则同一阶的统一误差界 $O_M(B N^(-M))$ 在任意实赋范空间成立。]

有理旋转 $rho=frac(1,2)$ 时，$cos(4 pi theta)$ 在 $0$ 处的加权平均恒为 $1$，而空间平均为 $0$，说明 Diophantine 条件不可去掉；光滑共轭的圆周映射经输运得到相应结论。单位速度圆周平移流虽时间 $1$ 映射非遍历，却作为连续时间流遍历。

设 $G,H$ 为群，$phi.alt:H -> G$ 为群同态，字母表为 $A$。左移位作用为 $(g dot x)(g')=x(g^(-1) g')$。若存在有限集 $S subset G$ 与局部规则 $mu:A^S -> A$，使
$ tau(x)(h) = mu lr( (phi.alt(h)^(-1) dot x)|_S ) quad (h in H), $
则称 $tau$ 为 $phi.alt$-元胞自动机；若 $tau(phi.alt(h) dot x)=h dot tau(x)$，称其 $phi.alt$-等变。

#theorem[广义 Curtis–Hedlund 定理][设 $A$ 为非空离散一致字母表。映射 $tau:A^G -> A^H$ 为 $phi.alt$-元胞自动机当且仅当它 $phi.alt$-等变且关于配置空间的积一致结构一致连续。当 $A$ 为离散一致向量空间且 $tau$ 线性时，这等价于存在线性局部规则。]

由局部规则可见复合封闭，并可经 $H / "ker"(phi.alt)$ 分解。一维有限字母表情形下，Kurka 判据使非敏感、存在阻塞词与几乎等度连续等价；左置换半径 $1$ 规则沿光锥传播差异并满足三角唯一性。二维外侧总数规则由 $3 times 3$ 的 Moore 窗统一描述，Conway 的 $B_3/S_23$ 生命游戏即其特例；有限振子、静物、飞船以及位压缩模拟都服从同一局部规则，并在支撑充分分离时迭代解耦。
