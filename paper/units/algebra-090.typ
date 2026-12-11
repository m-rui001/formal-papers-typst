== 复 Hurwitz 连分数、Jacobi–Perron 算法与数字平均

#definition[复 Hurwitz 连分数][
设 $alpha=(alpha_1,alpha_2)in bb(R)^2$。对 $z=x+i y in bb(C)$，定义
$ lr([z])_alpha=lr(chevron.l floor(x-alpha_1)+1, thin floor(y-alpha_2)+1 chevron.r), quad U_alpha=lr(\{x+i y in bb(C) | alpha_1-1<=x<alpha_1, thin alpha_2-1<=y<alpha_2\}). $
当 $alpha=(frac(1,2),frac(1,2))$ 时省略下标。令 $T_alpha(0)=0$，并在 $z!=0$ 时令 $T_alpha(z)=z^(-1)-lr([z^(-1)])_alpha$。定义余项 $r_(alpha,n)(z)=T_alpha^n(z-lr([z])_alpha)$，以及数字 $a_(alpha,0)(z)=lr([z])_alpha$、$a_(alpha,n+1)(z)=lr([r_(alpha,n)(z)^(-1)])_alpha$；终止后数字置零。由这些数字的转移矩阵定义分子、分母 $p_(alpha,n),q_(alpha,n)$ 及收敛分数 $p_(alpha,n)/q_(alpha,n)$。称 $alpha$ 可容许，若 $alpha_1+i alpha_2$ 到 $0$ 的距离小于 $1$，到 $1,i,1+i$ 的距离均不超过 $1$；四个距离都严格小于 $1$ 时称为严格可容许。可容许参数集记为 $cal(D)$。
]

每个 $U_alpha$ 的面积为 $1$，边界面积为 $0$，删去 $bb(Q)(i)$ 不改变面积。经典参数下，去心方块的反演像是以 $-1,i$ 为圆心的闭单位圆外域与以 $1,-i$ 为圆心的开单位圆外域之交；闭方块删去原点后的反演像到闭单位圆盘的距离为 $sqrt(2)-1$。

#lemma[柱集与有限分割][
对 $b in bb(Z)[i]$，令
$ cal(C)_alpha(b)=lr(\{z in U_alpha without lr(\{0\}) | lr([z^(-1)])_alpha=b\}). $
这些柱集构成去心方块的可数 Borel 分割，$T_alpha$ 在每个柱集上双射到其像，逆映射为 $w arrow.r (w+b)^(-1)$。映射及其迭代的正像和逆像均保持平面零集。若边界轨道
$ S_alpha=union.big_(j>=0)T_alpha^j(partial U_alpha) $
被有限多个广义圆覆盖，则 $T_alpha$ 承认模零意义下的有限分割，其原子可取为 $U_alpha$ 内部删去这些圆后所得集合的非空开子集。可容许时零柱集为空。
]
#proof[取整函数可测，而 $z^(-1)-b in U_alpha$ 给出局部逆。反演保持零集，有限圆覆盖控制边界轨道，因而各柱集之像与有限个原子之并只差零集。]

#theorem[终止与收敛][
若 $alpha in cal(D)$，则 $z in bb(Q)(i)$ 当且仅当某个 $r_(alpha,n)(z)$  vanishes；在最小终止指标处，分母非零且 $z=p_(alpha,n)/q_(alpha,n)$。经典参数下，若 $z in.not bb(Q)(i)$，则 $norm(a_n(z))>=sqrt(2)$ 对所有 $n>=1$ 成立，分母在终止前严格增长，且 $p_n/q_n -> z$。当 $r_n(z)!=0$ 时，
$ norm(z-p_n/q_n)<=kappa^(-1)/(norm(a_(n+1))norm(q_n)^2), quad kappa=op("min")(1-frac(1,2)(1+frac(1,sqrt(2))), frac(sqrt(2)-1,sqrt(2)))>0. $
除参数 $(1-frac(sqrt(3),2),frac(1,2))$ 外，一般可容许参数下的每个不终止轨道均收敛。在该例外参数处，$z_0=-frac(sqrt(3),2)-frac(i,2)$ 是 $T_alpha$ 的不动点，其正指标数字恒为 $i$，且 $q_(3k+2)(z_0)=0$，故收敛分数及直接有限求值均不收敛到 $z_0$。
]
#proof[转移矩阵满足 Euler–Cassini 恒等式，并给出互素性、分母增长及完全商重构；仿射完全商恒等式和余项乘积公式即使在分母为零时仍成立。可容许性使闭方块落入闭单位圆盘，严格可容许时还落入某个半径小于 $1$ 的圆盘；角点排除与紧致性产生两步压缩，唯一障碍由上述不动点实现。]

#definition[Jacobi–Perron 算法][
设 $R$ 为交换环，$m>=0$。对 $b=(b_0,dots,b_m)in R^(m+1)$，令 $B(b)$ 为 $(m+2)$ 阶矩阵，其前 $m+1$ 列构成下移位块，最后一列为 $lr((1,b_0,dots,b_m))^T$。于是 $op("det")B(b)=(-1)^(m+1)$，且 $B(b)$ 幺模。对数字列 $(b_k)$，定义累计矩阵 $P_0=I$、$P_(k+1)=P_k B(b_k)$。对 $v in bb(R)^(m+1)$，令 $v_0=v$，并取 $b_k=(floor(v_(k,0)),dots,floor(v_(k,m)))$；若 $op("fract")(v_(k,0))!=0$，则
$ v_(k+1)=lr((op("fract")(v_(k,1))/op("fract")(v_(k,0)), dots, op("fract")(v_(k,m))/op("fract")(v_(k,0)), 1/op("fract")(v_(k,0)))), $
否则算法终止。$m=0$ 时，经坐标交换后与通常连分数的转移矩阵共轭。
]

每个非负整数数字列还在 $bb(Z)^(m+2)$ 上诱导幺模维数群，严格正向量是其序单位。

#theorem[射影收敛与对偶锥][
记 $theta_i^((k))=(P_k)_(i+1,m+1)/(P_k)_(0,m+1)$。若 $(P_k)_(0,m+1)$ 最终为正且各 $theta_i^((k))$ 趋于 $theta_i$，则称数字列收敛到 $theta$。对非负数字列，收敛到 $theta$ 等价于相应嵌套对偶锥的交恰为
$ lr(\{t lr((1,theta)) | t>=0\}). $
若末位数字最终至少为 $1$，这又等价于相应维数群只有一个归一化维数态。若 $b_(k,i)>=0$、$b_(k,m)>=1$，且存在 $C$ 使 $b_(k,i)<=C b_(k,m)$，则数字列收敛；非负而非终止的取整轨道，其数字列收敛回初值。周期可容许数字列收敛到正向量 $theta$，使 $lr((1,theta))$ 成为某个 $P_p$ 的 Perron 特征向量。令 $m=1$、$b_k=(beta_k,0)$。若 $beta_k>=1$ 单调不减且 $sum_(k>=0)frac(1,beta_k)<infinity$，则对偶锥交含两个线性无关向量；但存在非单调序列满足 $beta_k>=1$ 与 $sum_(k>=0)frac(1,beta_k)<1$，其连分数仍收敛并具有唯一归一化维数态。
]
#proof[显式逆矩阵、行列式公式和 Bernstein 递推给出累计矩阵的结构。恒等式
$ P_k lr((1,v_k))^T=(product_(j<k)op("fract")(v_(j,0)))^(-1)lr((1,v))^T $
联系余项与射影极限；取整轨道的末位数字支配其余数字，故满足有界比条件。对偶锥刻画全部可能极限，而周期性与 Effros–Shen 构造分别给出坍缩和发散情形。]

设 $x=lr([0;a_1,a_2,dots])$ 为 $(0,1)$ 中的无理数。记 $cal(E)_beta$ 为满足 $sum_(i=1)^m a_i<=m beta$ 对所有 $m>=1$ 成立的数集，严格不等号对应的数集记为 $cal(E)_(<alpha)$；又令
$ cal(C)_N=lr(\{x=lr([0;a_1,a_2,dots]) | 1<=a_i<=N thin (i>=1)\}). $
对 $L>=1$，周期插入映射在每个长度为 $L$ 的数字块前插入一个 $1$，使原数字 $a_m$ 位于第 $m+floor(frac(m-1,L))+1$ 位；提取这些位置所得映射是插入映射在无理数上的左逆。

#theorem[前缀平均与有界数字 Cantor 集][
若 $1<alpha<beta$ 且 $L(beta-alpha)<alpha-1$，则周期插入把 $cal(E)_beta$ 映入 $cal(E)_(<alpha)$，提取映射在该像上是指数 $frac(L,L+6)$ 的 Hölder 映射，从而
$ op("dim")_H(cal(E)_beta)<=(1+frac(6,L))op("dim")_H(cal(E)_(<alpha)). $
又 $cal(C)_N$ 紧且随 $N$ 单调，$cal(C)_0=emptyset$，$cal(C)_1=lr(\{lr([0;1,1,dots])\})$。若 $d<1$、$N>=2$ 且 $2^(d-1)<=1-frac(2,N+1)$，则 $d<=op("dim")_H(cal(C)_N)$，故 $op("dim")_H(cal(C)_N)->1$。
]
#proof[插入后的前缀和由若干个 $1$ 与原序列的一个前缀组成，故前缀平均严格下降。连续分母的指数估计及其块尺度版本给出 Hölder 指数；柱集覆盖给出 $cal(C)_N$ 的维数下界，令 $N$ 趋于无穷即得极限。]

例如，$sqrt(2)-1$ 的经典 Hurwitz 数字为 $0,2,2,dots$；$z_1=(1-frac(sqrt(2),2))(1+i)$ 的数字在 $0$ 后交替为 $2-2i$ 与 $-2-2i$。全 $1$ 的二维 Jacobi–Perron 数字收敛到黄金比，三维数字 $(0,1)$ 收敛到 $(lambda^(-1),lambda)$，其中 $lambda^3=lambda^2+1$；取 $beta_k=4^(k+1)$ 则得到单调发散的 Effros–Shen 例。
