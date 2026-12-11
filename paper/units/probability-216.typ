== 岭函数类与 Rademacher 复杂度演算

设 $cal(Z)$ 为样本空间，$z_1, dots, z_kappa$ 为固定样本，$epsilon_1, dots, epsilon_kappa$ 为独立的 Rademacher 随机变量，$cal(F) subset cal(Z) -> bb(R)$ 为实函数类。

#definition[经验 Rademacher 复杂度][ 函数类 $cal(F)$ 的单侧经验 Rademacher 复杂度为
$ hat(R)_kappa(cal(F)) = bb(E)_epsilon op("sup")_(f in cal(F)) sum_(i=1)^kappa epsilon_i f(z_i) $，
绝对值型经验 Rademacher 复杂度为
$ hat(R)_(kappa,"abs")(cal(F)) = bb(E)_epsilon op("sup")_(f in cal(F)) abs(sum_(i=1)^kappa epsilon_i f(z_i)) . $
]

Minkowski 和的恒等式、坐标收缩以及有界变换下的收缩，构成估计此类复杂度的主要工具。

#lemma[复杂度演算][ 设 $cal(F), cal(G)$ 为取值向量类。
(i) 单侧复杂度对 Minkowski 和满足恒等式
$ hat(R)_kappa(cal(F) + cal(G)) = hat(R)_kappa(cal(F)) + hat(R)_kappa(cal(G)) $；
(ii) 绝对值型复杂度对 Minkowski 和以及二元并均次可加；
(iii) 设每个 $phi_i$ 为满足 $phi_i(0) = 0$ 的 1-Lipschitz 函数，则逐坐标作用所得的类 $cal(F)_phi$ 满足
$ hat(R)_(kappa,"abs")(cal(F)_phi) <= hat(R)_(kappa,"abs")(cal(F)) $；
(iv) 若类中的函数一致有界，则与一致有界乘子相乘、取平方、以及取平移后的二次残差这三类变换，均给出由原类复杂度与相应有界常数控制的复杂度。
]

#proof[ 恒等式与次可加性由上确界和期望的线性性直接得到；逐坐标收缩是 Ledoux–Talagrand 论证在每个坐标上的应用，乘子与平方两种情形则把相应变换并入类中后重复同一论证。 ]

总体版本在独立同分布样本的乘积测度 $P^(times.o kappa)$ 下逐条成立，即把上述各式的经验复杂度换成对 $P^(times.o kappa)$ 取期望的相应复杂度。在高斯乘子等变体中，结论只需把 Lipschitz 常数作相应修改。

#definition[有界权重岭函数类][ 设 $phi, sigma : bb(R) -> bb(R)$，$B_w >= 0$，$d in bb(N)$。有界权重岭函数类为
$ cal(R)_(B_w)(phi) = lr(\{ z mapsto phi(lr(chevron.l w, z chevron.r) + b) mid norm(w) <= B_w, b in bb(R) \}) $。
对多重指标 $beta in bb(N)^d$，相应的导数字典由下列函数组成：先取 $sigma$ 的 $abs(beta)$ 阶导数在 $lr(chevron.l w, z chevron.r) + b$ 处的值，再乘以坐标幂 $product_(j=1)^d w_j^(beta_j)$，其中 $norm(w) <= B_w$，$b$ 任意。
]

这两类函数都可以用经验过程的常规工具处理。

#proposition[逐点可分性][ 若 $phi$ 连续，则 $cal(R)_(B_w)(phi)$ 逐点可分；若 $sigma$ 的各阶导数连续，则导数字典也逐点可分。 ]

#proof[ 把权重球与偏置直线离散化为有理点上的可数稠密子集，再用连续性逼近每个函数在有限个样本点上的取值。 ]

下面把这些工具用于岭函数类。设 $N_p$ 个输入样本的范数均不超过 $R_Omega$，激活函数 $phi$ 为 $L$-Lipschitz。

#theorem[岭函数类的 Rademacher 界][ 若偏置一致有界，则存在只依赖 $L, B_w, R_Omega$ 与偏置界的显式常数 $C$，使得
$ hat(R)_(N_p)(cal(R)_(B_w)(phi)) <= C / sqrt(N_p) . $
若偏置无界而激活函数具有指数衰减的尾部，则仍有同阶的界，其常数可显式给出。
]

#proof[ 把岭函数写成线性函数与 Lipschitz 激活的复合，用逐坐标收缩把复杂度化归为线性函数类；对内积项应用 Cauchy–Schwarz 不等式并代入权重界与输入范数界，再对偏置项分类估计：一致有界时直接计入常数，指数尾时用尾部积分控制超出部分。 ]

#corollary[指数尾激活函数的显式常数][ 设激活函数在原点附近由 $c_0$ 控制，在正负两侧分别由 $c_"pos"$ 与 $c_"neg"$ 控制，且尾部以 $e^(-alpha t)$ 衰减，其中 $alpha > 0$。则上一定理中的常数可取为
$ c_0 + 2 L sqrt(B_w^2 + (B_w R_Omega + 1)^2) sqrt(R_Omega^2 + 1) + c_"neg" + c_"pos" + frac(2 (C_0 + 2 C_1 sqrt(B_w^2 + 1) sqrt(R_Omega^2 + 1)), e^alpha - 1) . $
]

当权重界随函数而变时，可把类放入由权重界参数化的凸包，并利用凸包不改变 Rademacher 复杂度这一事实，得到依赖权重的缩放界；这类界同样适用于导数字典。
