== 多决策假设检验与推断模型

设参数空间为 $Theta$，样本空间为 $Omega$，$(P_theta)_(theta in Theta)$ 为概率测度族。多决策检验程序 $delta : Omega -> D$ 对每个决策 $d in D$ 指派一个被拒绝的参数子集 $R_d subset.eq Theta$；拒绝 $R$ 即拒绝一切非空且包含于 $R$ 的假设，而 $R$ 的补集被隐含地接受。逐点扩大被拒绝的集合只会增大误拒概率；功效关于非空假设反单调，并随被拒绝集合的扩大而增大。

#definition[多决策检验的有效性与功效][
称 $delta$ 在水平 $alpha$ 下有效，若对每个 $theta in Theta$ 都有
$ P_theta(lr(\{ omega | theta in R_(delta(omega)) \})) <= alpha. $
对假设 $H subset.eq Theta$，程序在 $theta$ 处的功效是
$ P_theta(lr(\{ omega | H subset.eq R_(delta(omega)) \})). $
]

对实值概率测度，严格下尾概率与分布函数处处相等当且仅当该测度无原子。设 $mu_0$ 对称、无原子且分布函数严格递增，记其 $u$-分位数为 $q_u$。则 $F(-x) = 1 - F(x)$，$F(0) = 1/2$，且 $q_(1-u) = -q_u$；特别地中位数为 $0$。此时等尾双侧 $p$ 值为 $2(1 - F(abs(t)))$，它等于 $mu_0(lr(\{ x | abs(t) <= abs(x) \}))$。

#theorem[方向性三决策检验的有效性][
设 $T : Omega -> bb(R)$ 为检验统计量，$mu_0$ 为它在参考值 $theta_0$ 处的参考律，$0 < alpha < 1$。Kaiser 规则在 $T < q_(alpha/2)$ 时拒绝上假设 $theta >= theta_0$，在 $T > q_(1 - alpha/2)$ 时拒绝下假设 $theta <= theta_0$，其余情形不作拒绝。若 $mu_0$ 无原子，则该规则在 $theta_0$ 处的误拒概率恰为 $alpha$；若 $T$ 的分布随 $theta$ 随机单调，则它在所有参数值处有效。Jones–Tukey 规则由两个水平 $alpha$ 的单侧检验并列而成：当 $0 < alpha <= 1/2$ 时，它在 $theta != theta_0$ 处的误拒概率不超过 $alpha$，而在 $theta_0$ 处恰为 $2 alpha$，因而在整个参数空间上不具有水平 $alpha$ 的有效性。
]
#proof[
两个尾事件的概率给出误拒概率；随机单调性把偏离参考值一侧的尾概率压到 $alpha/2$（或 $alpha$）以下，参考值处的等式则由无原子性与分位数的定义得出。
]

#theorem[枢轴置信区间与检验的对偶][
设估计量为 $hat(theta)$，标准误 $"se" > 0$，枢轴量 $(hat(theta) - theta)/"se"$ 服从 $mu_0$。则等尾 $(1 - gamma)$ 枢轴置信区间
$ [hat(theta) - "se" q_(1 - gamma/2), hat(theta) + "se" q_(1 - gamma/2)] $
非空，并随 $gamma$ 增大而收缩；它覆盖真参数的概率恰为 $1 - gamma$。此外，$theta_0$ 落在该区间之外当且仅当水平 $alpha$ 的等尾双侧检验在 $(hat(theta) - theta_0)/"se"$ 处拒绝；$theta_0$ 严格位于区间右侧当且仅当 Kaiser 规则拒绝上假设。
]
#proof[
对称性使上下端点具有相同的形式；覆盖率由枢轴量的分布直接算出；对偶性只是把 $abs((hat(theta) - theta_0)/"se")$ 与 $q_(1 - alpha/2)$ 相比较。
]

中心与非中心的 Student $t$ 分布均无原子，关于非中心参数反射对称，其分布函数与内部分位数随非中心参数严格单调。单位方差正态位置模型给出典型例子：Kaiser 程序在参考值处误拒概率恰为 $alpha$ 且全局有效，Jones–Tukey 程序在参考值处误拒概率为 $2 alpha$，因而失效。

#definition[焦点映射与信念函数][
设辅助空间为 $U$。焦点映射 $Phi$ 对样本 $x$ 与辅助元 $u in U$ 给出参数焦点集 $Phi_x(u) subset.eq Theta$；断言 $A subset.eq Theta$ 的 $a$-事件为
$ U_A(x) = lr(\{ u in U | Phi_x(u) subset.eq A \}). $
预测随机集 $cal(S)(omega) subset.eq U$ 关于概率测度 $P_Omega$ 的信念函数与似然函数分别是
$ "bel"_x(A) = P_Omega(lr(\{ omega | cal(S)(omega) subset.eq U_A(x) \})), quad "pl"_x(A) = 1 - "bel"_x(A^c). $
]

预测随机集的可容许性要求其支撑集含空集与全集并构成包含链。此时信念函数满足普遍上界 $"bel"_x(A) <= P_U(U_A(x))$。由实值函数 $h$ 的次水平集生成的随机集 $cal(S)_h(u) = lr(\{ u' | h(u') <= h(u) \})$ 是可容许的典型例子，并且在无原子阈值处有闭式 $"bel"_x(A) = P_U(h < c)$。

#theorem[频率校准与后选择覆盖][
称推断模型 $(P_Omega, Phi, cal(S))$ 关于抽样族 $P_X$ 是频率校准的，若对任意断言 $A$、任意 $theta in.not A$ 与 $alpha in (0,1)$ 都有
$ P_X(theta)(lr(\{ x | 1 - alpha <= "bel"_x(A) \})) <= alpha. $
则对 $theta in A$ 有 $P_X(theta)(lr(\{ x | "pl"_x(A) < 1 - alpha \})) <= alpha$；特别地，单点似然区域 $Pi_x(alpha) = lr(\{ theta | alpha < "pl"_x(lr(\{ theta \})) \})$ 是 $(1 - alpha)$ 置信区域。对任意指标化的投影族与任意依赖数据的模型选择，投影后的参数值仍以不低于 $1 - alpha$ 的概率被相应的区域覆盖。
]
#proof[
把校准条件用于补集即得似然函数的对偶形式；置信区域是取 $A = lr(\{ theta \})$ 的特例；后选择情形只需对选择事件与投影纤维取并，再应用同一校准不等式。
]

可能性轮廓是取值于 $[0,1]$ 且上确界为 $1$ 的函数 $q$，其可能性测度 $overline(Pi)_q(H) = sup_(theta in H) q(theta)$ 对并取极大值，对偶的必然性测度 $underline(Pi)_q(H) = 1 - overline(Pi)_q(H^c)$ 对交取极小值。

#theorem[可能性信度集与 Choquet 积分][
设 $q$ 为可测的可能性轮廓，可能性信度集为
$ cal(C)(q) = lr(\{ Q | Q "为概率测度且" forall H, Q(H) <= overline(Pi)_q(H) \}). $
则 $cal(C)(q)$ 非空且凸，且在任意可测事件 $H$ 上其上概率恰好等于 $overline(Pi)_q(H)$。对非负可测函数 $g$，
$ sup_(Q in cal(C)(q)) integral g dif Q = integral_0^1 sup_(theta : q(theta) > s) g(theta) dif s, $
右端即可能性 Choquet 积分。
]
#proof[
上界由逐层表示与 $Q(lr(\{ theta | q(theta) > s \})) <= 1 - s$ 得到；反向不等式靠在截断重标度的轮廓上取点质量与尾部测度的凸组合逼近。
]

概率到可能性的变换 $pi_(P,f)(z) = P(lr(\{ w | f(w) <= f(z) \}))$ 总把 $P$ 包含进信度集，并在与 $f$ 共单调的轮廓中给出最小的信度集；Zadeh 扩张原理沿映射保持可能性测度、必然性测度与 Choquet 积分。

其余结论归入同一视角：若可容许随机集的支撑包含全部 $a$-事件，则它对相应断言最优；效率比较等价于信念分布的一阶随机占优。校准的下概率模型与协调轮廓模型不会产生错误置信，而精确概率模型在 $Q_x(lr(\{ theta \})) = 0$ 时必在 $theta$ 处对 $lr(\{ theta \})^c$ 产生错误置信。先验混合的 Bayes 因子在次概率密度族下是 e-变量。此外，广义 Neyman–Pearson 引理断言，当随机化检验类的矩像闭且凸、目标矩落在其内部时，最优检验存在并由未定乘子刻画；Stein 引理的逆给出简单二元检验中错误概率与 KL 散度的非渐近与渐近下界。
