== 花环积的共轭类、不可约表示与 Murnaghan–Nakayama 规则

设 $G$ 为群，$n$ 为自然数，$I_n = \{1, dots, n\}$。置换花环积 $W_n (G)$ 是底群 $G^(I_n)$ 与对称群 $frak(S)_n$ 按坐标重排作用构成的半直积，其元素记作 $pi = (f, sigma)$，其中 $f : I_n -> G$ 为底群分量，$sigma in frak(S)_n$ 为顶置换。$sigma$ 把 $I_n$ 分成轨道；取 $i in I_n$，设其轨道长为 $m_i$，则 $pi$ 在 $i$ 处有有序循环字

$ w_i (pi) = f(sigma^(m_i - 1)(i)) dots f(sigma(i)) f(i) in G $。

同一轨道上各点的循环字在 $G$ 中彼此共轭，因而每个轨道带有 $G$ 的一个共轭类作为颜色。用元素共轭 $pi$ 时，顶置换换成 $sigma$ 的共轭，循环字换成 $G$ 中的共轭元。把 $I_n$ 切成连续区组并在每个区组上作一个轮换，即得到一个有序循环分解，每个元素都有这样的分解。

#definition[有色循环型][设 $pi = (f, sigma) in W_n (G)$。对 $G$ 的每个共轭类 $gamma$，令 $kappa_pi (gamma)$ 为一个杨图，其各行长度（计重数）恰为那些循环字共轭类等于 $gamma$ 的 $sigma$-轨道的长度。称族 $(kappa_pi (gamma))_gamma$ 为 $pi$ 的有色循环型。]

#theorem[花环积的共轭分类][设 $G$ 为有限群。两个元素 $pi_1, pi_2 in W_n (G)$ 共轭，当且仅当它们的有色循环型相同。又对任意满足 $sum_gamma abs(kappa (gamma)) = n$ 的杨图族 $(kappa (gamma))_gamma$，存在 $pi in W_n (G)$ 以它为有色循环型。因此 $W_n (G)$ 的共轭类与总权为 $n$ 的杨图族一一对应。]

#proof[共轭作用逐轨道把循环字变成它的共轭元并置换各轨道，故有色循环型不变。反之，在每个轨道上选定代表点，用指定共轭类中的元素作循环字，沿轨道依次填充底群分量，即得具有给定有色循环型的元素；两个同型元素之间的共轭也可逐轨道构造。]

#example[超八面体群][取 $G = frak(S)_2$。则 $cal(B)_n = W_n (frak(S)_2)$ 是 $n$ 个坐标的带符号置换群，阶为 $2^n n!$。纯变号组成正规子群 $lr((bb(Z)/2 bb(Z)))^n$，无符号置换组成子群 $frak(S)_n$，忘掉符号给出满同态 $cal(B)_n arrow.r.twohead frak(S)_n$；$cal(B)_n$ 还忠实地置换作用在 $I_n times \{0, 1\}$ 上，逐个保持二元纤维。当 $a + b = n$ 时，块嵌入 $cal(B)_a times cal(B)_b arrow.r.hook cal(B)_n$ 的像的指数为 $binom(n, a)$，且 $cal(B)_n$ 等于该块子群与 $frak(S)_n$ 的乘积。]

超八面体群上另有变号特征标 $(f, sigma) |-> product_(i in I_n) op("sgn")(f(i))$；底群上在前 $a$ 个坐标平凡、在后 $b$ 个坐标取符号的一族分拆特征标满足正交关系。

设 $G$ 有限，$E_1, dots, E_r$ 是 $G$ 的复表示，$bold(lambda) = (lambda^(1), dots, lambda^(r))$ 为 $r$-分拆，记 $n_j = abs(lambda^(j))$，$n = sum_j n_j$。把 $I_n$ 切成相继的区组 $B_j$，$abs(B_j) = n_j$；逐区组稳定的置换组成 Young 子群，它在 $W_n (G)$ 中的原像 $H_bold(lambda)$ 是 Young 抛物子群，并同构于诸 $W_(n_j) (G)$ 的直积。

#definition[Specht–Kerber 表示][对 $G$ 的表示 $E$ 与杨图 $mu$，令 $E times.o S^mu$ 为 $E^(times.o abs(mu))$（按 $W_(abs(mu)) (G)$ 的自然作用延拓）同 $S^mu$（经 $W_(abs(mu)) (G) arrow.r.twohead frak(S)_(abs(mu))$ 拉回）的张量积。定义

$ W^bold(lambda) = op("Ind")_(H_bold(lambda))^(W_n (G)) lr(( (E_1 times.o S^(lambda^(1))) times.o dots times.o (E_r times.o S^(lambda^(r))) )) $。

其维数为 $ dim_(bb(C)) W^bold(lambda) = frac(n!, product_j n_j!) product_j (dim_(bb(C)) E_j)^(n_j) dim_(bb(C)) S^(lambda^(j)) $。]

抛物子群上表示的特征标分解为 Specht 侧因子与底群侧因子的乘积；底群侧因子是各轨道上 $E_j$ 的特征值在循环字处的乘积。底群上不同颜色指派对应的乘积特征标彼此正交，对底群分量取平均即得循环字轨道平均公式。

#theorem[不可约复表示的分类][设 $G$ 有限，$E_1, dots, E_r$ 是 $G$ 的全体两两非同构的不可约复表示，$r$ 等于 $G$ 的共轭类数。则 $W_n (G)$ 的不可约复表示同构类与权为 $n$ 的 $r$-分拆一一对应，对应由 $bold(lambda)$ 给出 $W^bold(lambda)$；特别地每个 $W^bold(lambda)$ 不可约，两个这样的表示同构当且仅当指标分拆相同。]

#proof[由底群等型正交关系与抛物子群特征标的因子分解可得各 $W^bold(lambda)$ 的特征标两两标准正交，故它们不可约且互不同构。又 $W_n (G)$ 的共轭类与权为 $n$ 的 $r$-分拆一一对应，个数与不可约表示的个数相同，从而上述构造已经穷尽全部不可约表示。]

$r$-部带状表是形状从空 $r$-分拆逐步增加到 $bold(lambda)$ 的一串链，其中每一步只在某一个部件上添加一个带状钩。记第 $i$ 步所改动的部件为 $f_bold(T)(i)$，所加带状钩的长度与高度分别为 $ell_bold(T)(i)$ 与 $op("ht")_bold(T)(i)$。固定步指标后，$r$-部带状表分解为各部件上普通带状表的乘积；再固定各步长度，分解仍成立，这正是下面求和公式的组合基础。

#theorem[花环积的 Murnaghan–Nakayama 规则][设 $G$ 有限，$E_1, dots, E_r$ 为 $G$ 的不可约复表示，$bold(lambda)$ 为权 $n$ 的 $r$-分拆。取 $pi in W_n (G)$ 的一个有序循环分解，其各轨道长度依次为 $mu_1, dots, mu_t$，第 $i$ 个轨道循环字的共轭类记为 $gamma_i$。则

$ chi_(W^bold(lambda)) (pi) = sum_bold(T) (-1)^(sum_(i=1)^t op("ht")_bold(T)(i)) product_(i=1)^t chi_(E_(f_bold(T)(i)))(gamma_i) $，

其中求和遍历形状为 $bold(lambda)$、长度为 $t$ 且第 $i$ 步所加带状钩的长度恰为 $mu_i$ 的 $r$-部带状表 $bold(T)$。]

#proof[把带符号的带状表加权和按步指标与步长作纤维分解，化为各部件上的普通 Murnaghan–Nakayama 求和与底群特征值之积；对底群分量逐轨道求和即得所述公式。]

若 $pi$ 是无符号置换，颜色全为平凡类，规则退化为对称群的 Murnaghan–Nakayama 规则；去掉一个长度为 $m$、颜色为 $gamma$ 的循环，相当于把某个部件换成去掉一个长度 $m$ 的带状钩所得的子图，并乘以 $(-1)^(op("ht")) chi_(E_j)(gamma)$ 后求和，这就是单循环递归。若 $G$ 交换，循环字等于轨道上底分量的乘积，规则化为关于线性特征标的显式公式；取 $G = bb(Z)/r bb(Z)$ 并用 $r$ 个特征标 $psi_k (z) = e^(2 pi upright("i") k z slash r)$，即得循环底群情形的 Murnaghan–Nakayama 规则。
