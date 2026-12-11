== 充分性、空间周期图与抽样调查

设 $(Omega, m_0)$ 为可测空间，$(P_theta)_(theta in Theta)$ 为其上的一族概率测度。子 $sigma$-代数 $m subset m_0$ 称为对 $(P_theta)$ 充分，若每个 $m_0$-可测事件 $A$ 的条件概率 $P_theta[A | m]$ 都有与 $theta$ 无关的 $m$-可测版本；对有限测度族，把事件换成有界可测函数，所得条件期望版本同样不依赖于参数。

#definition[充分统计量与最小充分统计量][
可测映射 $T : Omega -> S$ 称为充分统计量，若 $sigma(T)$ 充分；等价地，存在不依赖于参数的马尔可夫核 $kappa : S -> Omega$，它把 $P_theta$ 沿 $T$ 的像测度还原为 $P_theta$。若 $T$ 充分，且对每个充分统计量 $U$ 都有可测映射 $f$ 使 $T = f(U)$ 在公共零测集之外成立，则称 $T$ 最小充分。
]

充分性对包含关系与后复合封闭：包含充分 $sigma$-代数的子 $sigma$-代数仍充分，充分统计量与可测映射复合后仍充分，只要复合映射有可测左逆。Halmos–Savage 控制引理表明，被 $sigma$-有限测度控制的概率测度族等价于一个可数凸组合 $Q = sum_n w_n P_(theta_n)$。

#theorem[Fisher–Neyman 分解定理][
设 $(P_theta)$ 被 $sigma$-有限测度 $mu$ 控制，密度为 $p_theta$。则子 $sigma$-代数 $m$ 充分当且仅当存在非负的 $m$-可测函数 $g_theta$ 与非负可测函数 $h$，使 $p_theta = g_theta h$ 在 $mu$-几乎处处成立；统计量 $T$ 充分当且仅当 $p_theta (x) = g_theta (T(x)) h(x)$ 在 $mu$-几乎处处成立。
]
#proof[充分性方向在控制测度 $Q$ 下取条件期望，$g_theta$ 即 $upright("d") P_theta / upright("d") Q$ 关于 $m$ 的条件期望，它给出不依赖于参数的版本；反方向由密度的分解直接构造可测版本。]

若对一切 $theta$ 有 $p_theta (x) = c p_theta (x')$，$c > 0$，则称两点处的似然成比例。Lehmann–Scheffé 判据表明，只要充分统计量 $T$ 在似然成比例时取相同值，$T$ 就最小充分；参数空间可数或可分且密度连续时在公共零测集之外成立，离散样本空间上无需可数性或连续性假设。两次独立 Bernoulli 试验之和充分且最小充分，常值统计量则不充分。

称族 $(Q_theta)$ 完全，若每个可积且对一切 $theta$ 期望为零的实统计量都几乎处处为零。满秩指数族完全：一维情形由矩母函数到特征函数的唯一性得到，多元情形逐坐标化归，正态–卡方三参数族为其特例；中心化正态尺度族则不完全，$g(x) = x$ 即反例。完全性给出 Lehmann–Scheffé 唯一性：期望相同的两个可测函数几乎处处相等，平方可积无偏估计 $g_0(T)$ 即一致最小方差无偏估计。

#theorem[Basu 定理][
若 $T$ 是完全充分统计量，$A$ 是辅助统计量，即其分布不依赖于参数，则 $T$ 与 $A$ 独立。
]
#proof[充分性给出 $A$ 的有界可测函数的条件期望的、与参数无关的版本；两个这样的版本之差期望恒为零，由完全性几乎处处为零，故条件期望等于无条件期望。]

两个测度的版本同样成立：若 $P_1$ 关于 $P_0$ 的密度形如 $g(T(omega))$，则 $T$ 对 $(P_0, P_1)$ 充分，反之亦然；与 $T$ 在 $P_0$ 下独立的统计量在 $P_1$ 下仍独立，并成为辅助统计量。Neyman–Pearson 引理则断言似然比超过阈值的检验在其自身的第一类错误水平下最有力。

#theorem[Cochran 定理][
设 $X_1, dots, X_n$ 相互独立且都服从 $N(mu, sigma^2)$，$sigma > 0$。则样本均值 $bar(X)$ 与残差平方和 $S = sum_i (X_i - bar(X))^2$ 独立，$bar(X)$ 服从 $N(mu, sigma^2/n)$，而 $S/sigma^2$ 服从 $chi^2_(n-1)$。
]
#proof[平行轴恒等式 $sum_i (x_i - c)^2 = S(x) + n (bar(x) - c)^2$ 把平方和分解为正交的两部分，正态密度在正交变换下不变，故两部分独立且分布如上。]

两样本情形是同一分解的特例：合并均值与归一化对比 $sqrt(frac(n_1 n_2, n_1 + n_2)) (bar(Y) - bar(X))$ 独立，分布分别为 $N(mu, sigma^2/(n_1 + n_2))$ 与 $N(0, sigma^2)$。

设 $D subset bb(Z)^d$ 为有限格点集，$h : D -> bb(C)$ 为锥化函数，$X$ 为 $D$ 上的复值场，$e_s$ 为格点 $s$ 的特征。记锥化能量 $H(D, h) = sum_(s in D) norm(h(s))^2$，则锥化离散傅里叶变换为 $J_(D,h)(X; x) = H(D, h)^(-1/2) sum_(s in D) h(s) X(s) e_s(x)$，锥化周期图为 $I_(D,h)(X; x) = H(D, h)^(-1) norm(sum_(s in D) h(s) X(s) e_s(x))^2$。相应地，滞后 $k$ 处的锥化经验自协方差为 $hat(gamma)_(D,h)(X; k) = H(D, h)^(-1) sum_(p_1 - p_2 = k) h(p_1) overline(h(p_2)) X(p_1) overline(X(p_2))$，周期图正是它在滞后差集 $D - D$ 上按特征展开的结果。矩形格点盒上成立离散的特征正交关系与 Parseval–Plancherel 恒等式；减去常数均值不改变非零频率处的周期图。

记 $L(I, g) = integral_(bb(T)^d) (op("log") g(x) + I(x)/g(x)) dif x$ 为环面上的 Whittle 伪似然泛函，$d_(upright("IS"))(a, b) = a/b - op("log")(a/b) - 1$ 为 Itakura–Saito 散度。

#theorem[Whittle 伪似然的可辨识性与强制性][
设 $f, g$ 为 $d$ 维环面上严格正的连续谱密度。则 $L(f, g) - L(f, f) = integral_(bb(T)^d) d_(upright("IS"))(f(x), g(x)) dif x$，且 $L(f, g) = L(f, f)$ 当且仅当 $g = f$；若 $0 < f(x), g(x) <= M$，则 $integral_(bb(T)^d) (f(x) - g(x))^2 dif x <= 2 M^2 (L(f, g) - L(f, f))$。
]
#proof[逐点估计 $frac((a - b)^2, 2 op("max")(a, b)^2) <= d_(upright("IS"))(a, b)$ 给出强制性，而散度为零当且仅当 $a = b$；对 $x$ 积分即得结论。]

该结论在傅里叶网格上逐点成立。经验风险可与期望周期图的风险交换积分次序，有限样本偏差由 $g$ 的正下界控制，由此得到有限候选族上近似 Whittle 估计的 $L^2$ 相合性。

设 $U$ 为有限总体，$S$ 为随机抽样设计，一阶与二阶入样概率分别为 $pi_ell = mu(lr(\{ omega : ell in S(omega) \}))$ 与 $pi_(ell ell') = mu(lr(\{ omega : ell, ell' in S(omega) \}))$。Horvitz–Thompson 估计量为 $hat(F) = sum_(ell in S(omega)) f(ell)/pi_ell$；Hájek 均值估计量则以样本权重自归一化，当权重为入样概率的倒数且其和等于总体容量时，它就是 $hat(F)/N$。

#theorem[Horvitz–Thompson 估计量的矩][
若入样事件可测且 $f$ 的支集上 $pi_ell > 0$，则 $integral hat(F) dif mu = sum_(ell in U) f(ell)$，且其设计协方差由一、二阶入样概率显式确定。均匀 $q$-子集抽样下 $pi_ell = q/N$，方差为 $frac(N - q, q (N - 1)) lr((N sum_ell f(ell)^2 - lr((sum_ell f(ell)))^2))$。
]
#proof[按每个总体单元的入样指示函数展开并逐项积分即得无偏性；方差由指示函数两两乘积的期望决定，故只依赖二阶入样概率。]

设计协方差估计量在一、二阶入样概率均为正时无偏。对强度为 $t$ 的区组设计，均匀抽取区组在不超过 $t$ 阶上与不放回简单随机抽样具有相同的联合入样概率，即下降阶乘之比 $n^((s))/N^((s))$；但低阶入样概率一般不足以决定高阶矩。
