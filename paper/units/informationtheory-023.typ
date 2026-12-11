== 差分隐私的机制与分析界

设 $X$ 为可测空间，$P, Q$ 为其上的概率测度。称 $P$ 与 $Q$ 是 $(epsilon, delta)$-近似不可区分的，若对每个可测集 $E subset X$ 都有 $P(E) <= e^epsilon Q(E) + delta$ 与 $Q(E) <= e^epsilon P(E) + delta$。机制称为 $(epsilon, delta)$-差分隐私的，若它在每对相邻输入上的输出分布都满足这一条件。迭代机制的隐私界可由区间上的一对单调函数刻画。

#definition[合适对][设 $L, U : [0, 1] -> [0, 1]$ 非降。若对任意 $alpha, beta in [0, 1]$ 有 $L(alpha) <= beta$ 当且仅当 $alpha <= U(beta)$，则称 $(L, U)$ 为 $[0, 1]$ 上的合适对。]

伴随条件给出区间的对称性：$beta in [L(alpha), U(alpha)]$ 当且仅当 $alpha in [L(beta), U(beta)]$。对 $d$ 步迭代仍有 $L^d(alpha) <= beta$ 当且仅当 $alpha <= U^d(beta)$，且 $U^d(alpha)$ 关于 $d$ 单调不减，$U^d(alpha) <= 1 - L^d(1 - alpha)$，$L^d(U^d(alpha)) <= alpha$；两个相互的上界 $alpha <= U^d(beta)$ 与 $beta <= U^d(alpha)$ 蕴含全部互补的上界与下界。恒等对是合适对，但也存在把 $[0, 1]$ 映入自身的单调函数不构成合适对。

取单步上界 $U_"DP"(alpha) = min(e^epsilon alpha + delta, min((e^epsilon + delta - 1 + alpha)/e^epsilon, 1))$，并令 $L_"DP"(alpha) = 1 - U_"DP"(1 - alpha)$。当 $epsilon >= 0$、$0 <= delta < 1$ 时，$(L_"DP", U_"DP")$ 是合适对。

#theorem[$d$ 步闭式界][对 $epsilon >= 0$、$0 <= delta < 1$ 与 $alpha in [0, 1]$，$U_"DP"$ 的 $d$ 次迭代有闭式：$epsilon = 0$ 时等于 $min(alpha + d delta, 1)$；$epsilon > 0$ 时，在切换步数 $tau_(epsilon, delta)(alpha) = ceil((1/epsilon) ln((e^epsilon + 2 delta - 1)/((e^epsilon + 1)(e^epsilon alpha - alpha + delta))))$ 之内等于 $e^(d epsilon) alpha + delta (e^(d epsilon) - 1)/(e^epsilon - 1)$，其后由以 $1$ 截断的表达式给出。]

#proof[对 $d$ 归纳。单步界由近似不可区分性的定义直接得到，迭代时在两段表达式中分别展开递推，并核对切换步数处两侧取值一致；下界由互补表示给出。]

记 $Q(x) = integral_x^infinity phi_(0, 1)(t) dif t$ 为标准正态上尾函数，$Q^(-1)(delta) = inf lr(\{ x | Q(x) <= delta \})$。则 $Q(Q^(-1)(delta)) <= delta$，且 $delta <= 1/10$ 时 $1 < Q^(-1)(delta)$。

#theorem[高斯机制][设 $epsilon > 0$，$delta in (0, 1/2)$，$Delta >= 0$，且 $sigma >= Delta (Q^(-1)(delta) + sqrt(Q^(-1)(delta)^2 + 2 epsilon))/(2 epsilon)$。若两个同方差乘积高斯测度的均值之差的欧氏范数不超过 $Delta$，则它们是 $(epsilon, delta)$-近似不可区分的。]

#proof[尺度定义满足精确的隐私损失阈值恒等式，它把尾部概率 $delta$ 恰好分配给似然比阈值两侧的超出量；对乘积高斯测度按坐标分解即可。]

噪声尺度低于该阈值时结论不成立，而均值不同的高斯测度不是任何纯 $(epsilon, 0)$-不可区分的。在无穷时域上，轨迹空间为 $ell^2(bb(N); bb(R)^n)$，$beta$-邻接指 $norm(v - w)_(ell^2) <= beta$，算子的敏感度为相邻轨迹上像差的范数上确界，对有界线性算子它等于 $beta norm(G)$；给输出加上坐标独立的高斯噪声并按上述尺度校准，即得轨迹的 $(epsilon, delta)$-差分隐私。对角高斯测度给出加权版本：若每个坐标满足 $beta_i sqrt(2 ln(1.25/delta)) <= epsilon sigma_i$，则在 $beta$-加权邻接下坐标独立的高斯机制是 $(epsilon, delta)$-差分隐私的。

#theorem[Rényi 矩会计][设 $lambda > 0$。若每一步的两个自适应转移核对任意历史的对数矩母函数都不超过 $C_t$，则 $T$ 步交互转录分布的对数矩母函数不超过 $sum_(t < T) C_t$。若两个方向的对数矩母函数均不超过 $B$，则可由 $B$ 与 $lambda$ 得到 $(epsilon, delta)$，使两个测度是 $(epsilon, delta)$-近似不可区分的。]

#proof[对步数归纳；每一步用对数矩母函数在马尔可夫核下的数据处理不等式，转换部分把 Hellinger 积分的指数上界代回定义。]

对数矩母函数在可测映射与马尔可夫核下满足数据处理不等式，并对独立乘积测度可加。各向同性高斯测度的 Rényi 散度有闭式 $D_alpha (cal(N)(m_1, v I) || cal(N)(m_2, v I)) = alpha norm(m_1 - m_2)^2/(2 v)$，由此得到欧氏高斯机制的隐私界。子采样情形依赖二项式指数矩界：当 $2 b (N - 1) <= 1$ 时，$sum_(j = 0)^N binom(N, j) (1 - q)^(N - j) q^j e^(b j (j - 1)) <= e^(6 b N (N - 1) q^2)$；结合 Hellinger 积分的二项式展开，得到 $n norm(m_1 - m_0)^2/v <= 1$ 时子采样高斯机制的非渐近矩界。

对概率测度 $P, Q$，权衡函数 $T(P, Q)(alpha)$ 定义为第一类错误不超过 $alpha$ 的随机化检验的第二类错误的下确界。它在 $[0, 1]$ 上非增且凸，并由 Neyman–Pearson 阈值检验达到；可测映射给出 $T(P, Q)(alpha) <= T(g_* P, g_* Q)(alpha)$。有效权衡函数对逐点下确界的下凸包封闭，这给出并行组合。

#theorem[权衡函数刻画][概率测度 $P, Q$ 是 $(epsilon, delta)$-近似不可区分的，当且仅当对一切 $alpha in [0, 1]$ 有 $max(0, 1 - delta - e^epsilon alpha, e^(-epsilon)(1 - delta - alpha)) <= T(P, Q)(alpha)$。]

#proof[在两个方向上分别用 Neyman–Pearson 检验刻画最大第一类错误，所得阈值条件与曲棍球棒散度 $H_(e^epsilon)(P || Q) = sup_E (P(E) - e^epsilon Q(E))$ 及其反向散度均不超过 $delta$ 等价。]

#example[典型机制][截断 Laplace 机制在单坐标 $k$-邻接下取尺度 $k/epsilon$ 与截断半径 $(k/epsilon) ln(m (e^epsilon - 1)/delta + 1)$，即得 $(epsilon, delta/(2m))$-不可区分，坐标独立的乘积版本把 $m$ 换成坐标数，并在互不相交的块上并行组合。Report-Noisy-Max 机制给每个分数加独立的 Laplace 噪声并输出最大坐标的下标：当分数单调变化且变化量不超过 $Delta$ 时它满足纯 $(Delta/b, 0)$-隐私，非单调情形下该结论不成立。稳定性直方图对非空计数加尺度 $2/(epsilon n)$ 的截断 Laplace 噪声，并抑制计数不超过 $1$ 的桶；它是 $(epsilon, delta)$-差分隐私的，并在 $n >= max(1, ceil(18 ln(1/(beta delta))/(alpha epsilon)))$ 时以至少 $1 - beta$ 的概率同时达到 $ell_infinity$ 精度 $alpha$。]

其余结论刻画放大与不可能性。设概率测度 $mu, nu$ 的总变差距离不超过 $Delta$，核 $K$ 的任意两个输出都是 $(alpha, 0)$-不可区分的；凸性不等式 $delta alpha <= ln(1 + delta (e^alpha - 1))$ 表明混合测度是 $(ln(1 + Delta (e^alpha - 1)), 0)$-不可区分的，$Delta = 0$ 与 $Delta = 1$ 分别退化为相等与原假设，二元空间上的例子说明该界是精确的。在共享随机性下，$rho$-可重复性对依赖种子的后处理封闭；离散分布的极大耦合以总变差距离达到不一致概率的下界，因而纯 $(epsilon, 0)$-隐私机制在相互邻接的数据集上的输出总变差距离不超过 $(e^epsilon - 1)/(e^epsilon + 1)$。反之，未加噪的经验直方图对任何 $delta < 1$ 都不是差分隐私的，方差为零或过小的高斯噪声也不能提供近似不可区分性。
