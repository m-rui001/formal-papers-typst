== 散度的构造、变分刻画与收缩

设 $phi : [0, infinity) -> bb(R)$ 在非负半轴上凸且连续、在正半轴上连续可微；这样的 $phi$ 称为可容许的 Bregman 生成元，凸性严格时称为严格凸生成元。凸性使割线斜率 $h |-> (phi(h) - phi(0)) / h$ 在正半轴上单调，而 $phi$ 在 $0$ 处不可右微分当且仅当该斜率在 $h -> 0$ 时趋于 $-infinity$；这正是边界处必须分两种情形约定的原因。

#definition[标量 Bregman 散度][设 $phi$ 为可容许生成元。对 $u, v >= 0$，令
$ B_phi (u, v) = phi(u) - phi(v) - phi'(v)(u - v) quad (v > 0), $
并约定 $B_phi (0, 0) = 0$；当 $v = 0 < u$ 时以 $phi$ 在 $0$ 处的右导数代入，右导数不存在时取 $B_phi (u, 0) = infinity$。]

凸性给出非负性；若 $phi$ 严格凸，则 $B_phi (u, v) = 0$ 当且仅当 $u = v$。对第一个变元的映射是凸的，严格凸生成元给出严格凸映射。给 $phi$ 加上仿射函数不改变 $B_phi$，三点恒等式则把 $B_phi (u, v)$、$B_phi (u, w)$ 与 $B_phi (w, v)$ 联系起来。标准生成元包括相对熵生成元 $u log u - u + 1$（右导数在 $0$ 处为 $-infinity$，故 $v = 0 < u$ 时散度为 $infinity$）、二次生成元 $u^2$、幂生成元 $u^p$（$p > 1$）与 Hellinger 生成元 $(sqrt(u) - 1)^2$。与生成元相联系的块质量轮廓 $h_phi (a) = a^2 (phi(1/a) - phi(0)) + a (phi(0) - phi(1))$ 同样对仿射扰动不变；对 $u log u$ 它等于 $-a log a$，并在 $(0, 1]$ 上为凹函数。

再设 $W$ 为预序集，$F, G : W -> bb(R)$。称 $F$ 为分级函数，如果 $w < v$ 当且仅当 $F(w) < F(v)$；在线性序上这等价于严格单调。记 $cal(C)(W)$ 为相邻对 $(x, y)$（即 $x < y$ 且二者之间没有其他元素）的集合，并记 $Delta F (x, y) = F(y) - F(x)$。

#definition[链上相对散度][设 $G$ 的增量处处非零。定义
$ cal(D)(F parallel G)|_W = - sum_((x, y) in cal(C)(W)) log lr(( frac(Delta F (x, y), Delta G (x, y)) )) Delta F (x, y), $
并要求该级数绝对可和。]

若 $W$ 与整数链或有限链序同构，则相邻对分别与 $bb(Z)$、${0, dots, n - 1}$ 一一对应，内蕴定义化为显式的逐步展开。取 $G$ 为标准索引分级 $I(w_k) = k$，则 $cal(D)(F parallel I)|_W = - sum_k Delta_k F log Delta_k F$。特别地，对可测单点预序上的概率测度 $mu$，其累积分布函数 $F_mu$ 相对 $I$ 的散度在 Shannon 熵有限时等于 $H(mu)$，而级数可和当且仅当 $H(mu) < infinity$。

#theorem[最大相对散度原理][设 $W$ 为非平凡有限链，$G$ 为分级函数，$a < b$。在所有值域下确界为 $a$、上确界为 $b$ 的分级函数中，
$ F^* (x) = a + frac(b - a, G(w_n) - G(w_0)) (G(x) - G(w_0)) $
是使 $cal(D)(F parallel G)|_W$ 取最大值的唯一分级函数。]

#proof[把 $F$ 的每个增量写成 $G$ 的增量与正系数之积，应用有限的对数—和不等式，并利用端点约束 $sum Delta F = b - a$ 求极值；等号条件迫使所有系数相同，即 $F = F^*$。]

若 $G$ 本身的值域端点为 $[a, b]$，则 $G$ 是自身的唯一极大元；当 $G$ 为标准索引分级且 $a = 0$、$b = 1$ 时，$F^*$ 是有限链上均匀分布的累积分布函数。

下面转向一般测度间的散度。设 $f$ 在正半轴上凸且 $f(1) = 0$，$f^*$ 为其 Legendre–Fenchel 共轭。

#theorem[$f$-散度的变分表示][设 $P, Q$ 为概率测度且 $P$ 关于 $Q$ 绝对连续。则
$ D_f (P parallel Q) = sup_T (bb(E)_P [T] - bb(E)_Q [f^* (T)]), $
其中上确界取遍可测、关于 $P$ 可积且使 $f^* (T)$ 关于 $Q$ 可积的测试函数。]

#proof[逐点应用 Fenchel–Young 不等式并积分即得上界；取 $T$ 为密度比处的近似次梯度，可使差值任意接近 $D_f (P parallel Q)$。]

把上确界限制在任意参数族上便得到下界。取 $f(t) = abs(t - 1) / 2$，其共轭在 $t <= 1/2$ 时为 $max(t, -1/2)$、在 $t > 1/2$ 时为 $infinity$，此时变分表示化为 $d_"TV" (P, Q) = sup_(abs(T) <= 1/2) (bb(E)_P [T] - bb(E)_Q [T])$，对任意概率测度成立，无需绝对连续性。

Amari 的 $delta$-信息分离为
$ D^(delta)(P parallel Q) = frac(delta P(Omega) + (1 - delta) Q(Omega) - H_delta (P parallel Q), delta (1 - delta)), $
其中 $H_delta$ 为 Hellinger 积分。逐点 Young 不等式 $a^delta b^(1 - delta) <= delta a + (1 - delta) b$ 给出非负性；对概率测度，$D^(delta)(P parallel Q) = 0$ 当且仅当 $P = Q$，且不超过 $1 / (delta (1 - delta))$。它满足 $delta$ 与 $1 - delta$ 互换的反对称性，在 $delta = 1/2$ 时等于平方 Hellinger 距离的四倍，并在可测映射与 Markov 核下单调不增。

幂型生成元 $f_alpha$ 在 $alpha < 1$ 时取 $1 - x^alpha$，在 $alpha = 1$ 时取 $x log x$，在 $alpha > 1$ 时取 $x^alpha - 1$，它在正半轴上恒为凸。$alpha = 1$ 给出 KL 散度；$alpha > 1$ 时 $D_(f_alpha) + 1 = H_alpha$，从而 Rényi 散度等于 $frac(1, alpha - 1) log (D_(f_alpha) + 1)$；$0 < alpha < 1$ 时则有 $D_(f_alpha) + H_alpha = 1$。高斯测度的 Hellinger 积分与 $delta$-信息分离都有显式闭式，等协方差时化为 Mahalanobis 型指数。

#theorem[幂型 $f_alpha$-散度的 Pinsker 下界][设 $1 < alpha$，$mu, nu$ 为同一可测空间上的概率测度。则
$ g_alpha lr((frac(1, 2) d_"TV" (mu, nu))) <= D_(f_alpha) (mu parallel nu), $
其中 $g_alpha (t)$ 在 $0 <= t < 1 / alpha$ 时取 $exp(2 (alpha - 1) t^2) - 1$（$alpha < 2$）或 $(4 t^2 + 1)^(alpha - 1) - 1$（$alpha >= 2$），在 $1 / alpha <= t < 1$ 时取 $(1 - t)^(1 - alpha) - 1$。]

函数 $g_alpha$ 在 $[0, 1)$ 上严格递增；当 $alpha != 2$ 时它在 $1 / alpha$ 处有跳跃，因此其广义逆须分段定义，并给出 $d_"TV" (mu, nu) / 2 <= g_alpha^(-1)(D_(f_alpha) (mu parallel nu))$。反方向上，若有限字母表上的概率质量函数满足 $v Q(x) <= P(x) <= u Q(x)$，其中 $0 <= v <= 1 <= u$，则反向 Pinsker 不等式以差商斜率之差 $R_alpha (u, v) = sigma_alpha (u) - sigma_alpha (v)$ 为常数控制 $D_(f_alpha)$，其中 $sigma_alpha (t) = (t^alpha - 1) / (t - 1)$、$sigma_alpha (1) = alpha$；相应的 Rényi 上界在 $alpha -> infinity$ 时趋于 $log u$。两端常数在 Bernoulli 分布与点质量处可以取等。

另一类由全变差导出的散度是中心化 hockey-stick 散度：当 $gamma >= 0$ 时 $E_gamma (mu parallel nu) = frac(1, 2)(d_"TV" (mu, gamma nu) - abs(1 - gamma))$，$gamma < 0$ 时取 $0$。它非负、自散度为零，$gamma = 1$ 时退化为半个全变差距离，并在 $[0, 1]$ 与 $[1, infinity)$ 上分别为凸。

#definition[收缩系数][对 Markov 核 $kappa$ 与概率测度族 $cal(P)$，定义
$ eta_f (kappa, cal(P)) = sup_(P != Q in cal(P)) frac(D_f (kappa P parallel kappa Q), D_f (P parallel Q)), $
其中 $kappa P$ 为 $P$ 经 $kappa$ 的像测度；Rényi 散度与全变差距离的收缩系数类似定义。]

数据处理不等式给出 $eta_f <= 1$，全变差收缩系数还不超过 Dobrushin 系数。对离散信道 $W$，其混淆图以输入符号为顶点，两个输入符号相邻当且仅当它们的输出分布有公共支撑。若存在两个输入符号的输出分布支撑不交，则对每个 $alpha in (0, infinity]$，Rényi 收缩系数都等于 $1$；反之，交叉概率 $1/4$ 的二元对称信道的混淆图是完全图，其全变差收缩系数严格小于 $1$。最后，两种归一化的平方 Hellinger 距离相差因子 $2$，亲和度等于 $1$ 减去半归一化的平方 Hellinger 距离；Hellinger 亲和度与 $1 + chi^2$ 在乘积测度上可乘，高斯测度的 $chi^2$ 散度在 $2 v_2 <= v_1$ 时取 $infinity$。
