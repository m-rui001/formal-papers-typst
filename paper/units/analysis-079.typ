== 连续框架

设 $H$ 为 $bb(R)$ 或 $bb(C)$ 上的内积空间，$(Omega, mu)$ 为测度空间。族 $tau : Omega -> H$ 称为弱可测的，若对每个 $h in H$，函数 $alpha mapsto lr(chevron.l tau alpha, h chevron.r)$ 可测。有限维时弱可测与强可测一致。

#definition[连续 Bessel 族与连续框架][
设 $0 < a <= b$。弱可测族 $tau$ 称为连续 $(a, b)$-框架，若对每个 $h in H$，函数 $alpha mapsto norm(lr(chevron.l tau alpha, h chevron.r))^2$ 关于 $mu$ 可积，且
$ a norm(h)^2 <= integral_Omega norm(lr(chevron.l tau alpha, h chevron.r))^2 dif mu(alpha) <= b norm(h)^2. $
只要求上界时称为连续 $b$-Bessel 族；两个界相等时称为紧框架，$a = b = 1$ 时称为连续 Parseval 框架。
]

连续 Bessel 族诱导三个有界算子：分析算子 $T_tau : H -> L^2(Omega, mu)$ 把 $h$ 送到系数函数 $alpha mapsto lr(chevron.l tau alpha, h chevron.r)$ 的 $L^2$ 类，综合算子 $T_tau^*$ 是它的伴随，框架算子为 $S_tau = T_tau^* T_tau$。

#theorem[框架算子][
设 $tau$ 为连续 $b$-Bessel 族。则 $norm(T_tau) <= sqrt(b)$，$S_tau$ 自伴、正且 $norm(S_tau) <= b$，并有
$ lr(chevron.l S_tau h, h chevron.r) = integral_Omega norm(lr(chevron.l tau alpha, h chevron.r))^2 dif mu(alpha). $
若 $tau$ 为连续 $(a, b)$-框架，则 $a norm(h)^2 <= lr(chevron.l S_tau h, h chevron.r) <= b norm(h)^2$，$S_tau$ 可逆，$norm(S_tau^(-1)) <= a^(-1)$，且 $T_tau$ 下有界、值域闭。
]

#proof[上界由 Bessel 条件与稠密性得到，下界由框架条件得到；下界表明 $S_tau$ 自伴、正且下有界，故在完备空间中可逆，并给出 $a^(-1)$ 的逆范数界。]

在完备的 $H$ 中，连续 Bessel 族是连续框架，当且仅当 $S_tau$ 可逆，当且仅当 $T_tau$ 下有界，当且仅当 $T_tau$ 单射且值域闭。紧框架恰对应 $S_tau = a "id"$；Parseval 框架的分析算子是等距。取计数测度时，上述概念与离散 Bessel 族、离散框架重合。有限维时连续 $b$-Bessel 族满足 $integral_Omega norm(tau alpha)^2 dif mu(alpha) <= b dim H$，归一化的连续 Bessel 族迫使 $mu$ 为有限测度。

#proposition[规范对偶][
设 $tau$ 为连续框架，记 $hat(tau)(alpha) = S_tau^(-1/2)(tau alpha)$，$tilde(tau)(alpha) = S_tau^(-1)(tau alpha)$。则 $hat(tau)$ 是连续 Parseval 框架，$tilde(tau)$ 是 $tau$ 的对偶连续框架，即 $T_(tilde(tau))^* T_tau = "id"$；对任意对偶框架 $omega$ 与 $h in H$，
$ integral_Omega norm(lr(chevron.l omega alpha, h chevron.r))^2 dif mu(alpha) = integral_Omega norm(lr(chevron.l tilde(tau) alpha, h chevron.r))^2 dif mu(alpha) + integral_Omega norm(lr(chevron.l omega alpha - tilde(tau) alpha, h chevron.r))^2 dif mu(alpha). $
]

#proof[第一部分由 $S_tau$ 的谱演算得到；等式把 $omega$ 沿 $tilde(tau)$ 正交分解后逐项积分，因而规范对偶使系数的 $L^2$ 能量最小。]

把向量族换成取值于一族 Hilbert 空间 $K_alpha$ 的有界线性算子族 $chi_alpha : H -> K_alpha$，并把定义中的内积换成 $norm(chi_alpha h)^2$，即得连续 g-框架，其分析算子取值于平方可积截面模去几乎处处相等所成的直积分空间。为此先固定可测 Hilbert 丛：一列截面 $e_n$ 使每个纤维中 $lr(\{ e_n(alpha) | n in bb(N) \})$ 张成稠密子空间，且 $alpha mapsto lr(chevron.l e_m alpha, e_n alpha chevron.r)$ 可测。若每个 $alpha mapsto lr(chevron.l e_n alpha, s alpha chevron.r)$ 几乎处处可测，则 Dixmier 定理断言纤维内积与范数也几乎处处可测；纤维完备时，平方可积截面模去几乎处处相等所得的空间是 Hilbert 空间。弱可测的连续 g-Bessel 族的 g-框架算子自伴、正且范数不超过 Bessel 界，g-框架等价于该算子可逆，其规范对偶为 $chi_alpha S_chi^(-1)$；两个算子族 $xi$、$chi$ 的混合算子满足 $lr(chevron.l S_(xi, chi) f, g chevron.r) = integral_Omega lr(chevron.l chi_alpha f, xi_alpha g chevron.r) dif mu(alpha)$。若固定有界算子 $L$ 或 $K$ 并把下界中的 $norm(h)$ 换成 $norm(L^* h)$ 或 $norm(K^* h)$，便得到连续 $L$-框架与连续 K-框架；要求两族 $(X, Y)$ 的交叉积分夹在 $a norm(f)^2$ 与 $b norm(f)^2$ 之间则得到连续双框架，受控框架是其特例。

在欧氏空间 $bb(C)^n$ 上，弱可测等价于可测，Bessel 条件等价于平方可积，连续框架等价于 Gram 矩阵满足 $op("det")(G(u)) != 0$，Parseval 框架等价于 $G(u) = 1$，因而连续框架之集在 $L^2$ 中是开集。设 $H$ 的维数为 $d$，则 $m$ 次对称 Hilbert 张量空间的维数为 $binom(d + m - 1, m)$；若 $tau$ 弱可测且 $alpha mapsto norm(tau alpha)^(2m)$ 可积，则纯对称张量族是其上的连续 Bessel 族，且框架算子的迹为 $integral_Omega norm(tau alpha)^(2m) dif mu(alpha)$。

设 $tau : Omega -> H$ 与 $omega : Delta -> H$ 满足 $norm(tau alpha) <= 1$、$norm(omega beta) <= 1$，称
$ c(tau, omega) = sup_(alpha, beta) norm(lr(chevron.l tau alpha, omega beta chevron.r)) $
为两族的互相关度，此时 $c(tau, omega) <= 1$ 且阈值 $(1 + c(tau, omega))^2 / 4$ 落在 $(0, 1]$ 内。

#theorem[乘性熵不确定性原理][
设 $tau$ 与 $omega$ 分别为 $(Omega, mu)$、$(Delta, nu)$ 上的 $1$-有界连续 Parseval 框架，$phi$ 为 $(0, 1]$ 上严格正、连续、递减且次乘的函数。记
$ E_phi(h; tau) = integral_Omega norm(lr(chevron.l h, tau alpha chevron.r))^2 phi(norm(lr(chevron.l h, tau alpha chevron.r))^2) dif mu(alpha). $
则对单位向量 $h$，两个 $phi$-熵之积 $E_phi(h; tau) E_phi(h; omega)$ 有一个严格正的下界；指标集有限时不需要额外的可测性与可积性假设。
]

例如，$alpha mapsto (cos alpha, sin alpha)$ 在 $[0, 2 pi]$ 上给出连续框架，其框架算子为 $pi$ 倍恒等算子；$t mapsto (1, e^(2 pi i t))$ 在 $[0, 1]$ 上给出连续 Parseval 框架；常数非零族关于计数测度不是 Bessel 族。
