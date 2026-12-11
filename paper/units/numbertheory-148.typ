== 有理数域上的 Linnik 定理：盒样条光滑核与显式公式的围道估计

设 $delta > 0$。对函数 $g$ 与 $u in bb(R)$，一步归一化盒卷积定义为
$ (T_delta g)(u) = delta^(-1) integral_(u-delta)^u g(t) dif t. $
令 $B_(delta,1)$ 为区间 $[0,delta]$ 上的示性函数乘以 $delta^(-1)$，并递归地令
$ B_(delta,k+2) = T_delta B_(delta,k+1). $
于是 $B_(delta,k)$ 是步宽为 $delta$ 的 $k$ 重归一化盒样条。

#definition[固定支撑的盒样条权][
  对正整数 $ell$，令 $delta_ell = 1/(2 ell)$，并置
  $ w_ell (u) = B_(delta_ell, ell)(u - 1/2), quad u in bb(R). $
]

由构造，$B_(delta,k)$ 处处非负，并且当 $k >= 1$ 时在 $[0,k delta]$ 之外为零。因此 $w_ell$ 处处非负、支撑于 $[1/2,1]$，且满足 $w_ell(u) <= 2 ell$；当 $ell >= 2$ 时它在 $bb(R)$ 上连续，并且总是 Lebesgue 可积的。记其双边 Laplace 变换为
$ F_ell(z) = integral_(-infinity)^infinity w_ell(u) e^(-z u) dif u. $
由 $ell$ 重卷积的结构可得闭式：当 $z != 0$ 时
$ F_ell(z) = e^(-z/2) lr(( frac(1 - e^(-z/(2 ell)), z/(2 ell)) ))^ell, $
而 $F_ell(0) = 1$，这与 $integral w_ell(u) dif u = 1$ 一致。当 $sigma$ 与 $x$ 为实数时，$F_ell(-sigma log x)$ 的虚部为零。此外，当 $ell >= 3$ 时，$w_ell$ 是可容许的围道权：其变换在所需的带状区域内全纯，并沿竖直线具有足以使围道积分绝对收敛的衰减。

#theorem[主项与 Siegel 零点][
  设 $ell >= 2$。若 $x >= e^(2 ell)$，则
  $ (ell / log x)^ell x <= op("Re") F_ell(-log x), $
  而对任意 $x > 1$ 该实部均为正。又若 $0 < beta_1 < 1$ 且 $c <= 1$，则
  $ (1/4) min(1, (1-beta_1) log x) op("Re") F_ell(-log x) <= op("Re") F_ell(-log x) - c op("Re") F_ell(-beta_1 log x). $
]

#proof[
  把闭式代入 $z = -log x$，并利用 $x >= e^(2 ell)$ 时 $x^(1/(2 ell)) >= 2$，即得主项下界，正性则由 $w_ell$ 非负与 $x^u$ 为正直接得到。零点差估计将 $F_ell(-beta_1 log x)$ 与 $F_ell(-log x)$ 的闭式相除后逐因子估计，被减项相对于主项的损失由因子 $min(1, (1-beta_1) log x)$ 控制。
]

同一族闭式还给出沿竖直方向的估计。若 $ell >= 1$、$x > 1$ 且 $op("Re") s >= 0$，则
$ abs(F_ell(-s log x)) <= x^(op("Re") s). $
若进一步 $ell >= 2$、$x >= e^(2 ell)$ 且 $s != 0$，则
$ abs(F_ell(-s log x)) <= 4^ell norm(s)^(-ell) x^(-(1-op("Re") s)) op("Re") F_ell(-log x). $
特别地，在竖线 $op("Re") s = -1/2$ 上有
$ abs(F_ell(-(-1/2 + i t) log x)) <= x^(-1/4) (4 ell / log x)^ell norm(-1/2 + i t)^(-ell). $

下面转到有理模一侧。设 $d$ 为正整数，记 $frak(m)_d$ 为有限部分为 $d$ 的有理模，$phi$ 为欧拉函数。

#proposition[有理模的导子与射线类群][
  $frak(m)_d$ 的有限部分的绝对范数为 $d$，它在 $bb(Q)$ 上的解析导子也等于 $d$。模 $frak(m)_d$ 的射线类群与射线类特征的个数都等于 $phi(d)$；由 $frak(m)_d$ 诱导的每个本原特征的导子范数不超过 $d$，且特征在任意类上的取值模长为 $1$。
]

设 $L(s, chi)$ 为射线类 Hecke L-函数。它在每个 $rho != 1$ 处解析，其在 $rho$ 处的零点重数等于它在该点的非负解析阶；特别地，若 $beta_1 < 1$ 是单实零点，则该解析阶为 $1$。若 $chi$ 是二次射线类特征而 $L(s,chi)$ 有实零点 $beta < 1$，则 $1-beta$ 具有显式的正下界。

记 $a_chi(n)$ 为模 $frak(m)_d$ 的对数导数系数。若 $p > d$ 为素数，则 $a_chi(p) = chi(frak(p)) log p$，其中 $frak(p)$ 是 $p$ 上方的素理想。一般地有 $norm(a_chi(n)) <= log n$，并且对非素的 $n$，除 $n$ 为素数的高次幂外均有 $a_chi(n) = 0$。特征的正交关系可以用来检测素数 $p > d$ 是否落在给定的剩余类 $a mod d$ 中。

#theorem[显式公式中的围道估计][
  假设不超过 $x$ 的素数中没有属于剩余类 $a mod d$ 的，则光滑化的特征和由高次素数幂的贡献控制。在显式公式中，沿竖线 $op("Re") s = -1/2$ 的积分之和以及 $s = 0$ 处零点阶的贡献之和都有显式上界；这两个上界与高次素数幂一侧的界一起，相对于 $d^(-5/2) op("Re") F_ell(-log x)$ 都给出幂次节省。
]

#proof[
  对数导数系数把素数贡献与高次素数幂贡献分开：素数贡献由正交关系与“无素数”的假设消去，剩下的部分用 $norm(a_chi(n)) <= log n$ 估计。竖线积分用上面的左竖线界逐特征求和，$s = 0$ 处的项用零点重数与解析阶的对应关系处理；两者的界都含有 $d$ 的负幂，足以压过 $F_ell(-log x)$ 中的 $x$ 因子。
]

以上估计合起来给出了 $bb(Q)$ 上 Linnik 定理所需的全部解析输入。
