== 向量分拆、带权 Delannoy 数与带权格路

#definition[标量与向量分拆数][
  设 $iota$ 为有限指标集，$kappa$ 为有限坐标集。给定正整数生成元 $d_i$ 与整数 $s$，标量分拆数 $W(s, bold(d))$ 是方程 $sum_i d_i x_i = s$ 的非负整数解的个数，当 $s < 0$ 时约定为 $0$。给定非零的非负整数列向量族 $c_i in bb(N)^kappa$ 与目标 $bold(s) in bb(Z)^kappa$，向量分拆数 $W(bold(s), bold(D))$ 是方程组 $sum_i x_i c_i = bold(s)$ 的非负整数解的个数，当 $bold(s)$ 有负坐标时约定为 $0$。
]

列向量非零且坐标非负，故解集有限，并且 $W(bold(s), bold(D)) > 0$ 当且仅当该方程组有非负整数解。按 $x_j = 0$ 与 $x_j >= 1$ 分类，得到关于任一生成元的删除或使用递推；坐标集只有一个元素时，向量分拆数就是标量分拆数。若生成元是非零整数，记负生成元的个数为 $k$，则带符号的标量分拆数满足
$ W(s, bold(d)) = (-1)^k W(s + sum_(d_i < 0) d_i, abs(bold(d))) , $
即每个负生成元带来一次变号与一次平移。在允许负指数的级数环中，每个 $1 - t^a$（$a != 0$）都可逆，$a < 0$ 时的逆由几何级数平移得到。

#theorem[生成级数恒等式][
  设 $R$ 为交换环。在一元形式幂级数环中
  $ (sum_(s >= 0) W(s, bold(d)) t^s) product_(i in iota) (1 - t^(d_i)) = 1 , $
  在多元形式幂级数环中相应地有
  $ (sum_(bold(s)) W(bold(s), bold(D)) bold(t)^(bold(s))) product_(i in iota) (1 - bold(t)^(bold(c)_i)) = 1 . $
]

#proof[把每个因子展开为几何级数并逐项相乘，$t^s$ 的系数恰是分拆数；亦可对生成元个数使用删除或使用递推作归纳。]

对两行生成元 $w_i > 0$、$v_i in bb(Z)$，双重分拆数是方程组 $sum_i x_i w_i = U$、$sum_i x_i v_i = V$ 的非负整数解数；当 $v_i >= 0$ 时它与二列向量分拆数一致。

#theorem[Cayley 消元约化][
  设 $iota$ 非空，$gcd(w_i, abs(v_i)) = 1$ 且任意两列不共线。则
  $ W((U, V), bold(D)) = sum_(j in iota) W(l_j, bold(d)_j) , $
  其中 $l_j = U v_j - V w_j$，$d_(j, i) = w_i v_j - v_i w_j$（$i != j$），右端为带符号的标量分拆数。
]

#proof[取法向量 $(v_j, -w_j)$ 与目标作内积，消去第 $j$ 个变量后剩下一道标量分拆方程；对 $j$ 求和并利用列互素与两两不共线，即得解的一一对应。]

三个反例分别表明 $U >= 0$、列互素与两两不共线缺一不可。

#theorem[Sylvester 波分解与准多项式性][
  设 $d_i > 0$，并把 $product_i (1 - t^(d_i))$ 在 $bb(Q)[t]$ 中分解为分圆多项式的幂 $product_n Phi_n(t)^(m(n))$，其中 $m(n)$ 是满足 $n divides d_i$ 的指标 $i$ 的个数，$n$ 遍历各 $d_i$ 的正因子。由相应的部分分式分子多项式定义第 $n$ 个波 $W_n(s, bold(d))$，则
  $ W(s, bold(d)) = sum_n W_n(s, bold(d)) , $
  每个波是周期为 $n$ 的准多项式，因而 $W(s, bold(d))$ 是周期为各 $d_i$ 的正因子的最小公倍数的准多项式。
]

#proof[分圆分解给出 $product_i (1 - t^(d_i))^(-1)$ 的部分分式展开，每一项是多项式乘以 $(1 - t^n)^(-1)$ 的幂，其系数按 $s mod n$ 分段为多项式。]

设 $R$ 为交换半环，$alpha, beta, gamma in R$。带权 Delannoy 数 $D_(alpha, beta, gamma)(m, n)$ 由边界值 $D(0, n) = beta^n$、$D(m, 0) = alpha^m$ 与递推 $D(m + 1, n + 1) = alpha D(m + 1, n) + beta D(m, n + 1) + gamma D(m, n)$ 逐行确定。给东向、北向、东北向步分别赋权 $alpha, beta, gamma$，则它正是到 $(m, n)$ 的所有 Delannoy 路的权重之和；用 $a$、$b$、$c$ 种颜色的步组成的着色词，其个数等于 $D_(a, b, c)(m, n)$。当权为非负实数时，它对各权单调，且在 $alpha + beta + gamma <= 1$ 时不超过 $1$。

#theorem[Fray–Roselle 闭式与三项递推][
  对任意交换半环 $R$，
  $ D_(alpha, beta, gamma)(m, n) = sum_(k = 0)^(op("min")(m, n)) binom(m + n - k, m) binom(m, k) alpha^(m - k) beta^(n - k) gamma^k . $
  若 $R$ 为交换环且 $d_n = D_(alpha, beta, gamma)(n, n)$，则
  $ (n + 2) d_(n + 2) = (2n + 3)(2 alpha beta + gamma) d_(n + 1) - (n + 1) gamma^2 d_n . $
]

#proof[按东北步的个数 $k$ 给路分类，余下的东步与北步可任意排列；闭式代入边界与递推即可验证，中心情形的三项递推由闭式作二项式变换得到。]

取 $alpha = beta = gamma = 1$ 得 Delannoy 数 $D(m, n) = sum_(k = 0)^(op("min")(m, n)) binom(m + n - k, m) binom(m, k)$，其中心数满足 $(n + 2) D(n + 2) + (n + 1) D(n) = 3(2n + 3) D(n + 1)$。

第一象限中的 Motzkin 路由上升、下降与水平步组成；Dyck 路是其中不含水平步的特例，半长度为 $n$ 的 Dyck 路等同于长度 $2n$ 的无水平步 Motzkin 路；Schröder 路把水平步换成横跨两格的长水平步，水平长度为 $2n$；$0$-Schröder 路还要求长水平步只出现在高度 $0$ 处。每步起点的横坐标与高度同奇偶，故 $0$-Schröder 路的长水平步必起于偶数横坐标。给定 $a, b, c : bb(N) -> R$，位于高度 $h$ 的上升、下降、水平步分别带权 $a(h)$、$b(h)$、$c(h)$，路权为各步权之积；$M_n(a, b, c)$、$D_n(a, b)$、$S_n(a, b, c)$、$S_n^0(a, b, c_0)$ 依次为上述四类路的总权和，其中 $0$-Schröder 路的长水平步取常权 $c_0$。

#theorem[首达递推与标号桥][
  四类路权和都满足首达递推；在 $0$-Schröder 路中，正高度处没有长水平步，故其抬升的游程必为 Dyck 路，$S_n^0$ 由移位后的 $D_n$ 表示。若每一步在高度 $h$ 处分别从标号集 $A_h$、$B_h$、$C_h$ 中取标号，则带标号路的权重和等于把 $a(h)$ 换成 $sum_(x in A_h) w_A(x)$ 等所得的权和；取各标号权为 $1$，即得标号路的个数等于把 $a(h)$ 换成 $A_h$ 的基数所得的权和。
]

#proof[首达分解给出路与其第一段游程及后续部分的唯一分解；标号桥则对每一步把标号上的求和并入该步的权，再对所有路求和。]
