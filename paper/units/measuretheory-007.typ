== 重排、对称化与积分收敛准则

设 $E$ 为有限维实赋范空间，$mu$ 为其上的可加 Haar 测度。对 $Omega subset.eq E$，以原点为中心、与 $Omega$ 等测的开球记作 $Omega^*$；测度无限时它取为整个空间。函数在 $Omega$ 上的重排，就是把它的水平集换成同心球层。

#definition[对称递减重排与对称递增重排][设 $f : E -> [0, infinity]$ 可测。对称递减重排 $f^*$ 是截断函数 $1_Omega f$ 的 Schwarz 重排，它在 $Omega^*$ 上沿半径递减；对称递增重排由
$ f_*(z) = sup lr(\{ t >= 0 | mu(Omega) - mu(B(0, norm(z))) < mu(lr(\{ y in Omega | t < f(y) \})) \}) $
给出，即把水平集的径向体积分布反向。]

#theorem[保测性与 Hardy–Littlewood 下界][在上述设定下，$f^*$ 与 $f$ 等测，因而两者在各自定义域上的 $L^p$ 半范数对一切 $p in [0, infinity]$ 相等，并且在 $f$ 的下积分有限时 Bochner 积分保持不变。若 $Omega$ 的测度有限，$u, v >= 0$ 且乘积 $u v$ 在 $Omega$ 上可积，则把对称递增重排与对称递减重排配对时有
$ integral_(Omega^*) u_* v^* dif mu <= integral_Omega u v dif mu . $]

#proof[由 Cavalieri 原理，重排只改变水平集的形状而不改变其测度，故等测性以及 $L^p$ 范数、积分的保持都是层蛋糕表示的直接推论。Hardy–Littlewood 下界先对示性函数用保测性，再经单调逼近得到一般情形。]

在平面 $bb(R)^2$ 上，函数形式的 Steiner 对称化沿第一个坐标进行：固定 $x_2$，把 $t |-> f(t, x_2)$ 换成它在直线上的对称递减重排。所得函数关于 $x_1$ 偶对称、在 $x_1 > 0$ 上单调不增，并且在每条水平线上与 $f$ 等测。于是在水平纤维区域 $lr(\{ x | x_2 in T \})$ 上，它与 $f$ 整体等测，$L^p$ 半范数（$1 <= p < infinity$）、带竖直权的矩以及竖直方向的加权积分均保持不变，并满足 Riesz–Steiner 下积分不等式。Burton 的切片衰减估计表明，Steiner 对称函数在条带 $lr(\{ abs(x_1) > r \})$ 上的 $L^p$ 范数随 $r$ 衰减；取 $r = sqrt(abs(x_1))$ 得到平方根型推论。

#theorem[有限族 Steiner 对称化的同时收敛][设 $E$ 为非平凡有限维实内积空间，$s_1, dots, s_m$ 为有限体积的可测集。则存在半径 $r_1, dots, r_m$ 与一个严格递增的方向序列，使得沿该序列逐次作 Steiner 对称化时，各 $s_i$ 同时收敛到球 $B(0, r_i)$，其中 $mu(B(0, r_i)) = mu(s_i)$。]

#proof[关键步骤是有限族的 BV 紧性：若各族分量的周长一致有界，则可取一个严格递增的方向子列，使所有分量同时收敛且周长不增。对三个集合的情形直接作单调性论证，一般的有限族再由归纳得到。]

下面转向积分收敛。记 $T[f](t) = mu(lr(\{ abs(f) > t \}))$ 为可测函数 $f$ 的尾部函数。

#definition[一致可积与尾部集中][设 $(alpha, mu)$ 为测度空间，$lr((g_i)_(i in I))$ 为 Bochner 可积函数族。若对每个 $epsilon > 0$ 存在 $M > 0$，使
$ integral_(lr(\{ norm(g_i) > M \})) norm(g_i) dif mu < epsilon $
对一切 $i$ 成立，则称该族等度可积；若对每个 $epsilon > 0$ 存在测度有限的可测集 $K$，使 $integral_(K^c) norm(g_i) dif mu < epsilon$ 对一切 $i$ 成立，则称该族尾部集中。$L^1$ 范数一致有界、等度可积且尾部集中的函数族称为一致可积且尾部集中。]

#theorem[Bochner–Vitali 收敛定理][设 $E$ 为实赋范空间，$g_n$ 与 $g_0$ 均 Bochner 可积。则
$ integral norm(g_n - g_0) dif mu -> 0 $
当且仅当 $g_n$ 依测度收敛到 $g_0$，且族 $lr(\{ g_n \})$ 一致可积且尾部集中。]

#proof[必要性由依测度收敛与 $L^1$ 收敛的经典论证给出；充分性用尾部集中把积分限制到有限测度集，再由等度可积性控制大值部分，剩余部分依测度收敛。]

由此得到 Riesz–Scheffé 型判别：若 $g_n$ 依测度收敛且 $integral norm(g_n) dif mu -> integral norm(g_0) dif mu$，则 $L^1$ 收敛成立，且 $lr(\{ g_n \})$ 一致可积且尾部集中。$L^1$ 收敛蕴含 Bochner 积分收敛，连续复合保持依测度收敛；在有限测度空间上尾部集中自动成立。两类反例说明两个条件互不蕴含：$bb(R)$ 上平移的区间示性函数 $1_([n, n+1])$ 等度可积且 $L^1$ 有界却不尾部集中，而收缩的高峰 $(n+1) 1_((0, 1/(n+1)))$ 尾部集中却不满足等度可积。

de la Vallée–Poussin 判别法给出等度可积的 Orlicz 刻画。若函数族等度可积，则存在非负、单调、凸的超线性函数 $Phi$（$Phi(0) = 0$，$Phi(t)/t -> infinity$），使 $integral Phi(norm(g_i)) dif mu$ 一致有界；反之这样的控制推出等度可积性，在有限测度空间上它刻画一致可积性。对单个可积函数，$Phi$ 还可取成被指数函数控制。

#theorem[单调 Stieltjes 尾部比较][设 $T : (0, infinity) -> [0, infinity)$ 反单调、右连续且在无穷远处消失，$nu_T$ 为由它生成的 Stieltjes 测度，即 $nu_T((t, infinity)) = T(t)$。若对一切 $t > 0$ 有 $T[f](t) <= T(t)$，则对任何在 $(0, infinity)$ 上单调不减、$H(0) = 0$ 且 $lim_(t -> 0^+) H(t) = 0$ 的可测函数 $H$，有
$ integral_X H(abs(f)) dif mu <= integral_0^infinity H(t) dif nu_T(t) . $]

#proof[先把 $H$ 写成简单阶梯函数的单调极限，对每层用 Chebyshev–Markov 型尾部不等式 $G^+(t) T[f](t) <= integral G^+(abs(f)) dif mu$，再取极限。]

上述定理中的 $H$ 可取为广义 Young–Orlicz 函数 $A$，即在 $[0, infinity)$ 上连续、严格递增、$A(0) = 0$，且 $A(u)/u$ 在零与无穷远处分别趋于 $0$ 与无穷的函数。给定 $N$-函数 $Phi$ 与维数 $n$，Donaldson–Trudinger 的 Sobolev 共轭 $Phi_*$ 定义为
$ Phi_*^(-1)(s) = integral_0^s Phi^(-1)(tau) tau^(-(n+1)/n) dif tau $
的广义逆。当 $Phi$ 的指标满足 $0 < ell <= m < n$ 时，$Phi_*$ 仍是 $N$-函数，并满足 Simonenko 指标界、Fukagai–Narukawa 伸缩界与整体 $Delta_2$ 条件，其 $C^1$ 幂变换 $Phi_*(t)^((n-1)/n)$ 在全直线上连续可微；此外 $Phi(t)/Phi_*(t) -> 0$（$t -> infinity$），即共轭给出超线性控制。

最后，设 $T$ 为局部紧群形式的时间轴，右平移 $f^h(t) = f(t+h)$ 作用在局部 $L^p$ 空间上，给出 Bebutov 位移动力系统；Stepanov 半范数 $norm(f)_(S^p, t) = lr((integral_t^(t+1) norm(f(s))^p dif s)^(1/p))$ 定义了 Stepanov 有界函数空间。在有限区间上，时间反演 $f(t) |-> f(T-t)$ 是 $L^2$ 上自逆的线性等距：它保持范数与区间积分，一阶导数变号而二阶导数不变号。
