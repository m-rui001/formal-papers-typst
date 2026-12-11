== 带符号数字表示、对称导数与向量分析

记数字集 $D = lr(\{ -1, 0, 1 \})$。带符号数字流是序列 $s = (s_n)_(n in bb(N))$，$s_n in D$，它表示的实数是二进级数 $"ev"(s) = sum_(n=0)^infinity s_n 2^(-(n+1))$。该级数绝对收敛，值落在 $[-1, 1]$ 内；在流前接一位数字 $d$ 满足 $"ev"(d :: s) = (d + "ev"(s)) / 2$。记前 $n$ 项的部分和为 $P_n(s)$，则 $"ev"(s) = P_n(s) + 2^(-n) "ev"(s')$，其中 $s'$ 为尾流，因而 $abs("ev"(s) - P_n(s)) <= 2^(-n)$；部分和另有精确的有理形式。流可由状态转移逐位生成。

在 $bb(R)$ 的子集上定义单调算子 $Phi(X) = lr(\{ (d + x) / 2 | d in D, x in X, abs(x) <= 1 \})$，并把它的最大不动点记为 $I$。$I$ 的元素可反复分解为 $(d + x) / 2$，故有一致有界关系上的余归纳原理。

#theorem[余归纳区间的刻画][
$I$ 恰为闭区间 $[-1, 1]$，也恰为全体带符号数字流在 $"ev"$ 下的像。换言之，$[-1, 1]$ 中每个实数都可表示为带符号数字流。
]
#proof[若 $x in I$，则由分解逐步取出数字即得表示该 $x$ 的流；反之由 $"ev"$ 的首尾递推式与 $[-1, 1]$ 对 $Phi$ 的封闭性即得。]

流的运算同样是构造性的：逐位取负、乘以单个数字、对 $[-1, 0]$ 中的值加 $1$、对 $[-1/2, 1/2]$ 中的值加倍、带进位的在线平均，以及在 $abs(x) <= y$ 且 $y >= 1/4$ 时的除法，都在 $"ev"$ 下给出精确结果。于是 $I$ 对取负、数字乘法、中点平均与上述除法封闭，而除法的两个界都是本质的。

设 $E$ 为实赋范空间。对 $f : bb(R) -> E$ 定义对称差商 $D_h f(x) = (f(x+h) - f(x-h)) / (2h)$ 与 Schwarz 二阶差商 $S_h f(x) = (f(x+h) + f(x-h) - 2 f(x)) / h^2$。

#definition[对称导数与 Schwarz 导数][
若 $h -> 0$ 且 $h != 0$ 时 $D_h f(x) -> v$，则称 $f$ 在 $x$ 处有对称导数 $v$；若 $S_h f(x) -> w$，则称 $f$ 在 $x$ 处有 Schwarz 二阶导数 $w$。对实值函数 $g$，上、下 Schwarz 导数分别定义为 $S_h g(x)$ 在 $h -> 0^+$ 时的上、下极限，取值于扩充实数。
]

经典可导蕴含对称可导且导数相同；若 $f$ 在 $x$ 附近可导且 $f'$ 在 $x$ 可导，则 $f$ 在 $x$ 处有 Schwarz 二阶导数 $f'(x)$ 的导数，$C^2$ 函数自然满足这一条件。与连续线性映射复合保持这两种导数；局部极大点处上 Schwarz 导数非正，极小点处下 Schwarz 导数非负。

#theorem[Schwarz 凸性、仿射刚性与正则性][
设 $g$ 在 $[a, b]$ 上连续，$a < b$。则 $g$ 在 $[a, b]$ 上凸当且仅当其下 Schwarz 导数在 $(a, b)$ 上处处非负；若上 Schwarz 导数在内部处处为正，则 $g$ 的最大值只能在端点取到。$g$ 在 $[a, b]$ 上等于其割线当且仅当其 Schwarz 二阶导数在内部处处为 $0$。若 $U$ 为开集，$g$ 与 $h$ 在 $U$ 上连续，且 $g$ 在每点 $x in U$ 有 Schwarz 二阶导数 $h(x)$，则 $g$ 在 $U$ 上是 $C^2$ 的。
]
#proof[用二次函数修正 $g$ 后应用内部极值原理；二次函数的 Schwarz 差商为常数，故这种修正只平移上、下 Schwarz 导数，界与凸性随之转移。]

例如 $x |x|$ 是 $C^1$ 的，在 $0$ 处 Schwarz 二阶导数为 $0$，却不是 $C^2$ 的；$abs(x)$ 与单点集的特征函数在 $0$ 处都有对称导数 $0$，却分别不可导与不连续。

设 $bb(R)[epsilon] / (epsilon^(n+1))$ 为截断多项式代数。$f$ 在 $t_0$ 处的 $n$ 阶 Taylor 射流是其中以 $f^((k))(t_0) / k!$（$k <= n$）为系数的元素，向量值曲线按分量定义。射流对加法、数乘、乘积、非零函数的倒数与商以及多项式复合封闭，并与截断相容；把它代入 $t - t_0$ 即得 $n$ 阶 Taylor 多项式，当 $f$ 为 $C^(n+1)$ 且 $abs(f^((n+1))) <= M$ 时，余项不超过 $M abs(t - t_0)^(n+1) / (n+1)!$。两条 $C^n$ 曲线在同一点射流相同，则与 $C^n$ 映射复合后射流仍相同。

#theorem[平面 Cauchy–Kovalevskaya 射流迭代的精确性][
设 $Omega subset bb(R)^2$ 为开集，$(0, x_0) in Omega$，$Y in C^(K+2)(Omega; bb(R)^m)$ 满足 $Y(0, x) = g(x)$ 以及 $partial_t Y = F(Y, Y_x, Y_(x x), t, x)$，其中 $F$ 关于各变量联合光滑。则由递推构造的 $K$ 阶时间射流在 $x_0$ 处等于 $t mapsto Y(t, x_0)$ 在 $0$ 处的 $K$ 阶 Taylor 射流，第 $i$ 阶递推给出 $partial_t^i Y(0, x_0)$（$i <= K$），并有相应的定量余项界。
]
#proof[光滑函数的混合导数可交换，故可对 $F$ 沿时间方向反复求导；每次求导只用到 $Y$ 的空间导数与 $F$ 的射流提升，所得递推恰为所定义的迭代。]

时间二阶方程可通过引入 $V = partial_t U$ 化为 $2m$ 维的一阶方程组；输运方程与热方程的例子都与该递推一致。

#theorem[参数化 Whitney 偶函数定理与一维 Morse 引理][
设 $E$ 为有限维实赋范空间，$g : bb(R) times E -> bb(R)$ 在 $(0, 0)$ 处光滑。若 $g$ 关于第一变量局部为偶函数，则存在在 $(0, 0)$ 处光滑的 $h$ 使 $g(t, y) = h(t^2, y)$；一般地，$g(t, y) = alpha(t^2, y) + t beta(t^2, y)$，其中 $alpha$、$beta$ 光滑。若 $f(0, 0) = 0$、$partial_t f(0, 0) = 0$ 且 $partial_t^2 f(0, 0) != 0$，则存在光滑的参数依赖局部变换，把 $f$ 化为非退化二次标准形。
]
#proof[偶函数情形由参数化 Borel 求和与平坦函数的平方根提升给出；Morse 情形则先以隐函数定理消去线性项，再用一维非退化二次型的标准形。]

两个结论都是精确的：$t$ 本身不能局部写成 $h(t^2, y)$，而 $t^3$ 虽有 $f(0, 0) = 0$ 与 $partial_t f(0, 0) = 0$，却无标准形。

最后考虑 $bb(R)^n$ 上的向量分析算子。第 $i$ 个坐标偏导数是 Fréchet 导数在第 $i$ 个基向量上的取值；散度是对角偏导数之和，梯度是偏导数组成的向量，Laplace 算子是纯二阶偏导数之和，它们分别等于 Fréchet 导数的迹与 Hessian 的迹，并保持紧支集。三维时叉积是连续双线性且与特殊正交变换相容的映射，逐点叉积保持光滑性；旋度为 $sum_i e_i times partial_i F$。

#theorem[三维向量分析的恒等式][
设各函数在所论点处足够光滑。则
$ op("div")(phi F) = chevron.l nabla phi, F chevron.r + phi op("div") F $，
$ nabla times (nabla f) = 0 $，
$ op("div")(nabla times F) = 0 $，
$ op("div")(F times G) = chevron.l G, nabla times F chevron.r - chevron.l F, nabla times G chevron.r $，
$ nabla times (phi F) = phi (nabla times F) + (nabla phi) times F $，
以及 $ nabla times (nabla times F) = nabla op("div") F - Delta F $。
]
#proof[逐坐标展开并对二阶混合偏导数使用 Schwarz 对称性即得；叉积的出现来自行列式的反对称性。]

此外，在 $x != 0$ 处 $nabla norm(x) = norm(x)^(-1) x$，$Delta norm(x) = (n - 1) / norm(x)$，更一般地，若 $g$ 在 $norm(x)$ 处二阶可微，则 $Delta (x mapsto g(norm(x))) = g''(norm(x)) + ((n - 1) / norm(x)) g'(norm(x))$。
