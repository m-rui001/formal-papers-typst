== 度量局部斜率、正则测试函数类与度量黏性解

设 $(X, d)$ 为度量空间。度量空间没有线性结构，梯度只能由差商在一点附近的行为来刻画，这正是度量黏性解理论中替代欧氏梯度 $|nabla u|$ 的对象。

#definition[度量局部斜率][
对 $f : X -> bb(R)$ 与 $x in X$，令 $abs(nabla f)(x) in [0, infinity]$ 为 $f$ 在 $x$ 处的局部 Lipschitz 常数，即 $f$ 在 $x$ 附近关于距离 $d(x, y)$ 的最佳局部 Lipschitz 界；并定义上斜率与下斜率
$ abs(nabla^+ f)(x) = op("limsup")_(y -> x, y != x) frac((f(y) - f(x))_+, d(x, y)), quad abs(nabla^- f)(x) = op("limsup")_(y -> x, y != x) frac((f(x) - f(y))_+, d(x, y)) $
其中 $r_+$ 表示 $r$ 的正部。若 $abs(nabla f)(x) < infinity$，则称 $f$ 在 $x$ 处的度量局部斜率有限，并把它视为实数；否则该点处的斜率取为 $+infinity$。
]

三个斜率之间总有 $abs(nabla^+ f)(x) <= abs(nabla f)(x)$，而当 $f$ 局部 Lipschitz 时它们都有限。斜率的链式法则提供了把一元微积分搬到度量情形的工具。

#theorem[一元链式法则][
设 $g : bb(R) -> bb(R)$，$f : X -> bb(R)$。则复合函数 $x mapsto g(f(x))$ 的度量斜率、上斜率与下斜率，均可由 $g$ 在相应点的一阶行为与 $f$ 的相应斜率给出上界；若 $g$ 单调且在相应点可微，则这些上界成为等式。
]

#proof[
把差商 $frac(g(f(y)) - g(f(x)), d(x, y))$ 按 $g$ 的增量与 $f$ 的增量分解，再沿使差商趋于斜率的点列取上极限，即得所述上界；等号情形则由可微性给出的增量主部与单调性保证反向不等式。
]

在测地空间中，沿测地线可以把径向函数的斜率化为一元计算。

#proposition[径向函数的斜率][
设 $X$ 为测地空间，$x_0 in X$。则二次函数 $x mapsto frac(1, 2) d(x, x_0)^2$ 与日式括号函数 $x mapsto sqrt(1 + d(x, x_0)^2)$ 的度量局部斜率及其上、下斜率变体，都可沿测地线由相应一元径向函数的导数显式给出。
]

#proof[
上界由三角不等式与径向函数的单调性给出，下界则沿连接 $x_0$ 与 $x$ 的测地线取点列得到。
]

为了在 $X times (0, infinity)$ 上表述发展方程，需要选取合适的测试函数类，并使空间斜率具有足够的正则性。

#definition[测试函数类][
记 $cal(C)$ 为这样的函数 $psi : X times bb(R) -> bb(R)$ 所成的类：它在 $X times (0, infinity)$ 上局部 Lipschitz，对每个固定的 $x$，映射 $t mapsto psi(x, t)$ 在 $t > 0$ 处可微，且偏导 $partial_t psi$ 在 $X times (0, infinity)$ 上连续。记 $underline(cal(C))$ 为 $cal(C)$ 中满足下斜率与度量斜率相等、并且空间斜率 $x mapsto abs(nabla psi)(x, t)$ 连续的那些函数所成的子类。
]

由于 $cal(C)$ 中的函数只假定局部 Lipschitz，空间斜率未必上半连续，故常以它的上半连续包络
$ abs(nabla psi)^*(x, t) = op("limsup")_((y, s) -> (x, t)) abs(nabla psi)(y, s) $
代替斜率本身。这一测试函数类的选取，使黏性解的定义在 $u$ 的 Lipschitz 扰动下保持一致。

#definition[哈密顿量的松弛包络与度量黏性解][
对 $H : bb(R) -> bb(R)$ 与 $a, p in bb(R)$，令
$ H_a (p) = op("inf") lr(\{ H(q) | q >= 0, abs(q - p) <= max(a, 0) \}) $
称 $H_a$ 为 $H$ 的下松弛包络。称上半连续函数 $u : X times bb(R) -> bb(R)$ 是方程 $partial_t u + H(abs(nabla u)) = 0$ 在 $X times (0, infinity)$ 上的度量黏性下解，若对任意 $psi_1 in underline(cal(C))$、$psi_2 in cal(C)$ 以及任意 $p = (x, t)$（$t > 0$），只要 $u - psi_1 - psi_2$ 在 $p$ 处取局部极大，就有由 $partial_t psi_1 (x, t)$ 与 $H$ 在 $psi_2$ 的空间斜率处的取值（取其松弛形式）所给出的相应一阶不等式。上解以局部极小与相反方向的不等式相应定义；同时为下解与上解者称为度量黏性解。方程 $partial_t u - H(abs(nabla u)) = 0$ 的下解，则定义为把 $H$ 换成 $-H$ 所得方程的下解。
]

在带紧参数族的变分问题中，下面的变分原理把 Ekeland 原理的结论限制在空间变量上。

#theorem[乘积紧致的空间 Ekeland 变分原理][
设 $M$ 为完备度量空间，$K$ 为拓扑空间，$s subset K$ 非空紧，$Phi : M times K -> bb(R)$ 在 $M times s$ 上半连续且有上界。则存在 $(hat(x), hat(k)) in M times s$，其函数值与 $Phi$ 在 $M times s$ 上的上确界之差不超过事先给定的误差，并且对一切 $(x, k) in M times s$ 有
$ Phi(x, k) <= Phi(hat(x), hat(k)) + C thin d(x, hat(x)) $
其中 $C$ 为相应的罚项常数；关键之处在于罚项只含空间距离 $d(x, hat(x))$，而参数分量 $k$ 可以遍历整个紧集 $s$。
]

#proof[
取 $M times s$ 上的近似极大点；沿参数方向利用紧致性取收敛子列，再对完备度量空间 $M$ 应用 Ekeland 原理，上半连续性保证所得极限点仍满足变分不等式。
]
