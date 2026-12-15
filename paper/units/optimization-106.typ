== 条件梯度法的线搜索与支撑球凸性

设 $E$ 为实内积空间，$X subset.eq E$ 非空，$f: E -> bb(R)$，$g: E -> E$。给定 $g in E$，若 $v in X$ 且对所有 $z in X$ 有
$ chevron.l g, v chevron.r <= chevron.l g, z chevron.r , $
则称 $v$ 为方向 $g$ 的线性最小化预言。于是任意 $x in X$ 满足间隙 $chevron.l g, x-v chevron.r >= 0$。

#definition[条件梯度轨迹][
设 $(x_t)$、$(v_t)$、$(gamma_t)$ 为序列。若 $x_0 in X$，每个 $v_t$ 是方向 $g(x_t)$ 的线性最小化预言，$0 <= gamma_t <= 1$，且
$ x_(t+1) = (1-gamma_t)x_t + gamma_t v_t , $
则称其为条件梯度轨迹。若每步极小化 $eta in [0,1]$ 上的 $f((1-eta)x_t+eta v_t)$，称为精确线搜索轨迹。记 $a_t = chevron.l g(x_t), x_t-v_t chevron.r$；若 $x_t != v_t$ 且 $L>0$，令
$ gamma_t = op("min")(1, frac(a_t, L norm(x_t-v_t)^2)) , $
分母为零时取 $gamma_t=0$，则称为 $L$ 短步长轨迹。当 $X$ 凸时，两类轨迹的迭代均留在 $X$。
]

#theorem[下降性][
设 $X$ 凸。精确线搜索轨迹满足 $f(x_(t+1)) <= f(x_t)$，故目标值单调不增。若 $g$ 是 $L$-Lipschitz 的且 $L>0$，则短步长轨迹满足
$ f(x_(t+1)) <= f(x_t) - frac(1,2) gamma_t a_t . $
]

#proof[
精确线搜索的下降性直接由 $eta=0$ 可行得到。对短步长，令 $d_t=v_t-x_t$，由 $L$-光滑下降估计，
$ f(x_t+gamma_t d_t) <= f(x_t)-gamma_t a_t + frac(L gamma_t^2,2) norm(d_t)^2 . $
若步长未截断，二次项恰抵消一半线性下降；若截断为 $1$，则由 $L norm(d_t)^2 <= a_t$ 得同样结论。凸性保证迭代仍在 $X$ 中。当 $X$ 紧凸且 $f$ 连续时，逐次在线段上取极小值可构造精确线搜索轨迹，短步长轨迹则由闭式公式确定。
]

#theorem[各向同性二次情形][
设 $X subset.eq E$ 凸，$mu>0$，$q in E$，$c_0 in bb(R)$。对
$ f(z) = frac(mu,2) norm(z-q)^2 + c_0 $
及其梯度 $g(z)=mu(z-q)$，精确线搜索轨迹与 $mu$ 短步长轨迹完全重合。取 $mu=2$、$c_0=0$ 即得平方距离函数的情形。
]

#proof[
在线段 $x+eta(v-x)$ 上，$f$ 是开口向上的二次多项式。记 $b = chevron.l x-q, x-v chevron.r$，极小点由一阶条件给出
$ eta = frac(b, norm(x-v)^2) . $
因 $v$ 是线性最小化预言，$b$ 非负，故截断后仍与短步长公式一致。另一方面，$g(x)=mu(x-q)$ 使短步长公式中的比值恰为同一个数，于是两条轨迹逐步相同。
]

在实内积空间中记闭球为
$ overline(B)(c,r) = lr(\{ z | norm(z-c) <= r \}) . $

#definition[支撑球凸性][
对 $alpha,beta>0$，闭凸集 $X$ 称为 $alpha$-强凸，若每个边界点 $x$ 及外法锥中的每个单位向量 $n$ 都满足
$ X subset.eq overline(B)(x-alpha n, alpha) . $
若存在非空球族 $C$ 使
$ X = inter.big_(c in C) overline(B)(c,alpha) , $
则称 $X$ 为 $alpha$-球交；若改有
$ overline(B)(x-beta n,beta) subset.eq X , $
则称 $X$ 为 $beta$-光滑凸集。
]

#theorem[球交刻画][
设 $E$ 为非平凡完备实内积空间。非空有界集 $X subset.eq E$ 是 $alpha$-强凸的，当且仅当它是 $alpha$-球交。每个正半径闭球 $overline(B)(c,R)$ 都是 $R$-强凸且为 $R$-球交；其球面上的外单位法向恰为
$ n = frac(x-c,R) , $
且该球的直径为 $2R$。直径结论在任意非平凡实赋范空间中同样成立。
]

#proof[
对单位向量 $n$，直接展开可得
$ norm(y-(x-alpha n))^2-alpha^2 = norm(y-x)^2+2 alpha chevron.l n, y-x chevron.r . $
因此球包含条件等价于一个线性支撑不等式。强凸性说明每个边界支撑法向对应的球包含 $X$；对闭有界凸集，借助投影与支撑超平面分离，任意外点必被某个这样的球排除，故 $X$ 等于这些球的交。反向由球族在切点处的半径方向给出所需法向。闭球情形可直接代入上述恒等式，球面单位法向与半径同向且长度为 $1$，遂得所宣称的公式；直径则由对径点与三角不等式得到。
]

#example[圆盘与正方形][
在 $bb(R)^2$ 中，闭单位正方形 $[-1,1]^2$ 闭、凸、紧且非空，但其平边与相邻角点使外支撑球无法在角点包含整个正方形，故它不是任何 $alpha$ 下的 $alpha$-强凸集；角点处倾斜的外单位法向又使内支撑球伸出正方形，故它也不是任何 $beta$ 下的 $beta$-光滑凸集。相对照，闭单位圆盘是 $1$-强凸集和 $1$-球交，直径为 $2$。
]
