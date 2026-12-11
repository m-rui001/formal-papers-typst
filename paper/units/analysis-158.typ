== 序列空间、局部域上的调和分析与超群谱合成

设 $bb(K)$ 为 $bb(R)$ 或 $bb(C)$。对可数指标集，计数测度下的 $L^p$ 空间与序列空间 $ell^p$ 之间有典范的 $bb(K)$-线性等距同构，两侧互为按坐标取值。记 $P_N$ 为 $ell^p(bb(N)_+)$ 上保留前 $N$ 个坐标的截断算子，它的范数不超过 $1$，值域有限维，因而是紧算子。

#theorem[尾部小性判别][
设 $E$ 为赋范空间，$T : E -> ell^p(bb(N)_+)$ 有界线性，其中 $1 <= p < infinity$。则 $T$ 紧当且仅当 $norm(T - P_N T) -> 0$。
]
#proof[有限秩算子一致收敛的极限仍紧；反之，紧算子的像集相对紧，其坐标尾部在该像集上一致小。恒等算子不紧，说明判别非空。]

设 $G$ 为局部紧阿贝尔群，$hat(G)$ 为其 Pontryagin 对偶。称 $G$ 上的 Haar 测度 $mu_G$ 与 $hat(G)$ 上的测度 $nu$ 这一对具有 Plancherel 性质，如果存在等距同构 $cal(F) : L^2(G, mu_G) -> L^2(hat(G), nu)$，在紧支连续函数上由 Fourier 变换给出，并与逆变换 $phi mapsto (x mapsto integral chi, phi(chi) chi(x) dif nu(chi))$ 互逆。

#definition[局部紧超群][
设 $X$ 为局部紧 Hausdorff 空间。超群由对合 $x mapsto overline(x)$、单位元 $e$ 与一族概率测度 $delta_x ast delta_y$ 组成：卷积关于 $(x, y)$ 连续且结合，$delta_e$ 为单位元，卷积在对合下对称，且 $e in op("supp")(delta_x ast delta_y)$ 蕴含 $x = overline(y)$。卷积本身对称时称为交换超群。
]

平移算子 $tau_y h (x) = integral h(t) dif (delta_x ast delta_y)(t)$ 是 $C(X, bb(C))$ 上的连续线性算子（取紧开拓扑），关于 $(y, h)$ 联合连续；$tau_e$ 为恒等算子，交换超群上的平移算子两两交换。局部紧阿贝尔群是其特例，卷积为点测度 $delta_(x+y)$。

簇是 $C(X, bb(C))$ 中对所有平移不变的闭线性子空间；由 $h$ 生成的簇是所有含 $h$ 的簇的交，若它有限维，则恰由 $h$ 的全部平移张成。非零连续函数 $m$ 称为指数函数，如果 $integral m dif (delta_x ast delta_y) = m(x) m(y)$；由此可定义 $m$-正弦函数、指数多项式（生成的簇有限维）、指数单项式与矩序列。

#theorem[超群上的谱合成][
设 $X$ 为交换局部紧超群。则每个非零有限维簇都含有指数函数，且其每个元素都是簇中指数单项式的有限线性组合。若 $X$ 是由实多项式序列给出的多项式超群，则每个簇都可合成，即其中指数单项式的线性张成在簇中稠密。
]

多项式超群由次数为 $n$、$P_0 = 1$ 且在归一点取值为 $1$ 的多项式序列给出，其线性化系数决定 $bb(N)$ 上的卷积 $delta_m ast delta_n = sum_k c_(m n k) delta_k$，求和取遍 $abs(m - n) <= k <= m + n$。此时指数函数恰为 $n mapsto P_n(z)$，簇中的 $m$-正弦子空间至多一维，$P_n$ 在 $z$ 处的各阶导数给出任意阶的矩序列；第一类 Chebyshev 多项式是具体例子。在 Sturm–Liouville 超群上，指数函数的偶延拓满足 $w'' + (A'/A) w' = lambda w$，$m$-正弦函数满足 $w'' + (A'/A) w' - lambda w = 0$ 且在原点处导数为零，$m$-正弦子空间仍至多一维；取 $A equiv 1$ 得余弦超群。

设 $K$ 为非阿基米德局部域，$cal(O)_K$ 为其整数环，$q$ 为剩余域基数，$omega$ 为素元。加法特征 $chi$ 称为秩零的，如果在 $cal(O)_K$ 上恒为 $1$，而在某个 $abs(x_0)_K = q$ 处不为 $1$。这样的特征自动局部常值、连续、处处非零、取值于单位圆，满足 $chi(-x) = overline(chi(x))$，导子为零；每个局部域都存在秩零特征。

在 $K^n$ 上取超度量范数 $norm(x)_K = max_i abs(x_i)_K$ 与括号 $chevron.l x chevron.r_K = max(1, norm(x)_K)$。赋值球面 $S_K^n(k) = lr(\{x in K^n : norm(x)_K = q^(-k)\})$ 是两两不交的开集，铺满 $K^n without lr(\{0\})$。乘积 Haar 测度 $mu_(K^n)$ 由 $mu_(K^n)(cal(O)_K^n) = 1$ 唯一确定，且 $mu_(K^n)(S_K^n(k)) = (1 - q^(-n)) q^(-n k)$。

若 $L slash K$ 是 $n$ 次非分歧扩张，则它在代数闭包内唯一，且是 $X^(q^n) - X$ 的分裂域。剩余域的基可提升为 $cal(O)_L$ 的 $cal(O)_K$-基 $B$，给出坐标同构 $cal(U)_B : K^n -> L$，满足 $abs(cal(U)_B(x))_L = norm(x)_K^n$；它把整数格、格箱、球面分别映为 $cal(O)_L$、赋值球与赋值球面，并推送 Haar 测度。

#theorem[局部域上的 Fourier–Plancherel 同构][
设 $chi$ 为秩零加法特征，Fourier 变换由配对 $chevron.l x, y chevron.r = sum_i x_i y_i$ 定义。则它延拓为酉算子 $cal(F)_chi : L^2(K^n) -> L^2(K^n)$，在 Schwartz–Bruhat 函数上与逐点定义一致，并与 $L^1$ 意义下的变换相容；同时 $cal(F)_chi$ 把 $L^1(K^n)$ 压缩地映入 $C_0(K^n)$，而当 $u in L^2$ 且 $cal(F)_chi u in L^1$ 时有 $u = cal(F)_chi^(-1)(cal(F)_chi u)$ 几乎处处。
]
#proof[Schwartz–Bruhat 函数在 $L^2$ 中稠密，其上的反演与 Parseval 恒等式由 $cal(O)_K^n$ 的自对偶性及格箱的显式变换得到，故可等距延拓。$L^1$ 的压缩性与消失性来自被积函数的连续性与 $chi$ 的局部常值性。]

#theorem[非阿基米德反演的 Jacobi 公式][
在局部域 $L$ 上，对非负可测函数 $f$ 有 $integral_L f(y^(-1)) dif mu_L(y) = integral_L abs(z)_L^(-2) f(z) dif mu_L(z)$，对 Bochner 积分亦然。借助非分歧坐标定义 $cal(J)_B(x) = cal(U)_B^(-1)(cal(U)_B(x)^(-1))$，则 $cal(J)_B$ 是对合，满足 $norm(cal(J)_B(x))_K = norm(x)_K^(-1)$ 与
$ norm(cal(J)_B(x) - cal(J)_B(y))_K = norm(x - y)_K / (norm(x)_K norm(y)_K), $
并以 $norm(z)_K^(-2n)$ 为权变换 $mu_(K^n)$。
]
#proof[先在单位群上比较加法与乘法 Haar 测度，再按赋值球面分层求和；坐标情形由 $cal(U)_B$ 的测度推送与一维公式得到。]

最后设 $(X, d, mu)$ 为伪度量测度空间，$alpha in bb(R)$。中心分数次极大函数为
$ M_(mu, alpha) f(x) = sup_(r > 0) r^alpha mu(B(x, r))^(-1) integral_(B(x, r)) norm(f(y)) dif mu(y), $
非中心版本对所有含 $x$ 的球取上确界。二者单调、次可加、零次齐次；中心版本被非中心版本控制，在倍测度空间上反向控制，在有限维实赋范空间上被 Riesz 位势控制，可测性由下半连续性或可数半径约化得到。

#theorem[分数次极大算子的弱型与强型估计][
设 $E$ 为 $n$ 维实赋范空间，$mu$ 为加法 Haar 测度，$0 <= alpha < n$，$1 <= p$，$1/q = 1/p - alpha/n$。则存在只依赖 $mu$、$alpha$、$p$ 的常数 $C$，使
$ mu(lr(\{x in E : M_(mu, alpha) f(x) > lambda\})) <= C (norm(f)_(L^p) / lambda)^q, $
其中包含 $p = 1$ 的端点；若 $p > 1$，则非中心算子满足 $norm(M^u_(mu, alpha) f)_(L^q) <= C norm(f)_(L^p)$。此外 Riesz 位势满足弱型 $(1, n/(n-alpha))$ 端点估计。
]
#proof[由覆盖论证得到 $p = 1$ 的端点，再用 Hardy–Littlewood 极大算子的强型估计与分层方法推出一般情形；Riesz 位势的端点由 Hedberg 型不等式化归。]
