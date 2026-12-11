== Banach 空间的泛性与局部分岔理论

设 $Lambda$ 为参数空间，$E$ 与 $Y$ 为赋范空间，$F : Lambda times E -> Y$ 为连续映射。方程 $F(mu, x) = 0$ 的解集随参数变化是分岔理论的研究对象；为区分平凡解与非平凡解，先固定一条参考解曲线。

#definition[解分支与分岔点][设 $gamma : Lambda -> E$ 满足 $F(mu, gamma(mu)) = 0$ 对一切 $mu$ 成立，称 $gamma$ 为 $F$ 的一条解分支；当 $gamma = 0$ 时称为平凡分支。参数值 $mu_0$ 称为沿 $gamma$ 的分岔点，如果 $F(mu_0, gamma(mu_0)) = 0$，且 $(mu_0, gamma(mu_0))$ 属于集合
$ lr(\{ (mu, x) | F(mu, x) = 0 and x != gamma(mu) \}) $
的闭包。]

隐函数定理给出分岔的基本障碍：若 $F$ 在 $(mu_0, gamma(mu_0))$ 处严格 Fréchet 可微且导数为线性同构，则 $mu_0$ 不是分岔点。故导数为 Fredholm 指标零算子时，核非零是分岔的必要条件；Krasnosel'skii 条件给出紧算子情形的谱必要条件。

对标量未知量，Hadamard 差商把平凡因子分离出来。设 $f : bb(R) times bb(R) -> G$ 取值于完备赋范空间 $G$，令
$ B(mu, u) = integral_0^1 partial_y f(mu, t u) dif t. $

#lemma[Hadamard 差商分解][设 $f(mu, 0) = 0$，且 $f$ 在含线段 ${mu} times (0, u)$ 的开集上为 $C^k$。则 $B$ 为 $C^k$，并且
$ f(mu, u) = u B(mu, u), quad f(mu, u) = 0 arrow.l.r.double u = 0 or B(mu, u) = 0. $]

#proof[沿射线 $y = t u$（$0 <= t <= 1$）积分微积分基本定理即得分解；$B$ 的 $C^k$ 正则性由含参数积分的求导法则得到。]

这一分解给出标量正规形：除去平凡因子后，$B(mu, u) = 0$ 在 $partial_u B(mu_0, 0) != 0$ 时由隐函数定理给出 $C^k$ 的鞍结分支，稳定性随 $u$ 的符号交换；在 $partial_mu B(mu_0, 0) != 0$ 时给出跨临界分支；若 $f$ 关于 $u$ 为奇函数，则 $B$ 为偶函数，二次项消失，得到具有一分为三重数结构的叉式分支。

一般情形由 Lyapunov–Schmidt 约化化为核空间上的有限维问题。

#theorem[Lyapunov–Schmidt 约化][设 $F$ 在开集 $Omega$ 上为 $C^n$（$n >= 1$），$F(mu_0, x_0) = 0$，记 $L_0 = D_x F(mu_0, x_0)$，并取拓扑直和分解 $E = op("ker") L_0 plus.o E_1$ 与 $Y = Y_0 plus.o op("ran") L_0$。则存在开邻域 $U$、$V$ 以及 $C^n$ 映射 $psi : Lambda times op("ker") L_0 -> E_1$ 与 $Phi : Lambda times op("ker") L_0 -> Y_0$，使得对 $(mu, u) in U$、$w in V$ 有
$ F(mu, x_0 + u + w) = 0 arrow.l.r.double w = psi(mu, u) and Phi(mu, u) = 0. $]

#proof[把 $x = x_0 + u + w$ 代入方程并投影到 $op("ran") L_0$，所得值域方程在原点处对 $w$ 的导数是 $L_0$ 在 $E_1$ 上的限制，为线性同构，故由隐函数定理唯一解出 $w = psi(mu, u)$；代回后投影到 $Y_0$ 即得约化映射 $Phi$。]

当 $L_0$ 为 Fredholm 算子时这种分解总存在，指标为核与 $Y_0$ 的维数之差。沿平凡分支有 $D psi(mu_0, 0) = 0$，且 $F$ 与 $Phi$ 在 $(mu_0, 0)$ 处的分岔性等价。

#theorem[Crandall–Rabinowitz 简单特征值定理][设 $E$、$Y$ 为实 Banach 空间，$F in C^(k+1)(U, Y)$（$k >= 1$），$F(mu, 0) = 0$ 在 $mu_0$ 附近成立。若 $L_0 = D_x F(mu_0, 0)$ 的核为 $bb(R) v_0$（$v_0 != 0$），值域闭且余维数为 $1$，又 $L_1 v_0 = partial_mu D_x F(mu_0, 0) v_0$ 不属于 $op("ran") L_0$，则对 $bb(R) v_0$ 的任一闭补空间 $Z$，存在 $C^k$ 曲线 $mu = mu(s)$ 与 $x(s) = s v_0 + s z(s)$，其中 $z(s) in Z$，使得 $mu(0) = mu_0$、$z(0) = 0$ 且 $F(mu(s), x(s)) = 0$；$s = 0$ 附近的非平凡解均由该分支给出，特别地 $mu_0$ 是分岔点。]

#proof[由 Hahn–Banach 定理取 $ell_0 in Y^*$ 使 $op("ker") ell_0 = op("ran") L_0$ 且 $ell_0(L_1 v_0) = 1$，作秩一 Lyapunov–Schmidt 分解，得到标量约化函数 $f(mu, s) = ell_0 (F(mu, s v_0 + psi(mu, s v_0)))$。此时 $L_0$ 为指标零的 Fredholm 算子，且 $partial_mu partial_s f(mu_0, 0) = 1$；对 $f$ 作 Hadamard 差商分解并用隐函数定理即得参数曲线，再由 $psi$ 的差商恢复 $z$。]

分支的一阶与二阶射影可显式写出：
$ mu'(0) = - frac(ell_0 (D^2_(x,x) F(mu_0, 0)(v_0, v_0)), 2 ell_0 (L_1 v_0)). $
当 $D^2_(x,x) F(mu_0, 0)(v_0, v_0)$ 不属于 $op("ran") L_0$ 时有 $mu'(0) != 0$，分支可局部反转为参数的函数；当它属于值域时，存在唯一的二次修正 $w_2 in Z$ 满足 $L_0 w_2 + D^2_(x,x) F(mu_0, 0)(v_0, v_0) = 0$，此时 $x''(0) = w_2$，而 $mu''(0)$ 给出叉式分支的曲率。若 $F$ 关于 $x$ 为奇函数，则二次修正消失，$mu$ 与 $z$ 为偶函数，$x$ 为奇函数。若 $F$ 在 $(mu_0, 0)$ 处实解析，则 $psi$、$Phi$、约化函数以及上述各条曲线均为实解析的。

余维数二的情形以尖点正规形 $f_(h,r)(w) = h + r w - w^3$ 为代表，它是势 $V_(h,r)(w) = w^4/4 - r w^2/2 - h w$ 的平衡方程，平衡态由判别式 $Delta(h, r) = 4 r^3 - 27 h^2$ 分类：$Delta < 0$ 时有唯一实平衡点，且为势的严格全局极小；$Delta > 0$ 时有三个实平衡点 $w_1 < w_2 < w_3$，稳定性交替，势在 $w_1$、$w_3$ 处取局部极小；$Delta = 0$ 且 $r > 0$ 时出现一个二重平衡点与一个简单稳定平衡点；$Delta = 0$ 且 $r <= 0$ 时只有原点。一般三次方程经 Tschirnhaus 平移化为这一标准形；尖点奇点条件 $F = partial_x F = partial_x^2 F = 0$、$partial_x^3 F != 0$ 连同参数横截性保证局部折叠轨迹由一条 $C^2$ 曲线参数化。

与分岔理论相对的另一主题是 Banach 空间的泛性。

#theorem[Banach–Mazur 泛性定理][设 $bb(K)$ 为 $bb(R)$ 或 $bb(C)$。每个可分 Banach 空间 $E$ 都线性等距同构于 $ell^1(bb(N), bb(K))$ 对某个闭子空间的商；等价地，存在压缩的连续线性满射 $q : ell^1(bb(N), bb(K)) -> E$。每个可分赋范空间 $E$ 线性等距地嵌入 $C(I, bb(K))$，其中 $I$ 为闭单位区间；若 $E$ 完备，则其像为闭子空间。]

#proof[取 $E$ 的稠密序列，令 $q(a) = sum_n a_n x_n$，则 $q$ 压缩且连续，满射性由开映射定理得到。第二个结论先将 $E$ 等距嵌入 Cantor 集上的连续函数空间，再用仿射插值把 Cantor 集上的连续函数线性等距地延拓到闭单位区间。]

记 $cal(D)_0^bb(K)$ 为 $c_0(bb(N), bb(K))$ 的闭子空间的对偶所成的族。称赋范空间 $E$ 对该族可补泛，如果每个 $X in cal(D)_0^bb(K)$ 都能可补地嵌入 $E$，即存在连续线性嵌入 $J$ 与连续投影 $P$ 使 $P J = op("id")_X$。

#proposition[可补泛性的障碍与尖锐性][任何自反赋范空间都不是可补泛的，特别地 $ell^2(bb(N), bb(K))$ 与 $bb(K)$ 本身都不是。反之，对所有闭子空间 $X$ 取 $X^*$ 的 $ell^1$-直和，得到一个可补泛的 Banach 空间，但它不可分。]

可补嵌入对限制标量封闭，自反性沿可补子空间遗传。在可数离散指标集上，$c_0$-直和的对偶等距同构于 $ell^1$-直和，商空间的对偶等距同构于零化子，其单位球逐坐标弱\*列紧。

作为构造性工具，显式给出的 $12 times 12$ Paley 型 Hadamard 矩阵与 $2^m times 2^m$ Walsh–Hadamard 矩阵的 Kronecker 积是阶 $12 dot 2^m$ 的 Hadamard 矩阵，其元素属于 $lr(\{ plus.minus 1 \})$ 且任意两行、两列正交；Hoeffding 的指数矩界与并合界则给出有限符号选择的确定性存在。
