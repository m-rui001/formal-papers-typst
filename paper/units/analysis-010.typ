== 正线性算子、Durrmeyer 型算子与卷积网络的逼近

设 $I subset.eq bb(R)$ 为区间，$n in bb(N)$。记 $b_(n,k)(x) = binom(n,k) x^k (1-x)^(n-k)$ 为 Bernstein 基，$s_(n,k)(x) = ((n x)^k)/(k!) e^(-n x)$ 为 Szász–Mirakjan 基。把 Bernstein 多项式的节点取值换成相邻小区间上的积分平均，得到 Bernstein–Kantorovich 算子
$ K_n f (x) = sum_(k=0)^n (n+1) integral_(k/(n+1))^((k+1)/(n+1)) f(t) dif t b_(n,k)(x), $
它只依赖 $f$ 在 $[0,1]$ 上的取值，次数不超过 $n$，保持常数、正性与 $L^1([0,1])$ 积分，且在 $C([0,1])$ 上是范数不超过 $1$ 的正线性算子。由 Bernstein 基与 Szász–Mirakjan 基构造积分核
$ K_n^D (x,y) = (n+1) sum_(k=0)^n b_(n,k)(x) b_(n,k)(y), quad K_n^S (x,y) = n sum_(k=0)^infinity s_(n,k)(x) s_(n,k)(y) = n e^(-n(x+y)) I_0 (2 n sqrt(x y)), $
其中 $I_0$ 为零阶修正 Bessel 函数；两核非负、连续，并对第二变量满足 Markov 归一化。相应的积分算子 $M_n f = integral_0^1 f(y) K_n^D (x,y) dif y$ 与 $S_n f = integral_0^infinity f(y) K_n^S (x,y) dif y$ 分别称为 Bernstein–Durrmeyer 算子与 Szász–Mirakjan–Durrmeyer 算子。对正线性算子 $L$，记其 $s$ 阶中心矩为 $mu_(L,s)(x) = L((t-x)^s)(x)$。

记 $cal(P)_s (I)$ 为 $I$ 上连续且满足 $abs(f(t)) <= M (1 + abs(t)^s)$ 的函数构成的代数，紧集上它与 $C(I)$ 重合；$W_alpha$ 为 $[0,infinity)$ 上局部可积且 $abs(f(t)) <= C e^(alpha t)$ 的函数空间。若 $0 < n$、$alpha < n$、$f in W_alpha$，则 $S_n f$ 连续且属于 $W_(alpha n/(n-alpha))$；其依据是核的精确 Laplace 型变换
$ integral_0^infinity e^(alpha y) K_n^S (x,y) dif y = n/(n-alpha) e^(alpha n x/(n-alpha)), $
而阈值 $alpha < n$ 不可改进。若正线性算子列 $(L_n)$ 满足指数型条件，其方差由光滑函数 $phi$ 控制，则 $s$ 阶中心矩有有限倒数幂展开 $mu_(L_n,s)(x) = sum_(j=floor((s+1)/2))^s g_(s,j)(x) n^(-j)$，系数 $g_(s,j)$ 光滑并由 $phi$ 递推决定，最高阶系数有显式表达；经典 Bernstein 算子列即为 $phi(x) = x(1-x)$ 的指数型算子列。

#lemma[单点 Peano–Taylor 定理][
设 $I subset.eq bb(R)$ 为凸集，$x in I$，$s >= 1$，且 $f$ 在 $x$ 处沿 $I$ 有 $s$ 阶经典累次导数。则
$ f(t) - sum_(k=0)^s f^((k))(x)/k! (t-x)^k = o((t-x)^s), quad t -> x, t in I. $
]

这里的高阶导数只要求在一点存在，不要求邻域上连续；在此弱假设下，累次导数对加法、数乘与乘积封闭，并满足 Leibniz 公式。函数 $f(t) = t^4 op("sin")(1/t)$ 在 $0$ 处有等于 $0$ 的二阶导数，却不属于 $C^2$，说明该条件严格弱于连续可微性。

#theorem[Bernstein–Kantorovich 算子的矩与渐近][
对 $n >= 1$ 与 $x in [0,1]$，
$ K_n (t-x)(x) = (1-2x)/(2(n+1)), quad 1/(12 (n+1)^2) <= K_n ((t-x)^2)(x) <= 1/(3(n+1)), quad (n+1) K_n ((t-x)^4)(x) <= 24 K_n ((t-x)^2)(x). $
因此 $K_n f$ 在 $[0,1]$ 上一致收敛于 $f$，并有连续模估计 $abs(K_n f(x) - f(x)) <= 2 omega(f, 1/(sqrt(3) sqrt(n+1)))$；若 $f in C^2([0,1])$，则成立二阶 Voronovskaya 型渐近，并带有由二阶导数的连续模给出的定量误差估计。
]

与经典 Bernstein 算子不同，端点处方差不消失：$K_n (t^2)(0) = 1/(3 (n+1)^2)$，且 $n K_n (t)(0) -> 1/2$。

#theorem[Derriennic 谱定理][
设 $L_k$ 为 $[0,1]$ 上按 Rodrigues 公式归一化的移位 Legendre 多项式，$lambda_(n,k) = product_(i=0)^(k-1) (n-i)/(n+k+1-i)$。则 $M_n L_k = lambda_(n,k) L_k$，核有 Mercer 展开 $K_n^D (x,y) = sum_(k=0)^n lambda_(n,k) L_k (x) L_k (y)$，且对 $f in L^1([0,1])$ 有
$ (M_n f)(x) = sum_(k=0)^n lambda_(n,k) lr(chevron.l L_k, f chevron.r) L_k (x). $
特别地，任意两个 Bernstein–Durrmeyer 算子可交换。
]

在 $L^1([0,1])$ 上 $M_n$ 是范数恰为 $1$ 的正收缩算子，并保持质量。

#theorem[Sikkema 逐点渐近展开][
设 $I$ 为凸集，$x in I$，$q$ 为偶数，正线性算子列 $(L_n)$ 的 $s <= q+2$ 阶中心矩满足 $mu_(L_n,s)(x) = O(n^(-floor((s+1)/2)))$。若 $f$ 在 $overline(I)$ 上有 $q+2$ 阶多项式增长，并在 $x$ 处有 $q+2$ 阶累次导数，则
$ L_n f (x) = sum_(k=0)^q f^((k))(x)/k! mu_(L_n,k)(x) + O(n^(-(q/2+1))). $
]

余项的小 $o$ 形式、任意多项式增长的情形以及在经典 Bernstein 算子上的具体化均由同一 Taylor 余项的两尺度控制得到。

转向非多项式型的逼近器。设滤波器 $w$ 的长度为 $s+1$，输入 $v in bb(R)^D$。零填充的扩张卷积由 $(w * v)_j = sum_ell w_(j-ell) v_ell$ 给出，越界项取零，输出长度为 $D+s$；它对 $v$ 是线性的，等于乘以一个 $(D+s) times D$ 的 Toeplitz 矩阵，并在向量与一元多项式的对应 $v mapsto sum_ell v_ell X^ell$ 下化为多项式乘法。深度为 $L$ 的扩张卷积网络逐层作用扩张卷积与 $op("max")(0,t)$，最后作线性读出，其参数总数与神经元总数分别为 $n_(L,s) = (s+1) L + (d + L s) + sum_(k=0)^(L-1) (d + (k+1) s)$ 与 $d_(L,s) = 1 + d + sum_(k=0)^(L-1) (d + (k+1) s)$。

#theorem[扩张卷积网络的万能逼近][
设 $d >= 1$，$2 <= s <= d$，$K subset.eq bb(R)^d$ 为紧集。对 $K$ 上连续的 $f$ 与 $epsilon > 0$，存在 $L_0$，使对每个 $L >= L_0$ 都有深度为 $L$、滤波器阶为 $s$ 的扩张卷积网络 $h$ 满足 $op("sup")_(x in K) abs(f(x) - h(x)) < epsilon$。
]

证明先把有限个 ReLU 脊函数之和在紧集上精确实现，再利用多项式的实因子分解。所得假设空间对深度单调并包含所有常数函数，其伪维数满足 $op("Pdim")(cal(H)_(L,s)) <= floor(40 L n_(L,s) op("ln") d_(L,s))$；$L^2$ 逼近与逐次一致收敛的变体同样成立，而 $s=0$ 时扩张卷积退化为逐坐标数乘，万能逼近失效。

#theorem[内蕴 Jackson 逼近定理][
对 $1 <= r$，存在只依赖 $r$ 的常数 $C$，使 $[-1,1]$ 上每个 $r$ 次连续可微函数 $g$ 与每个 $m >= 1$，有次数不超过 $m$ 的多项式 $p$ 满足 $norm(g-p)_infinity <= C m^(-r) norm(g^((r)))_infinity$。经张量化，对非退化闭盒 $B = product_j [a_j, b_j]$，存在只依赖 $d, a, b, r$ 的常数 $C$，使每个在 $B$ 上 $r$ 次连续可微的 $f$ 与每个 $n >= d r$，有总次数不超过 $n$ 的多元多项式 $p$ 满足
$ norm(f-p)_(infinity, B) <= C n^(-r) sum_j norm(partial_j^r f)_(infinity, B). $
]
