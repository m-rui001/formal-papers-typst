== 投影相干界、格点 Poisson 求和与径向 Laguerre–Gaussian 函数

设 $E$ 为 $d$ 维实内积空间，$(u_i)_(i in I)$ 为有限单位向量族，记 $m = |I|$。称
$ c = op("max")_(i != j) abs(lr(chevron.l u_i, u_j chevron.r)) $
为该族的相干度，对角项不参与。下面的估计只依赖维数与相干度，而不依赖向量的具体分布。

#theorem[投影 Welch 界][
设 $E$ 为 $d$ 维实内积空间，$(u_i)_(i in I)$ 为有限单位向量族，$m=|I|$。则
$ m^2 <= d sum_(i,j) lr(chevron.l u_i, u_j chevron.r)^2. $
若对 $i != j$ 有 $abs(lr(chevron.l u_i, u_j chevron.r)) <= c$，其中 $c >= 0$ 且 $d c^2 < 1$，则
$ m <= frac(d(1-c^2), 1-d c^2), $
特别地，$m$ 不超过右端的整数下取整。
]

#proof[
考察 Gram 矩阵 $G = (lr(chevron.l u_i, u_j chevron.r))_(i,j)$。它是半正定的，迹为 $m$，秩不超过 $d$，而 Frobenius 范数的平方正是右端的双重和。对 $G$ 的非零特征值应用柯西—施瓦茨不等式，即得第一式。将非对角项的平方和按相干度估计并化简，便得到第二式；最后利用 $m$ 为整数取下取整。
]

等号可由标准正交基（$c=0$）以及平面上两两内积绝对值为 $1/2$ 的三个单位向量实现。当 $d c^2 = 1$ 时分母趋于零，界发散；而在 $c=1$ 时，重复同一单位向量即可得到任意大的有限族，说明条件 $d c^2<1$ 不可省略。

为处理相对于固定方向的相干性，设 $u$ 为单位向量，对满足 $abs(lr(chevron.l v,u chevron.r))<1$ 的 $v$，定义其到 $u^perp$ 的归一化正交投影
$ Q_u v = frac(v - lr(chevron.l v,u chevron.r)u, sqrt(1-lr(chevron.l v,u chevron.r)^2)). $
当 $v$ 为单位向量时，$Q_u v$ 仍在 $u^perp$ 中且具有单位长度。

#theorem[相对投影相干界][
设 $dim E = d >= 2$，$u$ 为单位向量，$(v_i)_(i in I)$ 为有限单位向量族，记 $m=|I|$。若对 $i != j$ 有 $abs(lr(chevron.l v_i,v_j chevron.r)) <= c$，且 $abs(lr(chevron.l v_i,u chevron.r)) <= c_0 < 1$，令
$ c_1 = frac(c+c_0^2, 1-c_0^2). $
当 $(d-1)c_1^2 < 1$ 时，
$ m <= frac((d-1)(1-c_1^2), 1-(d-1)c_1^2), $
并且 $m$ 不超过右端的整数下取整。
]

#proof[
写 $a_i = lr(chevron.l v_i,u chevron.r)$。直接展开内积可得
$ lr(chevron.l Q_u v_1, Q_u v_2 chevron.r) = frac(lr(chevron.l v_1,v_2 chevron.r)-a_1 a_2, sqrt(1-a_1^2) sqrt(1-a_2^2)). $
由分子与分母的假设估计，立即得到两个投影的内积绝对值不超过 $c_1$。这些投影位于 $d-1$ 维空间 $u^perp$ 中且均为单位向量，应用投影 Welch 界即可。三维空间中北极向量与构成正四面体另外三个顶点的向量在 $c=c_0=1/3$ 时给出等号例。
]

下面转向格点上的线性规划界。设 $L$ 是 $E$ 中的满秩格，$op("covol")(L)$ 为其余体积，$L^*$ 为对偶格；对实值 Schwartz 函数 $h$，记 $cal(F) h$ 为其 Fourier 变换。

#theorem[格点 Poisson 求和][
对任意实值 Schwartz 函数 $h$，级数绝对收敛，且
$ sum_(ell in L) h(ell) = frac(1, op("covol")(L)) sum_(gamma in L^*) upright("Re") cal(F) h(gamma). $
]

#proof[
先把实值 Schwartz 函数视为复值 Schwartz 函数并应用通常的格点 Poisson 求和公式。由于函数在格与对偶格上均可绝对求和，取实部即可得到所写公式。
]

#corollary[Cohn–Elkies 格界与堆积密度][
设满秩格 $L$ 的每个非零向量长度至少为 $r$，实值 Schwartz 函数 $h$ 满足 $h(0)>0$、$0 <= upright("Re") cal(F) h(y)$ 对所有 $y$ 成立、$upright("Re") cal(F) h(0)>0$，且当 $norm(x)>=r$ 时 $h(x)<=0$。则
$ op("covol")(L)^(-1) <= frac(h(0), upright("Re") cal(F) h(0)). $
在 $n$ 维欧氏空间取 $r=1$ 时，若 $V_n = π^(n/2)/Gamma(n/2+1)$ 是单位球体积，则格堆积密度不超过
$ frac(V_n, 2^n) frac(h(0), upright("Re") cal(F) h(0)). $
事实上，$n$ 维格堆积密度等于 $V_n/2^n$ 乘以所有满秩格 $L$ 的 $op("covol")(L)^(-1)$ 的上确界。
]

#proof[
应用格点 Poisson 求和，利用 Fourier 变换实部非负可舍去所有非零对偶向量，得到 $op("covol")(L)^(-1) upright("Re") cal(F) h(0) <= sum_(ell in L) h(ell)$。而零项为 $h(0)$，非零格向量处的函数值均非正，故格子和不超过 $h(0)$，移项即得余体积之逆的界。最小非零长度为 $1$ 时，半径为 $1/2$ 的球两两不交，结合密度的余体积表达式便给出堆积密度上界。
]

这一界并非空泛：在任意维数 $n>=1$ 中，函数
$ h_n(x) = e^n e^(-2n norm(x)^2)-e^(-n norm(x)^2) $
满足上述全部假设，从而给出显式的有限上界。

最后讨论达到 Fourier 特征函数情形的径向 Laguerre–Gaussian 函数。固定 $n>=1$，令 $alpha = n/2-1$，并记 $L_k^alpha$ 为广义 Laguerre 多项式。

#definition[径向 Laguerre–Gaussian 函数][
设 $M>=0$，$c_k in bb(R)$，定义多项式
$ p(X) = sum_(k=0)^M c_k L_k^alpha(X). $
相应的径向多项式—高斯函数为
$ Phi_(n,p)(x) = p(2π norm(x)^2) e^(-π norm(x)^2), quad x in bb(R)^n. $
每个 $Phi_(n,p)$ 都是径向 Schwartz 函数。
]

#theorem[Fourier 特征函数][
对每个 $n>=1$ 与 $k>=0$，
$ cal(F) f_(n,k) = (-1)^k f_(n,k), quad f_(n,k)(x) = L_k^alpha(2π norm(x)^2)e^(-π norm(x)^2). $
因此若 $p(X)=sum c_k L_k^alpha(X)$，则 $cal(F) Phi_(n,p) = Phi_(n,p^*)$，其中 $p^*(X)=sum (-1)^k c_k L_k^alpha(X)$。
]

#proof[
将各阶 $f_(n,k)$ 乘以 $t^k$ 求和。广义 Laguerre 多项式的生成函数把这个级数化为一个径向高斯函数，其二次型系数随 $t$ 作分式线性变化。对高斯函数使用 Fourier 变换公式后，所得级数恰好是原生成函数将 $t$ 换为 $-t$ 的结果；比较 $t^k$ 的系数即得 $(-1)^k$ 特征值。线性组合情形由系数取符号立即得到。作为特例，$k=0$ 的高斯函数 $e^(-π norm(x)^2)$ 被 Fourier 变换固定，而 $k=1$ 时 $(n/2-2π norm(x)^2)e^(-π norm(x)^2)$ 的特征值为 $-1$。
]
