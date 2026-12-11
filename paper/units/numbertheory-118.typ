== Selberg–Delange 方法

设 $f$ 为算术函数，记 $L(f,s) = sum_(n>=1) f(n) n^(-s)$。Selberg–Delange 方法处理这样的情形：$L(f,s)$ 在 $s=1$ 附近可写成 $H(s)(s-1)^(-z)$，其中 $H$ 全纯且不为零。此时 $f$ 的部分和以 $x(log x)^(z-1)$ 为主项，系数由 $H(1)$ 与 Gamma 函数给出。

#definition[广义除数函数与余因子][
设 $R$ 为交换二项环。对 $z in R$ 及 $n = product_(p) p^(a_p) >= 1$，令
$ tau_z(n) = product_(p) binom(z + a_p - 1, a_p), quad tau_z(0) = 0. $
对 $R$ 值算术函数 $f$，阶为 $z$ 的余因子定义为 $g_z(f) = f * tau_(-z)$；它由条件 $f = g_z(f) * tau_z$ 唯一确定。
]

函数 $tau_z$ 是乘法函数，并满足卷积群律 $tau_z * tau_w = tau_(z+w)$。特别地，$tau_0$ 是卷积单位元，$tau_1$ 是恒等于 $1$ 的算术 zeta 函数，$tau_2$ 是除数个数函数，$tau_(-1)$ 是 Möbius 函数，而 $tau_k$ 是 $k$ 重 Piltz 除数函数；把 $z$ 对应到 $tau_z$ 是乘法群到 Dirichlet 单位群的同态。

#lemma[Selberg 对数恒等式][
对任意 $z in bb(C)$ 与 $n >= 1$，
$ tau_z(n) log n = z sum_(d m = n) tau_z(d) Lambda(m). $
]
#proof[将 $L(tau_z,s) = zeta(s)^z$ 的欧拉乘积取对数后求导，再比较 Dirichlet 级数的系数。]

在 $op("Re")(s) > 1$ 上，$L(tau_z,s)$ 绝对收敛，并且
$ L(tau_z, s) = product_(p) (1 - p^(-s))^(-z) = exp(z cal(L)_zeta(s)) = zeta(s)^z, $
其中
$ cal(L)_zeta(s) = sum_(n>=1) frac(Lambda(n), log n) n^(-s) = sum_(p) - log(1 - p^(-s)). $
当 $r > 0$ 时绝对收敛横坐标恰为 $1$。此外，对任意 $epsilon > 0$ 存在常数 $C$ 使 $abs(tau_z(n)) <= C n^epsilon$；实阶 $r >= 0$ 时 $tau_r(n)$ 非负且关于 $r$ 单调，并有 $abs(tau_z(n)) <= tau_(abs(z))(n)$。

余因子一侧的解析性质来自素幂可和性：若 $h(0)=0$、$h(1)=1$，$h$ 乘法且 $sum_(p) sum_(k>=1) norm(h(p^k)) < infinity$，则 $sum_(n) norm(h(n)) < infinity$。对乘法函数 $f$ 有 $g_z(f)(p) = f(p) - z$；若余因子满足上述条件，则 $L(g_z(f),s)$ 在 $op("Re")(s) >= 1$ 上绝对收敛并有欧拉乘积，而分解
$ L(f,s) = L(g_z(f),s) zeta(s)^z $
在 $op("Re")(s) > 1$ 上成立，余因子部分可越过直线 $op("Re")(s)=1$ 全纯延拓，并在各局部素幂级数不为零时处处不为零。

分析工具是 Hankel 积分
$ frac(1, Gamma(z)) = frac(1, 2 pi i) integral_(cal(H)) e^t t^(-z) dif t, $
其中 $cal(H)$ 绕负实轴一周；该积分与小圆半径无关，截断到 $t <= M$ 的余项为 $O(e^(-M/2))$，在 $abs(z) <= B$ 上一致。若 $H$ 在 $1$ 的闭圆盘邻域上全纯，则相应的移位 Hankel 积分按 $H$ 在 $1$ 处的 Taylor 系数展开，主项为 $H(1)(log x)^(z-1)/Gamma(z)$，余项为 $(log x)^(op("Re")(z)-N-1)$ 量级。另一工具是 Riesz 平均 $R_0(f;x) = sum_(n<=x) f(n)$、$R_(k+1)(f;x) = integral_0^x R_k(f;t) dif t$：对 $k >= 1$、$c > 1$、$x > 0$ 有精确公式
$ R_k(f;x) = frac(1, 2 pi) integral_(-infinity)^(infinity) frac(L(f, c + i t) x^(c+i t), (c + i t)^(k+1)) dif t. $
竖直积分可沿钥匙孔路径移位为绕 $s=1$ 的 Hankel 积分并给出显式余项；随后用单调 Tauberian 差分，把高阶平均的渐近式逐阶降回原函数。作为另一方向的补充，卷积传递定理指出：若 $L(g,sigma_0)$ 在某个 $sigma_0 < 1$ 处绝对收敛，则 $a$ 的对数型或自然型部分和渐近式以 $L(g,1)$ 为首项因子传递给 $g * a$。

#theorem[Selberg–Delange 转移定理][
设 $f$ 为有界非负实值算术函数，且在 $1 < op("Re")(s) < 5/2$ 上 $L(f,s) = H(s)(s-1)^(-beta)$，其中 $beta > 0$，$H$ 在 $1$ 的邻域内全纯。则
$ sum_(n<=x) f(n) = frac(H(1), Gamma(beta)) x (log x)^(beta-1) (1 + o(1)). $
]
#proof[取充分高阶的 Riesz 平均，应用 Riesz–Perron 公式与钥匙孔—Hankel 移位，代入 Hankel 奇点展开，再用单调差分逐阶还原。]

#corollary[除数幂的部分和][
对每个实数 $r > 0$，
$ lim_(x -> infinity) frac(sum_(n<=x) tau_r(n), x (log x)^(r-1)) = frac(1, Gamma(r)), $
且存在 $C > 0$ 使 $abs(sum_(n<=x) frac(tau_r(n), n) - frac((log x)^r, Gamma(r+1))) <= C (log x)^(r-1)$ 对一切 $x >= 2$ 成立；整数阶时另有定量余项 $O(x (log x)^(k-2))$。
]

设 $Q >= 1$，$B$ 为模 $Q$ 的既约剩余类组成的非空集合，$beta = abs(B)/phi(Q)$。记 $cal(P)(Q,B)$ 为所有素因子模 $Q$ 都落在 $B$ 中的正整数全体，$F_B(s) = sum_(n in cal(P)(Q,B)) n^(-s)$。在 $op("Re")(s)>1$ 上，$F_B(s)$ 等于遍历模 $Q$ 落入 $B$ 的素数 $p$ 的欧拉乘积 $product_(p) (1-p^(-s))^(-1)$；利用特征正交性可把 $F_B(s)$ 与 Dirichlet $L$ 函数分离，得到在 $op("Re")(s)>1/2$ 上全纯的修正因子 $A_B(s)$，从而余因子 $G_B(s) = F_B(s) zeta(s)^(-beta)$ 可越过 $op("Re")(s)=1$ 全纯延拓且不为零。

#theorem[素因子落在给定剩余类中的整数][
存在只依赖于 $Q$ 与 $B$ 的正数 $G_B(1) = lim_(sigma -> 1^+) G_B(sigma)$，使
$ \#{n <= x : n in cal(P)(Q,B)} = frac(G_B(1), Gamma(beta)) x (log x)^(beta-1) + O(x (log x)^(beta - 5/4)). $
]
#proof[将 Dirichlet $L$ 函数分解所得的全纯余因子代入转移定理。]

例如 $Q=4$、$B=\{1\}$ 时，个数为 $frac(G_(4,\{1\})(1), sqrt(pi)) x (log x)^(-1/2) + O(x (log x)^(-3/2))$。

#theorem[一致 Sathe–Selberg 渐近][
对任意 $C > 0$，当 $y -> infinity$ 时，一致地对 $1 <= k <= C log log log y$ 有
$ \#{1 <= m <= y : omega(m) = k} = (1+o(1)) frac(y, log y) frac((log log y)^(k-1), (k-1)!). $
]

其证明基于 Mertens 型估计 $sum_(p<=x) 1/p = log log x + O(1)$、$sum_(p<=N) 1/p^2 <= 2$、$sum_(p<=x) 1/(p-1) <= log log x + O(1)$ 以及 $theta(x) tilde.eq x$、$pi(x) tilde.eq x / log x$，并用归纳不等式 $j! sum_(b<=N, omega(b)=j) 1/b <= (sum_(p<=N) 1/(p-1))^j$ 控制素因子个数。对平方自由整数与一般整数，在双对数范围 $1 <= k <= A log log x$ 内有同型的一致下界 $c(A) frac(x, log x) frac((log log x)^(k-1), (k-1)!)$。同一方法还给出素因子指数权 $z^(omega(n))$、$z^(Omega(n))$（$abs(z)<2$）与实幂除数函数 $d(n)^alpha$ 的余因子欧拉乘积，并算出若干特殊值，如 $L(g_2(omega_2),1) = 6/pi^2$。
