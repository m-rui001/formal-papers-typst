== 筛法、大筛与算术级数中的素数分布

筛法的出发点是用除数和去控制互素指示函数。给定有限指标集 $I$、实权 $a_i$ 与取自然数值的筛函数 $g$，筛和只保留 $g(i) = 1$ 的项。Selberg 筛则把问题化为一个有限二次型在归一化约束下的极小化；以下记 $(m, n)$ 为最大公因数。

#definition[筛权与筛和][设 $w : bb(N) -> bb(R)$。若 $w(1) <= 1$ 且对每个 $n > 1$ 有 $sum_(d divides n) w(d) <= 0$，称 $w$ 为下筛权；若 $w(1) >= 1$ 且对每个 $n > 1$ 有 $sum_(d divides n) w(d) >= 0$，称 $w$ 为上筛权。对有限集 $I$、权 $a : I -> bb(R)$ 与 $g : I -> bb(N)$，定义筛和 $S(I, a, g) = sum_(i in I, g(i) = 1) a(i)$。]

#theorem[Selberg 最优下界][设 $D$ 为有限集，$g(d) > 0$（$d in D$），且 $sum_(d in D) y(d) = 1$。记 $Q = sum_(d in D) g(d) y(d)^2$，$V = sum_(d in D) g(d)^(-1)$。则 $ Q = V^(-1) + sum_(d in D) g(d) lr(( y(d) - (V g(d))^(-1) ))^2 $，特别地 $Q >= V^(-1)$，且等号成立当且仅当 $y(d) = (V g(d))^(-1)$。]

#proof[展开右端的平方并利用归一化条件合并交叉项即可；等号条件即每个平方项都消失。]

由这一恒等式取极值的 Selberg 权绝对值不超过 $1$，其除数和给出筛和的上界。纯组合的 Brun 权则按素因子个数截断莫比乌斯函数，由 Bonferroni 不等式给出上下界；多个互不相交的素数区间上的截断给出更灵活的纯筛。

#theorem[筛的基本引理][设 $P$ 为无平方因子模数，$g$ 在 $P$ 的除数上乘法，对 $P$ 的每个素因子有 $0 <= g(p) < 1$，并满足单侧筛维数条件：存在 $kappa > 0$ 与 $K >= 1$，使 $2 <= w <= z$ 时 $ product_(p divides P, w <= p <= z) (1 - g(p))^(-1) <= K (log z / log w)^kappa $。则存在 Rosser–Iwaniec 权 $lambda_d^(-)$、$lambda_d^(+)$，在 $d >= D$ 处消失，且对每个 $n$ 有 $ sum_(d divides (n, P)) lambda_d^(-) <= upright(1)_((n, P) = 1) <= sum_(d divides (n, P)) lambda_d^(+) $；若 $u = log D / log z$ 充分大，则局部密度和与欧拉乘积 $product_(p divides P) (1 - g(p))$ 之差为 $O_(kappa, K)(u^(-u/2))$。]

#proof[用 Buchstab 恒等式把局部密度和的误差写成停止边界对的贡献；这些边界对由权的奇偶性条件控制，剥离最小素因子后归结为筛维数条件给出的素数和估计，迭代即得超指数误差。]

解析方面的工具是各种形式的大筛。有限大筛的原始二次型 $sum_(i in I) (sum_(j in J) a(j) Phi(i, j))^2$ 与其对偶形式满足等价的界，这一对偶性是 Cauchy–Schwarz 不等式的直接推论。对连续频率，Gallagher 的连续 $L^2$ 均值定理以尖锐的傅里叶盒常数控制狄利克雷多项式的积分；四维的 Bombieri–Iwaniec 双大筛则借助 Fejér 核的重叠估计把双指数和化为带权间距和。圆方法的 Kloosterman 版本提供了另一种表示：整数上的 Kronecker 符号可写成有限组互素对 $(q, a)$ 上振荡积分之和，且这种表示对所有整数成立当且仅当截断参数不小于 $1$。

#theorem[Bombieri–Vinogradov 定理][对每个 $A > 0$，存在 $B, C > 0$，使当 $x >= 3$ 且 $Q <= sqrt(x) / (log x)^B$ 时，$ sum_(q <= Q) max_(a, (a, q) = 1) sup_(2 <= y <= x) abs(psi(y, q, a) - y / phi(q)) <= C x / (log x)^A $，其中 $psi(y, q, a)$ 为算术级数上的 Chebyshev 和。]

#proof[用 Vaughan 恒等式把 von Mangoldt 函数分解为若干卷积和；双曲区域上的双线性特征和由乘法大筛控制，短区间上的第一类特征和由 Pólya–Vinogradov 不等式控制；最后按模数的导子分解并对欧拉函数倒数求和。]

#corollary[算术级数中的素数][固定模数即得区间型 Brun–Titchmarsh 不等式：若 $y > q$，则 $pi(x + y, q, a) - pi(x, q, a) <= 9 y / (phi(q) log(y / q))$。在 Landau–Page 范围 $q <= exp(c_1 sqrt(log x))$ 内，算术级数中的素数计数有带指数节省的渐近式，至多一个例外特征贡献次要项 $-x^beta / beta$，其中 $beta$ 是该特征的唯一实零点。又存在无穷多个素数 $q$，使 $q^4$ 以下同余于 $1$ 模 $q$ 的素数个数至少为 $q^3 / (32 log q)$。]

筛法还给出移位素数的大素因子结论：对每个 $alpha <= 677 / 1000$，存在 $c > 0$，使充分大的 $x$ 满足 $c x / log x <= N(x)$，其中 $N(x)$ 是不超过 $x$ 且 $P^(+)(p - 1) >= p^alpha$ 的素数 $p$ 的个数。与之相关的组合问题是 Erdős 的一次幂猜想：每个奇数 $n > 1$ 都可写成 $n = 2^a + m$，其中 $m$ 为正无平方因子数；它蕴含素数情形，而 $n = 0, 1$ 不具有这种表示，说明条件是尖锐的。
