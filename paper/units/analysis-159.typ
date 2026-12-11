== Morrey 空间与 Muckenhoupt 权

设 $(X,d)$ 为伪度量空间，$mu$ 为 $X$ 上的测度。固定 $p > 0$ 与 $lambda in bb(R)$，对函数 $f$ 令
$ P_(p,lambda)(f) = sup_(x in X) sup_(r > 0) r^(-lambda) integral_(B(x,r)) norm(f(y))^p dif mu(y), $
其中 $B(x,r)$ 为闭球。

#definition[Morrey 空间][若 $f$ 几乎处处强可测，且
$ norm(f)_(cal(M)^(p,lambda)(mu)) = P_(p,lambda)(f)^(1/p) < infinity, $
则称 $f$ 属于 Morrey 空间 $cal(M)^(p,lambda)(X;mu)$。当 $p >= 1$ 时，它是函数空间中的子模。]

幂泛函可由逐球上界刻画，把半范数取 $p$ 次幂即恢复 $P_(p,lambda)(f)$；Minkowski 不等式给出半范数的三角不等式。

#theorem[Morrey 半范数的性质][设 $E$ 为有限维实赋范空间，$mu$ 为其上的加法 Haar 测度。
（1）若 $X$ 非空且 $lambda = 0$，则 Morrey 半范数与 $L^p$ 半范数一致，从而 $cal(M)^(p,0)(X;mu) = L^p(mu)$。
（2）以开球代替闭球不增大 $P_(p,lambda)(f)$，而闭球情形的值至多为开球上确界的 $max(1, 2^lambda)$ 倍。
（3）在端点 $lambda = op("dim") E$ 处，Morrey 半范数等于球平均的上确界乘以单位球测度的 $p$ 次根；全空间上的 Campanato 半范数则被截断的 Morrey 泛函控制，常数只依赖于 $p$。
（4）若 $lambda > op("dim") E$，则 $cal(M)^(p,lambda)(E;mu)$ 中的函数几乎处处为零。]

下面转向权。记非中心极大函数为
$ M f(x) = sup_(B in cal(B)(x)) frac(1, mu(B)) integral_B norm(f(y)) dif mu(y), $
上确界取遍一切含 $x$ 的球。

#definition[Muckenhoupt 权类][设 $w$ 几乎处处可测且几乎处处满足 $0 < w < infinity$。若几乎处处有 $M w <= C w$，则称 $w in A_1(mu)$，并记最小的这种 $C$ 为 $[w]_(A_1)$。对 $1 < p < infinity$，令
$ [w]_(A_p) = sup_B (frac(1, mu(B)) integral_B w dif mu) (frac(1, mu(B)) integral_B w^(-frac(1, p-1)) dif mu)^(p-1), $
上确界取遍测度正且有限的球；此数有限时称 $w in A_p(mu)$。属于某个 $A_p(mu)$ 的权称为 $A_infinity(mu)$ 权。若存在 $C$ 使对每个球 $B$ 有
$ (frac(1, mu(B)) integral_B w^s dif mu)^(1/s) <= C frac(1, mu(B)) integral_B w dif mu, $
则称 $w in "RH"_s(mu)$。]

Fujii–Wilson 特征由局部商给出：$ [w]_(A_infinity^"FW") = sup_B frac(1, w(B)) integral_B M(w 1_B) dif mu $，其中 $w(B) = integral_B w dif mu$。

这些类对正数倍不变，正有限常数权属于其中每一个。指数单调性给出 $A_1 subset A_p subset A_q subset A_infinity$（$1 < p <= q$），且 $[w]_(A_p) <= [w]_(A_1)$；特征对指数反单调，并在共轭指数 $q = frac(p, p-1)$ 下对偶：若 $sigma = w^(-frac(1, p-1))$，则 $[w]_(A_p) = [sigma]_(A_q)$。Hruščev 常数满足 $[w]_(A_infinity^H) <= [w]_(A_p)$。逐点最小、最大、和、上下截断、对数凸插值与幂压缩都保持 $A_p$ 与 $A_infinity$，并有定量估计，例如
$ [min(w_1, w_2)]_(A_p) <= 2^(p-1) ([w_1]_(A_p) + [w_2]_(A_p)), quad [w_1^theta w_2^(1-theta)]_(A_p) <= [w_1]_(A_p)^theta [w_2]_(A_p)^(1-theta). $
若 $mu$ 的闭球倍增常数为 $D$，则 $w dif mu$ 亦为倍增测度，其常数形如 $[w]_(A_p) D^(3p)$。

#theorem[加权极大不等式][设 $1 < p < infinity$，$w in A_p(mu)$，$X$ 可分且开集可测，$mu$ 为闭球倍增测度，每个正半径开球的测度正且有限。则对 $t > 0$ 与可测函数 $f$，
$ t^p integral_(lr(\{ x | M f(x) > t \})) w dif mu <= C integral_X norm(f)^p w dif mu, $
$ integral_X (M f)^p w dif mu <= C integral_X norm(f)^p w dif mu, $
其中 $C$ 只依赖于 $p$、倍增常数与 $[w]_(A_p)$；中心极大函数有相应的变体。]

#proof[先用 Lerner 的逐点对偶极大控制把极大函数压到对偶权 $sigma$ 所生成的算子上，再对倍增测度 $w dif mu$ 作层状分解。]

#theorem[反向 Hölder 不等式与 $A_infinity$ 的刻画][在带加法 Haar 测度的有限维实赋范空间上：
（1）每个 $w in A_p(mu)$ 满足某个 $s > 1$ 的反向 Hölder 不等式，$A_1$ 与 $A_infinity$ 权亦然；
（2）$A_p(mu)$ 左开：存在 $1 < q < p$ 使 $w in A_q(mu)$，并且存在 $epsilon > 0$ 使 $w^(1+epsilon) in A_p(mu)$；
（3）$w in A_infinity(mu)$ 当且仅当 $w$ 局部可积且满足一致的子集比较，即存在 $C, delta > 0$，使对每个球 $B$ 与可测子集 $S subset B$ 有形如
$ frac(w(S), w(B)) <= C (frac(mu(S), mu(B)))^delta $
的估计；
（4）$w in A_infinity(mu)$ 当且仅当 $w dif mu$ 在球上有限且 $w in "RH"_s(mu)$ 对某个 $s > 1$ 成立。]

#proof[一般情形由 Gehring 引理得到；一维的定量版本借助二进 Calderón–Zygmund 分解与 $A_infinity$ 子集衰减，对 $A_p$ 界 $K$ 给出显式指数 $s = frac(log(1 + frac(1, 2^(p+1) K)), log 4)$ 与绝对常数 $4$。]

在 Fujii–Wilson 尺度上有更精细的定量理论：$bb(R)^n$ 上成立常数形如 $2 [w]_(A_infinity^"FW")$ 的平坦反向 Hölder 不等式，以及平坦倍增估计
$ w(B(c, 2r)) <= exp(n (4 [w]_(A_infinity^"FW"))^(1 + 2^(n+1) ([w]_(A_infinity^"FW") - 1))) w(B(c, r)). $
反过来，Hagelstein–Parissis 定量嵌入给出 $w in A_p$，其中 $p = exp(c_n [w]_(A_infinity^"FW"))$，且 $[w]_(A_p) <= exp(exp(c_n [w]_(A_infinity^"FW")))$，从而 Hruščev 常数被 Fujii–Wilson 常数双指数控制；$log w$ 的加权 BMO 振幅亦由对数 $A_infinity$ 常数控制。

#example[幂权的精确阈值][在 $bb(R)$ 上取 $w_gamma(x) = abs(x)^gamma$。则 $w_gamma in A_1$ 当且仅当 $-1 < gamma <= 0$；对 $1 < p < infinity$，$w_gamma in A_p$ 当且仅当 $-1 < gamma < p - 1$，而当 $gamma >= p - 1$ 时其 $A_p$ 特征为无穷。]

阈值是精确的：在 $(-1,1)$ 上，$abs(x)^(-1)$ 的任意正次幂都破坏反向 Hölder 不等式。
