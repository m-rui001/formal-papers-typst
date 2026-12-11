== Hilbert 符号与整体 idelic zeta 函数

设 $K$ 为域。对 $a, b in K^times$，范数方程 $b = x^2 - a y^2$ 的可解性只依赖于 $a, b$ 所在的平方类。记 $N(a) = lr(\{ x^2 - a y^2 | x, y in K \})$，称为 $a$ 的二次范数子群。

#definition[Hilbert 符号][对 $a, b in K^times$，当 $b in N(a)$ 时令 $(a, b)_K = 1$，否则令 $(a, b)_K = -1$。若 $2 != 0$，则 $(a, b)_K = 1$ 当且仅当三元二次型 $a X^2 + b Y^2 = Z^2$ 在 $K$ 上有非零解。]

Hilbert 符号沿域同态 $f : K -> L$ 具有函子性：$(a, b)_K = 1$ 蕴含 $(f(a), f(b))_L = 1$，故 $L$ 上的非平凡符号值下降为 $K$ 上的障碍。若 $L slash K$ 为奇次有限扩张且 $2$ 在 $K$ 中可逆，则符号在扩张下保持不变；偶次情形不成立，如 $(-1, -1)_bb(R) = -1$ 而 $(-1, -1)_bb(C) = 1$。又 $(-1, -1)_K = 1$ 当且仅当 $-1$ 是两个平方之和，因此在半实域上该符号恒为 $-1$；在有序域上，两个严格负的单位的符号值亦为 $-1$。在特征 $2$ 的域上，$a$ 为平方时 $(a, b)_K = 1$ 当且仅当 $b$ 为平方；平方映射为满射、符号恒平凡、符号对称以及 $(1, b)_K = 1$ 恒成立，这几条互相等价，但在 $bb(F)_2(t)$ 上符号并不对称。有限域上符号恒为 $1$。

#theorem[Kaplansky 根与 Hilbert 域][设 $2$ 在 $K$ 中可逆。Kaplansky 根 $cal(R)(K) = inter.big_(b in K^times) N(b)$ 满足：$a in cal(R)(K)$ 当且仅当 $(a, b)_K = 1$ 对一切 $b in K^times$ 成立。称 $K$ 为 Hilbert 域，若每个非平方 $a$ 满足 $lr([K^times : N(a)]) = 2$；此时符号在两个变元上均乘法，且平方类群上的配对 $K^times slash (K^times)^2 times K^times slash (K^times)^2 -> bb(Z) slash 2 bb(Z)$ 非退化，反之非退化性也刻画 Hilbert 域。]

实闭域上的情形完全显式：$a$ 为非平方当且仅当 $-a$ 为平方，故 $(a, b)_K = -1$ 当且仅当 $a, b$ 均为非平方；若域带序，这又等价于 $a < 0$ 且 $b < 0$。有理数域既非 Hilbert 域，其符号也不满足双乘法。

#theorem[局部符号与二次幂剩余符号][设 $K$ 为数域，$v$ 为奇有限位。若 $v(a) = 1$ 而 $v(b)$ 为奇数，则 $(a, b)_v = (a / v)_2$，右端为 $a$ 模 $v$ 的二次幂剩余符号；一般地 $(a, b)_v = (a / v)_2^(v(b))$。若 $2$ 在 $K slash bb(Q)$ 中惰性，则在相应的二进位处符号对局部单位模 $4$ 不变、对一般元素模 $8$ 不变，并在 $K$ 的自同构下不变；若 $[K : bb(Q)]$ 为奇数，则该处 $(-1, -1)_v = -1$。]

对互素且均与 $2$ 互素的整数 $a, b$，所有奇有限位上的局部符号之积等于 $(a / (b))_2 (b / (a))_2$。其余局部变体（局部单位模 $4$ 的平凡性、整数版本等）不再赘述。

设 $K$ 为数域，$bb(A)_K^times$ 为 idele 群，$C_K$ 为 idele 类群，$abs(x)_K$ 为 idelic 范数。范数落在闭区间 $[a, b]$ 内的 idele 类在 $a > 0$ 时构成紧集，这来自分裂 $C_K tilde.eq C_K^1 times bb(R)_(>0)^times$。给定连续范数截面 $tau$，$C_K^1$ 的特征 $omega$ 给出拟特征流形 $Omega(C_K)$ 的一个连通分支，分支上的拟特征由 $s in bb(C)$ 唯一参数化。整体 adelic Schwartz–Bruhat 空间 $cal(S)(bb(A)_K)$ 的元素在阿基米德部分是混合空间上的 Schwartz 函数，在有限部分是局部常值且有紧支集；其自对偶 Fourier 变换由有限 adelic 加法特征 $psi_"fin"$ 与阿基米德部分的自对偶变换给出，满足 $hat(hat(f))(x) = f(-x)$。

#theorem[整体 adelic 泊松求和与 theta 反演][对任意 $f in cal(S)(bb(A)_K)$ 与 $g in bb(A)_K^times$，级数 $sum_(q in K) f(g q)$ 绝对收敛，且
$ sum_(q in K) f(g q) = abs(g)_K^(-1) sum_(r in K) hat(f)(g^(-1) r) . $
记 $Phi_K(f)(g) = sum_(q in K^times) f(g q)$，则 $Phi_K(f)(g) + f(0) = abs(g)_K^(-1) lr(( Phi_K(hat(f))(g^(-1)) + hat(f)(0) ))$，且该等式下降到 $C_K$ 上。]

#theorem[theta 函数的衰减][函数 $Phi_K(f)$ 在 $C_K$ 上连续。对每个 $N in bb(N)$ 存在 $C >= 0$，使 $norm(Phi_K(f)(x)) <= C abs(x)_K^(-N)$ 对所有 $abs(x)_K >= 1$ 成立；而在 $abs(x)_K <= 1$ 时有 $norm(Phi_K(f)(x)) <= C abs(x)_K^(-1)$，若 $f(0) = hat(f)(0) = 0$，则后者改进为任意次幂的快速衰减。]

在 $C_K^1$ 上取概率 Haar 测度，在 $bb(R)_(>0)^times$ 上取 $dif t slash t$，二者经截面 $tau$ 给出 $C_K$ 上的乘积测度，且与截面的选取无关。对特征 $omega$ 定义等型 theta 函数 $Phi_(K, omega)(f)(x) = integral_(C_K^1) Phi_K(f)(u x) omega(u) dif mu_1(u)$；当 $omega != 1$ 时它满足齐次函数方程 $Phi_(K, omega)(f)(x) = abs(x)_K^(-1) Phi_(K, omega^(-1))(hat(f))(x^(-1))$，并在 $0$ 附近快速衰减。对拟特征 $c$，整体 idelic zeta 积分 $L(f, c) = integral_(C_K) Phi_K(f)(x) c(x) dif mu(x)$ 在 $Omega(C_K)_(>1)$ 上绝对收敛，并可亚纯延拓到全平面，满足函数方程 $L(f, c) = L(hat(f), hat(c))$，其中 $hat(c)(x) = abs(x)_K c(x)^(-1)$；截断在紧壳层上的积分则全纯。

取标准 Gaussian 与整 adelic 特征函数张成的测试函数，上述构造给出数域的 Dedekind zeta 函数。清除极点的函数 $s(s-1) zeta_K(s)$ 是整函数，在 $s = 1$ 处给出留数；借助 Gamma 因子的 Stirling 估计与 Phragmén–Lindelöf 原理，它以及完备 zeta 函数在每条闭竖直带上一致多项式增长。$K = bb(Q)$ 时即得 Riemann zeta 函数的相应结论。
