== 球贝塞尔函数与球谐函数

设 $n in bb(N)$，$z in bb(C)$，并记 $d_n = product_(j=0)^n (2j+1)$。

#definition[球贝塞尔函数族][第一类球贝塞尔函数由整幂级数
$ j_n(z) = sum_(k=0)^infinity frac((-1)^k z^(n+2k), 2^k k! d_(n+k)) $
给出；第二类球贝塞尔函数由 $y_0(z) = -frac(cos z, z)$、$y_1(z) = -frac(cos z, z^2) - frac(sin z, z)$ 及递推 $y_(n+2)(z) = frac(2n+3, z) y_(n+1)(z) - y_n(z)$ 确定。球汉克尔函数定义为 $h_n^((1)) = j_n + i y_n$ 与 $h_n^((2)) = j_n - i y_n$；Riccati–Bessel 函数为 $cal(J)_n(z) = j_n(z) + z j_n'(z)$，Riccati–Hankel 函数为 $cal(H)_n(z) = h_n^((1))(z) + z (h_n^((1)))'(z)$。]

$j_n$ 与 $cal(J)_n$ 在整个复平面上收敛，其余函数在 $bb(C) without {0}$ 上全纯。又 $z^(n+1) h_n^((1))(z)$ 可延拓为整函数，并呈指数多项式形状。

#theorem[基本恒等式与 Wronskian][当 $z != 0$ 时 $j_0(z) = frac(sin z, z)$，$j_1(z) = frac(sin z, z^2) - frac(cos z, z)$；三项递推 $z j_(n+2)(z) + z j_n(z) = (2n+3) j_(n+1)(z)$ 对一切 $z$ 成立。导数满足 $j_n'(z) = frac(n, z) j_n(z) - j_(n+1)(z)$，而 $j_1'(0) = 1/3$，$j_n'(0) = 0$（$n != 1$）。此外 $cal(J)_n(z) = (n+1) j_n(z) - z j_(n+1)(z)$，并且
$ W(j_n, h_n^((1)))(z) = frac(i, z^2), quad j_n(z) cal(H)_n(z) - h_n^((1))(z) cal(J)_n(z) = frac(i, z) $.]
#proof[闭式与递推由级数逐项比较得到；Wronskian 的值先在 $n = 0$ 时直接计算，再用递推归纳。]

把 $z^n$ 从 $j_n$ 中分离出来，得到整函数 $tilde(j)_n$ 与 $tilde(cal(J))_n$，使 $j_n(z) = z^n tilde(j)_n(z)$、$cal(J)_n(z) = z^n tilde(cal(J))_n(z)$。

#proposition[小自变量估计][若 $norm(z) <= 1$，则 $norm(j_n(z) - z^n / d_n) <= norm(z)^(n+2) / d_n$，从而 $norm(j_n(z)) <= 2 norm(z)^n / d_n$；若 $0 < norm(z) <= 1/2$，则 $3 norm(z)^n / (4 d_n) <= norm(j_n(z))$，特别地 $j_n$ 在该去心圆盘上无零点。$cal(J)_n$ 满足同型估计，其下界为 $(3n+2) norm(z)^n / (4 d_n)$。]
#proof[分离幂级数首项并估计余项的绝对值。]

设 $a_(n,m) = frac((n+m)!, m! (n-m)!)$，$B_n = sum_(m=0)^n a_(n,m) / 2^m >= 1$。当 $0 < norm(z) <= 1$ 时有 $norm(h_n^((1))(z)) <= e B_n / norm(z)^(n+1)$，而实轴上 $abs(t) >= 1$ 时 $norm(h_n^((1))(t)) <= B_n / abs(t)$。另一方面，对实数 $t$ 有 $abs(h_n^((1))(t))^2 = abs(j_n(t))^2 + abs(y_n(t))^2$，故球汉克尔函数与 Riccati–Hankel 函数在非零实数处均不为零。共轭对称 $overline(j_n(z)) = j_n(overline(z))$ 与 $overline(h_n^((1))(z)) = h_n^((2))(overline(z))$ 亦成立。

在正半轴上 $j_n$ 与半整数阶贝塞尔函数由 $J_(n+1/2)(x) = sqrt(frac(2x, pi)) j_n(x)$ 相联系。记 $xi_(n,m)$ 为 $j_n$ 的第 $m$ 个正零点，则 $m |-> xi_(n,m)$ 严格递增，$xi_(n,m) < xi_(n+1,m) < xi_(n,m+1)$，且 $xi_(n,1) > n + 3/2$。径向积分可以精确求出，例如当 $p_1^2 != p_2^2$ 时
$ integral_0^R r^2 j_n(p_1 r) j_n(p_2 r) dif r = frac(R^2, p_2^2 - p_1^2) lr(( p_2 j_n(p_1 R) j_(n+1)(p_2 R) - p_1 j_(n+1)(p_1 R) j_n(p_2 R) )). $

经典勒让德多项式 $P_n$ 是 $n$ 次多项式，满足 $P_n(-x) = (-1)^n P_n(x)$、Sturm–Liouville 方程 $(1-x^2) P_n'' - 2x P_n' + n(n+1) P_n = 0$、Bonnet 递推 $(n+2) P_(n+2) - (2n+3) x P_(n+1) + (n+1) P_n = 0$，以及生成级数 $sum_(ell=0)^infinity r^ell P_ell(x) = (1 - 2 r x + r^2)^(-1/2)$（$abs(r) < 1$）。平面波积分给出 Rayleigh 公式
$ integral_(-1)^1 P_n(t) e^(i z t) dif t = 2 i^n j_n(z), quad e^(i rho x) = sum_(ell=0)^infinity i^ell (2ell+1) j_ell(rho) P_ell(x). $

若记 $hat(f)(ell) = integral_(-1)^1 f(x) P_ell(x) dif x$，则 Bessel 不等式与 Sturm–Liouville 分部积分 $ell(ell+1) hat(g)(ell) = -hat(L g)(ell)$ 表明：$C^4$ 函数的勒让德系数满足 $sum_(ell) (2ell+1) abs(hat(g)(ell)) < infinity$，因而其勒让德级数在 $[-1,1]$ 上处处收敛到原函数。对奇异二项式幂 $(1-x)^(a-1)$，勒让德系数可用 Gamma 函数之比精确表示，其级数在 $op("Re")(a) > 1/4$ 时于 $(-1,1)$ 内逐点收敛，在 $op("Re")(a) > 3/4$ 时绝对收敛，而在 $a = 1/8$、$x = 0$ 处部分和发散。球面测度在球坐标下为 $cos phi dif theta dif phi$，单位球面的总面积为 $4 pi$。

#definition[连带勒让德函数与球谐函数][连带勒让德函数 $P_n^m$ 在 $abs(m) <= n$ 时由 $P_n$ 的 $abs(m)$ 阶导数与 $(1-x^2)^(abs(m)/2)$ 给出，$abs(m) > n$ 时取零；它满足 $P_n^(-k)(x) = (-1)^k frac((n-k)!, (n+k)!) P_n^k(x)$ 与 $P_n^m(-x) = (-1)^(n+abs(m)) P_n^m(x)$。球谐函数为
$ Y_n^m(theta, phi) = c_n^m P_n^m(cos phi) e^(i m theta), quad c_n^m = sqrt(frac((2n+1)(n-m)!, 4 pi (n+m)!)), $
其中 $theta$ 为方位角，$phi$ 为极角。]

#theorem[正交归一性与加法定理][在球面测度下
$ integral_(bb(S)^2) Y_(n_1)^(m_1) overline(Y_(n_2)^(m_2)) dif sigma = delta_((n_1, m_1), (n_2, m_2)); $
共轭对称 $overline(Y_n^(-m)) = (-1)^m Y_n^m$ 成立。若 $hat(Y)_n^m = sqrt(frac(4 pi, 2n+1)) Y_n^m$，则对两方向间的夹角 $gamma$ 有
$ P_n(cos gamma) = sum_(m=-n)^n hat(Y)_n^m(theta, phi) hat(Y)_n^(-m)(alpha, beta). $]
#proof[方位角方向的正交性来自指数函数在 $[0, 2pi]$ 上的正交性；极角方向归结为连带勒让德函数在 $[-1, 1]$ 上的正交关系与精确范数，加法定理则由完备性得到。]

三个球谐函数的乘积积分由 Gaunt 系数给出：
$ integral_(bb(S)^2) Y_(ell_1)^(m_1) Y_(ell_2)^(m_2) Y_(ell_3)^(m_3) dif sigma = sqrt(frac((2ell_1+1)(2ell_2+1)(2ell_3+1), 4 pi)) mat(delim: "(", ell_1, ell_2, ell_3; 0, 0, 0) mat(delim: "(", ell_1, ell_2, ell_3; m_1, m_2, m_3). $
右端的 Wigner $3j$ 符号在三角形条件 $abs(ell_1 - ell_2) <= ell_3 <= ell_1 + ell_2$、$abs(m_i) <= ell_i$ 与 $m_1 + m_2 + m_3 = 0$ 之外为零，并对列的循环置换不变，对奇置换相差因子 $(-1)^(ell_1+ell_2+ell_3)$；当 $m_i$ 全为零时，它为零当且仅当 $ell_1 + ell_2 + ell_3$ 为奇数。

球谐函数族在 $L^2(bb(S)^2)$ 中构成完备正交归一基，每个平方可积函数都按它无条件收敛地展开并满足 Parseval 恒等式。把 $Y_ell^m$ 提升为 $ell$ 次调和齐次多项式 $r^ell Y_ell^m$，其限制到球面的映射是线性同构，故 $ell$ 次调和齐次多项式空间的维数为 $2ell + 1$。

向量球谐函数由球面梯度给出：$U_n^m = frac(1, sqrt(n(n+1))) "Grad"_(bb(S)^2) Y_n^m$，$V_n^m = hat(x) times U_n^m$，另有径向场 $Y_n^m hat(x)$。三者两两正交，$U_n^m$、$V_n^m$ 切于球面且范数相等，并满足 $"Div"_(bb(S)^2) U_n^m = -sqrt(n(n+1)) Y_n^m$ 与 $"Div"_(bb(S)^2) V_n^m = 0$；相应的 $H^(-1/2)("Div")$ 范数有精确的 Parseval 恒等式，并与谱定义的范数双边等价。借助半归一化球谐函数，三维 Laplace 势可展开为多极级数，$p$ 次截断的误差不超过 $frac(Q, r-a) (a/r)^(p+1)$，其中 $Q$ 为电荷绝对值之和，$a$ 为电荷到展开中心的最大距离，$r$ 为场点到中心的距离。
