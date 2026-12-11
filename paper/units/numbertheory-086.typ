== 模形式专题：微分算子、eta 乘子与 Hilbert 模形式

设 $bb(H)$ 为 Poincaré 上半平面，$q = e^(2 pi i tau)$。归一化全纯导数 $D f = (2 pi i)^(-1) f'$ 的迭代 $D^n$ 保持上半平面上的全纯性与在 $i infinity$ 处的有界性，并满足 Leibniz 法则。引入 $g in "GL"_2^+(bb(R))$ 的连接因子
$ Lambda_g (z) = (2 pi i)^(-1) g_(1 0) / (g_(1 0) z + g_(1 1)), $
则 $D Lambda_g = - Lambda_g^2$，且 $D(Lambda_g^m) = -m Lambda_g^(m+1)$。对任意整数权 $w$，$D^n$ 与斜作用的交换关系由系数
$ B_(w, n, r) = (-1)^(n-r) binom(n, r) (w + r)_(n-r) $
给出，它们满足两项 Pascal–Pochhammer 递推，并在 $w = -k$、$n = k+1$ 时全部消失。

#theorem[Bol 恒等式][设 $F$ 在 $bb(H)$ 上全纯，$k in bb(N)$，$g in "GL"_2^+(bb(R))$。则
$ D^(k+1) (F |_(-k) g) = (op("det") g)^(-(k+1)) ((D^(k+1) F) |_(k+2) g). $
特别地，对 $gamma in "SL"_2(bb(Z))$，$D^(k+1)$ 把权 $-k$ 的斜不变函数变为权 $k+2$ 的斜不变函数。]
#proof[对 $n$ 归纳，把 $D^n$ 作用在 $F |_w g$ 的乘积表达式上，并代入 $Lambda_g$ 各次幂的导数公式；系数在负权处的消失使两端只余下最高阶一项。]

因此，对任意 $Gamma subset.eq "SL"_2(bb(Z))$，$D^(k+1)$ 是 $bb(C)$-线性算子 $M_(-k)(Gamma) -> S_(k+2)(Gamma)$，它把模形式映为在 $Gamma$ 的每个尖点处消失的尖点形式，并使相应的周期缺陷消失。

水平一的情形由 $E_4$ 与 $E_6$ 完全决定。记
$ I_k = lr(\{ (a, b) in bb(N)^2 | 4a + 6b = k \}). $

#definition[Eisenstein 单项式基][单项式 $E_4^a E_6^b$（$(a, b) in I_k$）构成 $M_k("SL"_2(bb(Z)))$ 的 $bb(C)$-基；对 $k >= 12$，$Delta E_4^a E_6^b$（$4a + 6b = k - 12$）构成 $S_k("SL"_2(bb(Z)))$ 的基。奇数权与权 $2$ 时相应集合为空。]

#theorem[Sturm 判定][若两个权 $k$ 的水平一尖点形式在 $infinity$ 处的 $q$-展开在所有指标 $i <= k / 12$ 上相同，则二者相等。]
#proof[两者之差仍为尖点形式，其展开的前 $k/12 + 1$ 项为零；用单项式基与 $Delta$ 在 $infinity$ 处的阶数逐项比较系数即得它恒为零。]

对一般水平，$Gamma_0(N)$ 的尖点轨道数为 $sum_(d | N) phi(gcd(d, N / d))$，价公式给出无条件上界
$ dim S_k(Gamma_0(N)) + epsilon_infinity (N) <= (k ["SL"_2(bb(Z)) : Gamma_0(N)]) / 12 + 1, $
当紧化模曲线的亏格至少为 $1$ 且 $12 divides k mu(N)$ 时可去掉常数 $1$。若某个由 $q$-展开系数组成的方阵行列式非零，则相应的尖点形式线性无关。水平 $2$、$3$、$4$ 的 Sturm 长度以及 $E_2$、$E_4$、$E_6$ 之间的具体恒等式亦已逐一确定。

Dedekind 函数 $eta(tau) = q^(1/24) product_(n >= 1) (1 - q^n)$ 的变换律由一个单位根乘子给出。

#theorem[Petersson–Knopp 变换律][对每个 $gamma = mat(delim: "(", a, b; c, d) in "SL"_2(bb(Z))$，当 $c > 0$ 时存在 $24$ 次单位根 $epsilon(gamma)$ 使 $eta(gamma tau) = epsilon(gamma) sqrt(c tau + d) eta(tau)$；当 $c = 0$ 时则为平移律 $eta(tau + n) = e^(pi i n / 12) eta(tau)$。模的变换 $norm(eta(gamma tau)) = norm(c tau + d)^(1/2) norm(eta(tau))$ 对一切 $gamma$ 成立。]
#proof[对 $c$ 作 Euclid 下降，归结为生成元 $S$ 与 $T$ 的情形；奇数 $c$ 与奇数 $d$ 的两种显式公式由二次互反律相容。]

对指数函数 $r$ 与水平 $N$，$eta$-商 $eta_(r, N)(tau) = product_(d | N) eta(d tau)^(r(d))$ 在上半平面全纯且处处非零。Newman 条件保证它在 $Gamma_0(N)$ 上以权 $k$ 变换，其特征由 Kronecker 符号给出。Ligozat 公式给出它在各尖点处的阶；当 $sum_(d | N) d r(d) = 24 v$ 时，其 $q$-展开自 $q^v$ 起且系数全为整数。广义 $eta$ 函数 $eta_(N, g)$ 满足伸缩、平移与反射恒等式，Yang 的十二次单位根乘子给出它在 $Gamma_0(N)$ 下的变换以及任意尖点处的首项阶。

正定对称矩阵 $u$ 的 Epstein zeta 函数 $cal(E)(u, s) = sum_(x in bb(Z)^n without {0}) (x^top u x)^(-s)$ 在 $op("Re") s > n / 2$ 时绝对收敛，该半平面是精确的。

#theorem[theta 反演与函数方程][对正定对称的 $u$ 与 $t > 0$，
$ theta_u (1 / t) = (op("det") u)^(-1/2) t^(n/2) theta_(u^(-1)) (t). $
于是 $Lambda_u (s) = pi^(-s) Gamma(s) cal(E)(u, s)$ 可亚纯延拓到全平面，并满足 $Lambda_u (s) = Lambda_(u^(-1))(n / 2 - s)$。格 $u^(1/2) bb(Z)^n$ 的余体积为 $sqrt(op("det") u)$，其对偶格为 $u^(-1/2) bb(Z)^n$。]
#proof[把 $u$ 分解为 $A^top A$，对 theta 级数应用 Poisson 求和公式，再作 Mellin 变换。]

在解析方面，于 $infinity$ 与 $0$ 处消失的正权模形式，其完备 $L$-函数是整函数并等于 $t mapsto f(i t)$ 的 Mellin 变换，升水平满足 $Lambda(V_d f, s) = d^(-s) Lambda(f, s)$；带非平凡特征的 Eisenstein 级数的未完备 $L$-函数在全平面上分解为两个 Dirichlet $L$-函数之积。

对 $k >= 4$，Bergman 核 $B_k (z, w) = sum_gamma b_gamma (z, w)^k$，其中 $b_gamma (z, w) = 2 i / ((w + gamma z)(c z + d))$，绝对收敛。

#theorem[再生性质][对 $k >= 4$、$w in bb(H)$ 与 $f in S_k("SL"_2(bb(Z)))$，$z mapsto B_k(z, J w)$ 是权 $k$ 的尖点形式，且 Petersson 内积满足
$ chevron.l B_k(dot, J w), f chevron.r = (8 pi / (k - 1)) f(w). $]
#proof[把核展开为尖点形式的标准正交基即得；也可由单位圆盘上的 Cayley 变换与 Cauchy 积分公式直接推出。]

由此得到标准正交基展开、对角线上的非负性、逐点 Cauchy–Schwarz 估计，以及截断基本域上的紧上界 $y^(k/2) norm(f(z)) <= 8 sqrt(Y k) norm(f)_P$。

在全实数域 $K$ 上，平行权 $2$ 的 Hilbert 模形式是乘积上半平面上的全纯函数族，满足以行列式的各实嵌入为权的斜作用。Hecke 算子由高度一素理想处代表矩阵的左陪集给出，$q divides.not n$ 时陪集有限；退化提升给出旧形式子空间。Newform 的系数域是数域，剩余模性、水平下降的分解以及模 $p$ Galois 表示的不可约性与惰性群像也一并建立。

#theorem[有理数域上的对应][对任意 $N >= 1$，$bb(Q)$ 上水平 $(N)$ 的平行权 $2$ Hilbert 尖点形式与经典空间 $S_2(Gamma_0(N))$ 之间存在 $bb(C)$-线性同构，并保持首项 Fourier 系数；在此同构下，$q divides.not (N)$ 处的 Hilbert Hecke 算子与素数 $p = "Nm"(q)$ 处的经典算子一致。]
#proof[限制与提升互为逆映射，且两者都由同一组 Hecke 陪集代表元定义。]

特别地，水平 $(2)$ 的权 $2$ Hilbert 尖点形式恒为零，$bb(Q)$ 上全水平不存在权 $2$ 的 Hilbert newform；Hecke 特征形式在两个方向上互相对应，由椭圆曲线的经典 newform 亦可构造出相应的 Hilbert newform。

其余专题包括：Faber 多项式 $Phi_m(j)$ 的 Grunsky 对称性与弱全纯模函数的典范展开，Ramanujan 恒等式 $D Delta = E_2 Delta$ 与 $D j = - E_4^2 E_6 / Delta$，权 $4$ Faber 基的 Hecke 生成 $T_n F_1 = n^3 F_n$ 与 Harvey–Moore 恒等式；Jacobi 导数公式 $theta'(tau, 0) = -2 pi eta(tau)^3$、Weierstrass 准周期以及 Hecke 技巧给出的非全纯权 $2$ Eisenstein 级数；Hurwitz 与 Mertens–Rolen 的递推；参数为 $1/12$、$5/12$、$1$ 的超几何函数在 $1728 / j$ 处等于 $E_4^(1/4)$ 的 Fricke–Klein 恒等式；实 Jacobi 参数 $lambda(t)$ 与 Ramanujan 的椭圆函数公式；正定二元二次型的权 $1$ theta 级数及其水平，整格 theta 级数的 Fricke 特征形式律；双调和 Maass 形式与 Wirtinger 分解；以及 $Delta^(-1) = q^(-1) sum_(h >= 0) N_(upright("YZ"))(h) q^h$ 与 K3 有理曲线计数。Hecke 算子、Fricke 算子与椭圆点作用的显式坐标公式亦已给出。
