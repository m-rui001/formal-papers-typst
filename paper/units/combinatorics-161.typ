== 平面分拆的生成函数与射影点面关联

平面分拆是 $bb(N)^2$ 上支集有限的反单调函数 $pi$。记 $|pi|$ 为其体积，$"pp"(n)$ 为体积等于 $n$ 的平面分拆的个数，MacMahon 生成函数为 $M(z) = product_(k=1)^infinity (1 - z^k)^(-k)$。

#definition[MacMahon 对数生成函数][对 $t > 0$ 令
$ g(t) = sum_(k=1)^infinity -k log(1 - e^(-k t)) . $
对实部为正的复数 $z$，令 $F(z) = sum_(k=1)^infinity -k log(1 - e^(-k z))$；在单位圆盘内，对数生成函数由收敛级数 $L(z) = sum_(m>=1) ("sigma"_2(m)/m) z^m$ 给出，其中 $"sigma"_2(m)$ 是 $m$ 的平方因子和。]

#theorem[对数生成函数的渐近展开][当 $t -> 0^+$ 时，
$ g(t) = zeta(3)/t^2 + (1/12) log t + zeta'(-1) + o(1) . $]

#proof[把级数与相应的积分比较，再对 $sum_(k<=N) k log k$ 作 Euler-Maclaurin 展开；其常数项由 Glaisher-Kinkelin 极限给出，等于 $1/12 - zeta'(-1)$。]

在单位圆盘上 $M(z) = exp(L(z))$，且 $L$ 全纯，故系数可由圆上的 Cauchy 积分表示。记倾斜均值 $a(r) = r L'(r)$ 与倾斜方差 $b(r) = r L'(r) + r^2 L''(r)$，则当 $d -> 0^+$ 时
$ a(e^(-d)) = 2 zeta(3) d^(-3) + O(d^(-1)), quad d^4 b(e^(-d)) -> 6 zeta(3) . $
沿直线 $op("Re") z = t$，$F(t + i theta) - F(t)$ 可用关于 $theta$ 的三次 Taylor 逼近控制，偏离正实轴时则呈指数衰减。

#theorem[平面分拆计数的渐近公式][当 $n -> infinity$ 时，
$ "pp"(n) tilde.eq (zeta(3)^(7/36) / sqrt(12 pi)) (n/2)^(-25/36) exp(3 zeta(3)^(1/3) (n/2)^(2/3) + zeta'(-1)) . $]

#proof[由 $g(t)$ 的展开确定鞍点 $r = e^(-d)$，其中 $d$ 满足 $2 zeta(3) d^(-3) tilde.eq n$；再用上述圆周估计分别控制主弧与次弧上的积分。]

#definition[平面置换][集合 $alpha$ 上的平面置换是一对置换 $P = (s, pi)$，$s$ 称为顶行置换，$pi$ 称为底行置换。其对角置换 $delta = s pi^(-1)$ 满足 $delta(pi(s^k x_0)) = s^(k+1) x_0$。若 $s$ 在 $alpha$ 上只有一个轨道，则称 $P$ 为单圈的。]

对顶行作两次对换所得的块交换变换，使底行置换的轨道数至多增加 $2$；单圈性在沿等价搬运时保持不变。

平面分拆的主对角迹为 $op("tr")(pi) = sum_(i>=0) pi(i, i)$。按高度作水平切片 $mu^((k))(pi) = lr(\{ (i, j) | k < pi(i, j) \})$，得到平面分拆与有限支撑的反单调 Young 图链之间的保序同构，并且 $|pi| = sum_k |mu^((k))(pi)|$、$op("tr")(pi) = sum_k "durfee"(mu^((k))(pi))$。把每个切片换成 Frobenius 坐标并施以对偶的 Robinson-Schensted-Knuth 对应，便得到平面分拆与有限支撑二部重数阵列之间的 Bender-Knuth 双射；在此双射下，迹等于重数总和，体积等于加权和 $sum_(u, v) M(u, v)(u + v)$。于是 Stanley 的双变量迹生成函数恒等式成立：
$ sum_pi a^(op("tr")(pi)) x^(|pi|) = product_(m>=0) (1 - a x^(m+1))^(-(m+1)) . $
同类的双射技巧还给出二部置换主指标多项式的系数非负性以及 Garsia-Gessel 标准化恒等式。

设 $F$ 为域。在 $bb(P)^3(F)$ 中，点与平面分别用齐次坐标表示，点 $p$ 与平面 $q$ 关联是指二者代表向量的点积为零。对有限点集 $P$ 与有限平面集 $Q$，记 $I(P, Q)$ 为关联对的个数，记 $mu(P)$ 为 $P$ 中共线子集的最大基数。标准仿射图把 $F^3$ 嵌入 $bb(P)^3(F)$ 并保持共线性，因此笛卡尔盒 $A times B times C$ 的共线重数恰为 $max(|A|, |B|, |C|)$；仿射空间中点 $(x, y, z)$ 与平面 $z = a x + b y + c$ 的关联，在两个适当选取的仿射图下恰好对应射影关联。

#theorem[射影点面关联定理][存在绝对常数 $C > 0$，使得对任意特征为 $p$ 的域 $F$ 及 $bb(P)^3(F)$ 中的有限点集 $P$ 与有限平面集 $Q$，只要 $|P| <= |Q|$ 且 $|P| <= p^2$（特征为零时无需此限制），就有
$ I(P, Q) <= C (|Q| sqrt(|P|) + mu(P) |Q|) . $]

#proof[先用 Klein 立体投影把点面关联化为两族两两异面直线之间的关联；再由 Bertini 平面截面定理与射影 Bézout 定理控制曲面上的直线数，并以不可约曲面上基本形式与 Pick-Berwald 消没定理排除退化情形；最后由 Hilbert 函数与 Davis 引理得到平衡情形的界。]

#corollary[和积估计][存在常数 $c > 0$，使得对任意特征为零的域 $F$ 与有限集 $A subset F$，
$ c |A|^(6/5) <= max(|A + A|, |A * A|) . $
在特征 $p > 0$ 的域上，只要 $|A|^8 <= p^5$，同样的界成立；特征截断不可省去。]

#proof[把加法能量编码为笛卡尔盒上的点面关联数，用上一条定理控制其共线重数与关联数，再结合 Cauchy-Schwarz 不等式即得。]

同一编码还给出三变量展开集界：在 $|A||B||C| <= p^2$ 且 $max(|A|, |B|, |C|) <= sqrt(|A||B||C|)$ 时，有 $c sqrt(|A||B||C|) <= |A * B + C|$。
