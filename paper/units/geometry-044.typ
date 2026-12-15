== 复 Finsler 几何与最小二乘拉格朗日–哈密顿系统

#definition[正锥与齐次性][
设 $E,F$ 为实赋范空间。若 $v in C$ 且 $t>0$ 蕴含 $t v in C$，则 $C subset E$ 为正锥。映射 $f:E->F$ 在 $C$ 上正 $p$ 齐次，是指对一切 $v in C$ 和 $t>0$ 有 $f(t v)=t^p f(v)$。对标量泛函 $L:E->RR$，称 $g(v):=D^2 L(v)$ 为其 $v$ 处的基本张量；平移不变时它就是相应拉格朗日量的纤维 Hessian。
]

#theorem[Euler 齐次定理与基本张量恒等式][
若 $f$ 在正锥 $C$ 上正 $p$ 齐次、$v in C$ 且在 $v$ 处可微，则 $D f(v)v=p f(v)$。当 $C$ 为开正锥且 $f$ 可微时，此式对所有 $v in C$ 成立当且仅当 $f$ 正 $p$ 齐次；微分把齐次次数降为 $p-1$。对二次可微且正 $2$ 齐次的 $L$，有
$ g(v)(v,w)=D L(v)w=g(v)(w,v), quad g(v)(v,v)=2L(v). $
若 $L$ 三次可微，则基本张量沿径向的导数为零，即 $D g(v)v=0$，这是 Cartan 挠率径向收缩的消失。正 $1$ 齐次函数的基本张量在非零向量处退化。
]

复坐标下，Wirtinger 偏导数 $partial_(z^i)$、$partial_(overline(z)^i)$、$partial_(w^i)$、$partial_(overline(w)^i)$ 彼此可交换，并满足乘积、链式与共轭对称规则。

#definition[复 Minkowski 范数与复 Finsler 度量][
设 $E$ 为复赋范空间。函数 $F_0:E->RR$ 若非负连续、在 $E without \{0\}$ 上无穷次可微且严格正，满足 $F_0(c w)=abs(c)F_0(w)$，并在每个非零向量处严格多复可次调和，则称为复 Minkowski 范数。在复流形 $M$ 去掉零截面的全纯切丛上，非负连续、在零截面外无穷次可微且严格正、每条纤维限制为复 Minkowski 范数的 $F$，称为复 Finsler 度量。置 $G(z,w)=F^2$，则
$ G_(i overline(j))(z,w)=frac(partial^2 G, partial w^i partial overline(w)^j) $
是 Hermite 正定的基本度量张量，其逆记为 $G^(overline(i) j)$，分量在零截面外光滑。
]

例如，在复维数至少 $2$ 的赋范空间上取基，以单个四次齐次有理项的二十分之一倍扰动坐标 Hermite 平方范数，再取平方根并在原点补零，所得函数是光滑强伪凸复 Minkowski 范数；它违反平行四边形恒等式，故不能由任何实或复内积诱导。其平移不变延拓给出非 Hermitian 复 Finsler 度量。

#theorem[Chern–Finsler 联络与曲率][
在任一全纯坐标和基下，置
$ N^i_k = sum_j G^(overline(j) i) frac(partial^2 G, partial overline(w)^j partial z^k), quad Gamma^i_(j;k)=frac(partial N^i_k, partial w^j), $
及其适配水平导数 $delta_k=partial_(z^k)-sum_r N^r_k partial_(w^r)$ 与 $delta_(overline(l))=partial_(overline(z)^l)-sum_s overline(N^s_l) partial_(overline(w)^s)$。它们分别给出非线性联络、线性联络与水平导数。$G$ 满足
$ sum_i w^i partial_(w^i)G=G=sum_j overline(w)^j partial_(overline(w)^j)G, $
并由此得到基本张量、Cartan 挠率及高阶导数的收缩恒等式。曲率张量 $R_(i overline(j) k overline(l))$ Hermite 对称；与 $w^i overline(w)^j$ 收缩时，非线性联络项和 Cartan 项抵消。全纯截面曲率为
$ K_F(z,w)="Re"(frac(2,G(z,w)^2) sum_(i j k l) w^i overline(w)^j w^k overline(w)^l R_(i overline(j) k overline(l))), $
且坐标、基无关。线性联络系数不依赖非零纤维变量时为复 Berwald；若 $Gamma^i_(j;k)=Gamma^i_(k;j)$ 则为强 Kähler，缩并条件依次给出 Kähler 与弱 Kähler。强 Kähler 蕴含 Kähler，Kähler 蕴含弱 Kähler；复维数 $1$ 时皆为强 Kähler。
]

双全纯坐标与基变换下，各基本张量、联络系数及曲率按张量规律变换，全纯截面曲率不变，故复 Berwald 性与强 Kähler 性可逐点用单一坐标和基检验。一般非线性联络的适配水平李括号由 Cartan $d$-挠率控制；联络分量一次可微时，水平分布 Frobenius 可积当且仅当该挠率恒为零。余切侧也有相应括号恒等式，且哈密顿 $d$-挠率矩阵反对称。

以下取 $E=bb(R)^n$，设 $X:E->E$ 为向量场，$J=D X$。令
$ L_X(x,y)=norm(y-X(x))^2, quad H_X(x,p)=frac(1,4)norm(p)^2 + chevron.l X(x),p chevron.r. $
$L_X$ 的 Legendre 变换给出 $p=2(y-X(x))$，即 $y=frac(1,2)p+X(x)$，且基本度量矩阵为单位阵；相应拉格朗日非线性联络为 $N_L=-frac(1,2)(J-J^T)$，哈密顿非线性联络为 $N_H=J+J^T$，故 $J=frac(1,2)N_H-N_L$。Legendre–Fenchel 最大值刻画成立，等号当且仅当上述动量关系成立。此情形下 Cartan $d$-挠率刻画 Yang–Mills 能量，该能量为零当且仅当 $J$ 对称；哈密顿侧挠率由 $partial_k(J-J^T)$ 给出，故梯度场情形恒为零。

#theorem[最小二乘系统的变分等价与 Jacobi 不稳定性][
设 $X$ 连续。对 $a<=b$ 及 $[a,b]$ 上的 $C^1$ 曲线 $q$，作用量 $integral_a^b L_X(q,q') dif t$ 非负，且为零当且仅当 $q'=X(q)$。若 $X$ 为 $C^1$，则每条积分曲线都是自由端点一阶变分的驻点，且与 Euler–Lagrange 方程及半喷射方程
$ frac(dif^2 q^k, dif t^2)+2G^k(q,q')=0, quad G^k=-frac(1,2) sum_j ((partial_j X^k - partial_k X^j) q'^j + (partial_k X^j) X^j) $
等价。Hamilton 方程为
$ x'=frac(1,2)p+X(x), quad p'_k=-sum_j partial_k X^j p_j; $
其解保持 $H_X$ 并满足 $p=2(q'-X(q))$，零动量嵌入对应 $q'=X(q)$。

对半喷射系统及其非线性联络 $N=frac(partial G, partial y)$，第一不变量为 $cal(E)=2G-N y$，协变导数为 $frac(D xi, dif t)=xi'+N(q,y)xi$，第二不变量 $P$ 给出 Jacobi 方程 $frac(D^2 xi, dif t^2)=P xi$。若 $X$ 在平衡点 $X(x)=0$ 二次可微，则在正维数 $n>=1$ 下
$ P(x,0)=J^T J + frac(1,4)(J-J^T)(J-J^T)^T $
的迹非负；而 Jacobi 稳定矩阵必有负迹，故最小二乘系统的平衡静止状态永非 Jacobi 稳定。相反，调和振子 $G(x,y)=(omega_0^2/2)x$ 的偏差矩阵为 $-omega_0^2 1$，当 $omega_0!=0$ 时全局 Jacobi 稳定；阻尼振子 $G(x,y)=gamma y+(omega_0^2/2)x$ 的偏差矩阵为 $(gamma^2-omega_0^2)1$，在 $gamma>=0$、$omega_0>0$ 时全局稳定当且仅当 $gamma<omega_0$。
]

#proof[
第一断言由配方 $L_X=norm(y-X(x))^2$ 直接得到。由 $p=2(q'-X(q))$ 消去动量即得半喷射方程，而 Euler–Lagrange 导数给出同一式。平衡处 $X(x)=0$，展开得 $op("tr") P=sum_(i j) J_(i j)^2+frac(1,4)sum_(i j)(J_(i j)-J_(j i))^2>=0$，与稳定矩阵必须有负迹矛盾。振子结论由常数偏差矩阵的特征值读出。
]
