== 动理学变分、Korteweg–de Vries 方程、对数 Laplace 算子与磁静力学

设 $E$ 为赋范相空间。给定时间分割与速度序列，轨道终点是各段时长与速度乘积之和，跳跃序列的作用量为各段代价的累加。单调压缩分割不增大作用量，故最优值可由动态规划取得；三级约化把它化为单位三维单纯形上的紧表示，并在 $T -> 0$ 时收敛到抛物型障碍的松弛初值。所得值函数在 $(0, infinity) times E times E$ 上联合连续，满足受约束非局部动理学 Hamilton–Jacobi 方程组 $(cal(P)^0)$ 的粘性次解与上解不等式，并由变量加倍法得到比较原理。

设 $alpha, beta in bb(R)$。Korteweg–de Vries 方程 $partial_t u + beta partial_x^3 u + alpha u partial_x u = 0$ 的空间向量场在 Schwartz 空间上为 $f mapsto -(beta partial_x^3 f + alpha f partial_x f)$。

#definition[Korteweg–de Vries 守恒量][
对 $f in cal(S)(bb(R), bb(R))$，质量为 $integral_(-infinity)^infinity f dif x$，$L^2$ 动量为 $frac(1,2) integral_(-infinity)^infinity f^2 dif x$，Hamilton 量为
$ integral_(-infinity)^infinity lr(( frac(beta,2) (partial_x f)^2 - frac(alpha,6) f^3 )) dif x $，
Gardner 的 $H^2$ 不变量为
$ integral_(-infinity)^infinity lr(( frac(beta^2,2) (partial_x^2 f)^2 - frac(5,6) beta alpha f (partial_x f)^2 + frac(5,72) alpha^2 f^4 )) dif x $。
]

#theorem[守恒律与孤子][
四个泛函沿向量场的方向变分在 Schwartz 空间上恒为零，其密度沿向量场的变化都是显式通量的导数，故空间周期经典解的质量与 Gardner 不变量守恒。若 $alpha != 0$，则
$ u(t,x) = frac(12 beta kappa^2, alpha) op("sech")^2 (kappa (x - 4 beta kappa^2 t - x_0)) $
是整体经典解；当 $beta, kappa$ 也非零时它关于 $x$ 与 $t$ 均非常值，而 $t + x$ 不是解。
]
#proof[第一部分由分部积分得到，第二部分直接代入并用双曲函数的求导法则验证。由 $integral_(-infinity)^infinity op("sech")^2 z dif z = 2$ 可算出孤子的质量 $frac(24 beta kappa, alpha)$、$L^2$ 范数平方 $frac(192 beta^2 kappa^3, alpha^2)$ 与 Hamilton 量 $-frac(1152 beta^3 kappa^5, 5 alpha^2)$。]

对数 Laplace 算子的符号 $psi_(ln)(xi) = 2 ln (2 pi norm(xi))$ 是偶函数，在 $E without {0}$ 上连续且 Borel 可测，满足伸缩律 $psi_(ln)(c xi) = psi_(ln)(xi) + 2 ln abs(c)$，其零点恰为 $norm(xi) = (2 pi)^(-1)$，并在非平凡空间上取遍 $bb(R)$；它是 $(2 pi norm(xi))^(2 s)$ 在 $s = 0$ 处的生成元，且在有界集上局部平方可积。

#definition[对数 Laplace 算子][
设 $E$ 为有限维实内积空间。在 $L^2(E, bb(C))$ 上取定义域 $lr(\{ u | psi_(ln) dot cal(F) u in L^2(E, bb(C)) \})$，并令 $cal(F)(ln(-Delta) u) = psi_(ln) dot cal(F) u$；在实值情形取复化的原像，得到 $L^2(E, bb(R))$ 上的极大实实现 $ln(-Delta)_bb(R)$。
]

#theorem[自伴性与谱][
$ln(-Delta)$ 是 $L^2(E, bb(C))$ 上定义域稠密的自伴闭算子，定义域包含全体 Schwartz 函数；实实现 $ln(-Delta)_bb(R)$ 是闭对称算子。若 $E$ 非平凡，则 $ln(-Delta)$ 的谱与 Fredholm 本质谱均为整条实轴，点谱为空。
]
#proof[算子是极大乘法算子经酉 Fourier 变换的共轭，自伴性与闭性由此继承；符号的本质值域为 $bb(R)$，而其水平集为零测集，故结论成立。]

卷积一侧，$G in L^1(E, bb(R))$ 给出 $L^2$ 上的有界算子 $phi mapsto G * phi$，其算子范数不超过 $norm(G)_(L^1)$，并在 Fourier 变换下化为乘以 $hat(G)$；满足 $m(-xi) = overline(m(xi))$ 的乘子保持实值性。共振球商 $hat(G)(p) / ln(norm(p) / e^a)$ 在 $norm(p) = e^a$ 处有奇性：差高斯核的变换为 $e^(-norm(p)^2 / 2) - e^(-3 e^(2a) / 8) e^(-norm(p)^2 / 8)$，恰在该球面上消失，相应的商在匹配半径 $a$ 处有限，而在失配半径处 $L^infinity$ 范数无穷。

#theorem[Logistic 椭圆方程正解的唯一性][
设 $Omega subset bb(R)^n$ 为有界开 $C^1$ Gauss–Green 区域，$d > 0$，$b > 0$，$m in C(overline(Omega))$。则 $-d Delta psi = m psi - b psi^2$ 的 Dirichlet 问题至多有一个 $C^2$ 正解。
]
#proof[令 $u_i = psi_i + epsilon$，$phi_i = u_i - u_j^2 / u_i$。正则化 Picone 恒等式把梯度项与反应项的配对化为非正，余项被 $2 (psi_1 - psi_2)^2$ 一致控制，令 $epsilon -> 0^+$ 即得 $psi_1 = psi_2$。]

一维区间与周期圆周上，非平凡非负解同样唯一，常值稳态满足 $b C = a$；但方程 $-psi'' = psi - psi^2$ 有非常值周期解，取 $1 - psi$ 即得 $b = -1$ 时正解不唯一的反例。

柱坐标 $x = (r cos phi, r sin phi, z)$ 给出正交规范标架，立体圆环 $lr(\{ y | R_1 <= rho(y) <= R_2, Z_1 <= y_2 <= Z_2 \})$ 紧，体积为 $pi (R_2^2 - R_1^2)(Z_2 - Z_1)$。以弦距 $d = sqrt(r^2 + R^2 - 2 r R cos phi + zeta^2)$ 构造的对数核 $integral_0^(2 pi) ln (r - R cos phi + d) cos phi dif phi$ 关于 $phi$ 光滑，并可把子午截面上的二重积分化为四角交错和。

#theorem[厚圆环电流的磁场][
设电流环的子午截面为 $lr([R_1, R_2]) times lr([Z_1, Z_2])$，$0 < R_1 < R_2$，$Z_1 < Z_2$，总电流为 $I$，电流密度 $J_phi(r) = I / (r (Z_2 - Z_1) ln (R_2 / R_1))$。记 $A_phi(R, Z)$ 为 Biot–Savart 矢势的方位分量，$B_R, B_Z$ 为磁感应强度的径向与轴向分量，则在中心孔 $abs(R) < R_1$ 内
$ B_R = -partial_Z A_phi, quad B_Z = frac(1, R) partial_R (R A_phi) quad (R != 0) $，
且 $B_R$ 可化为对数核四角交错和的方位积分；轴上 $B_R$ 恒为零，$B_Z(0, Z)$ 有闭式表达，并在 $mu_0 I > 0$ 时严格为正。
]
#proof[三重积分先对 $r$ 与 $z$ 用微积分基本定理，再对 $phi$ 分部积分；$(M+1)$ 点 Gauss–Legendre 求积在轴上精确，在 $0 <= R < R_1$ 上以 $2M+2$ 阶误差收敛到 $B_R$。]
