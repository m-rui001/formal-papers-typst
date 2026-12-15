== 虚轴酉有理逼近与截断分层 B 样条

=== 虚轴酉有理逼近

对复多项式 $P(z)=sum_k a_k z^k$，定义其伴随多项式 $P^*(z)=overline(P(-overline(z)))$。设 $r=P/Q$ 为既约有理函数，其中 $P,Q in bb(C)[z]$。若 $|r(i x)|=1$ 对所有 $x in bb(R)$ 成立，则称 $r$ 在虚轴上酉；等价地，$P P^*=Q Q^*$。

#definition[虚轴酉有理函数][
记 $cal(U)_n$ 为全体次数不超过 $(n,n)$ 的虚轴酉有理函数，即既约分子、分母次数均不超过 $n$ 且 $|r(i x)|=1$ 的 $r$。若 $r$ 可写成分母分子次数均不超过 $n-k$ 的有理函数且 $k>0$，则称它退化；否则称为非退化。对称性条件指 $r(-z)r(z)=1$。
]

任意两个次数不超过 $(n,n)$ 的有理函数若在虚轴上 $2n+1$ 个非极点处相等，则必相同；因而在这些点插值 $e^(i omega x)$ 的有理函数自动属于 $cal(U)_n$。有限虚轴 Blaschke 因子 $(z+a-i c)\/ slash (a+i c-z)$ 的乘积给出 $cal(U)_n$ 中的元素。另一方面，任一虚轴酉有理函数具有 Cayley 实多项式表示 $r(z)=e^(i theta)P(z)/P^*(z)$，且次数受限 Bézout 方程 $A V-B U=Q$ 保证其 Cayley 参数附近存在保持次数的扰动。

令
$ Delta_omega(r)=sup_(x in [-1,1]) abs(r(i x)-e^(i omega x)). $
再令 $phi_r(t)=op("Re")(-i (dif r(i t))\/ slash (dif t)\/ slash r(i t))$，并定义规范相位
$ g_r(x)=op("arg") r(0)+integral_0^x phi_r(t) dif t . $

#theorem[酉有理逼近的基本定理][
若 $0 <= omega < (n+1)pi$，则存在 $r in cal(U)_n$ 使 $Delta_omega(r)<2$。当 $Delta_omega(r)<2$ 时，$g_r$ 是唯一满足
$ r(i x)=e^(i g(x)), quad abs(g(x)-omega x)<pi $
的连续函数，并且
$ g_r(x)-omega x=op("arg")(r(i x)e^(-i omega x)), quad abs(r(i x)-e^(i omega x))=2 sin(abs(g_r(x)-omega x)\/ slash 2) . $
令 $E_n(omega)=inf_(r in cal(U)_n) Delta_omega(r)$。对任意实数 $omega$，此下确界可达到；当 $omega != 0$ 时它严格为正，并对 $omega>=0$ 单调不减。若 $0<omega<(n+1)pi$，极小元唯一、非退化且对称，其特征是相位误差 $g_r(x)-omega x$ 在 $[-1,1]$ 中至少 $2n+2$ 个递次点上取等幅交替值。
]

#proof[
关键在紧性与等振荡变分。将分子分母归一化后，在虚轴单位圆上的紧区间内避开极点并取系数有界的子列，即得 $cal(U)_n$ 中的收敛子列，故 $E_n$ 可达到；若误差为零，则有理函数在区间上等于指数函数，除 $omega=0$ 外与指数的超越性矛盾。若极小元缺乏 $2n+2$ 个等幅交替的相位点，沿 Bézout 方程给出的保次数 Cayley 扰动方向作无穷小调整，可使最大相位误差下降；反过来，交替点使任意竞争者的相位误差不可能处处更小，再由正弦半角公式得到唯一性。将 $x$ 换成 $-x$ 仍得极小元，故对称性成立。
]

=== 截断分层 B 样条

设 $p$ 为次数向量，由简单开结点向量 $k_0$ 出发逐层作二进中点细分，得到 $k_0,k_1,dots,k_L$。第 $ell$ 层张量积 B 样条记为 $B_(ell,j)$，其闭支撑为
$ product_(i=1)^m [k_(ell,i)(j_i), k_(ell,i)(j_i+p_i+1)] . $
取嵌套闭子域 $Omega_0 supset.eq Omega_1 supset.eq dots supset.eq Omega_L$。

#definition[截断分层 B 样条][
当 $ell<L$ 时选取满足支撑含于 $Omega_ell$ 而不含于 $Omega_(ell+1)$ 的 $B_(ell,j)$；在最细层 $L$ 则选取支撑含于 $Omega_L$ 者。将粗层样条按细一层 B 样条基展开，删去支撑完全落入细化子域的那些系数，并逐层重复至第 $L$ 层，所得函数记为 $T_(L,(ell,j))$，称为截断分层 B 样条。
]

#theorem[分层基的全局性质][
若各 $Omega_ell$ 均为闭集且相互嵌套，并覆盖底层的闭张量积盒，则选出的 $T_(L,(ell,j))$ 在开张量积盒上线性无关，在相应的半开盒上构成单位分解；每个函数非负，支撑含于其粗层种子的闭支撑内，且积分严格为正。最细层 $L$ 的截断样条就是普通张量积 B 样条；一般层上它不超过未截断的种子样条，并在 $Omega_(ell+1)$ 外与之恒等。
]

#theorem[保质量拟插值][
记 $B$ 为开张量积盒，并对每个选中的指标定义
$ a_(ell,j)(g)=(integral_B T_(L,(ell,j))(x)g(x) dif x)\/ slash (integral_B T_(L,(ell,j))(x) dif x), quad Q g(x)=sum_(ell,j) a_(ell,j)(g)T_(L,(ell,j))(x) . $
则 $Q$ 精确重构常数，且对开盒上任意可积函数 $g$ 保持总质量：
$ integral_B Q g(x) dif x = integral_B g(x) dif x . $
]

截断不可省略，嵌套也不可省略。在 $[0,1]$ 上取 $p=1$、$m_0=5$、$Omega_1=[0,1\/ slash 2]$ 的二层线性例子，不截断时 $x_0=1\/ slash 4$ 处各支之和为 $3\/ slash 2$；若改取 $Omega_0=[0,1\/ slash 2]$、$Omega_1=[1\/ slash 2,1]$，则该点之和至多为 $1\/ slash 2$，两者都破坏单位分解。
