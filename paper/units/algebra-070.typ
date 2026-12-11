== 量子代数、椭圆动力学 R 矩阵与可积模型

设 $R$ 为交换半环，$Q=(q_(i j))$ 为 $n$ 阶参数矩阵。量子仿射空间 $cal(O)_Q$ 以有序单项式 $e_alpha$ 为基，乘法由
$ e_alpha e_beta = product_(i<j) q_(i j)^(alpha_j beta_i) e_(alpha+beta) $
给出。若 $Q$ 乘法反对称，即 $q_(i i)=1$ 且 $q_(i j)q_(j i)=1$，则坐标满足 $x_j x_i=q_(i j)x_i x_j$；有序单项式给出 PBW 分解和泛性质，总次数给出 $bb(N)$ 分次，全 $1$ 参数恢复多项式代数。再取 $q in R^times$，量子环面以 Laurent 单项式 $e_(a,b)=x^a y^b$ 为基，并令
$ e_(a,b)e_(c,d)=q^(b c)e_(a+c,b+d). $
所有单项式均可逆，$deg e_(a,b)=a-b$ 给出 $bb(Z)$ 分次，常数项是对称迹。

#definition[奇 Riemann theta 函数与椭圆 R 矩阵][设 $K$ 为交换环。函数 $theta:K->K$ 称为奇 Riemann theta 函数，若 $theta(0)=0$、$theta(-u)=-theta(u)$，并满足 Riemann 三项加法恒等式。对 $epsilon in lr(\{1,-1\})$，令
$ B_epsilon(u,t)=frac(theta(u)theta(t+epsilon),theta(u+1)theta(t)), quad C(u,t)=frac(theta(1)theta(t+u),theta(u+1)theta(t)). $
对称 JMO 辫子矩阵 $R^"br"_epsilon(u,s)$ 的作用为
$ R^"br"_epsilon(u,s)(e_i times.o e_j)=cases(e_i times.o e_j & "若" i=j, C(u,s_j-s_i)e_i times.o e_j+B_epsilon(u,s_i-s_j)e_j times.o e_i & "若" i!=j). $
按有序指标取归一化 Boltzmann 权所得的矩阵记为 $overline(R)(u,s)$。]

#definition[反射方程代数][设 $R_0$ 为交换环，$q in R_0^times$，$A$ 为结合 $R_0$-代数。Drinfeld Hecke 矩阵为
$ R=sum_(i<j)(q-q^(-1))E_(i i) times.o E_(j j)+sum_(i,j)q^(delta_(i j))E_(i j) times.o E_(j i). $
对 $A$ 上的 $n$ 阶矩阵 $L$，令 $L_1=L times.o I$；若
$ R L_1 R L_1=L_1 R L_1 R, $
则称 $L$ 为反射矩阵。普适反射方程代数 $cal(A)(R,n)$ 是由矩阵元 $l_(i j)$ 生成的自由结合代数对上述逐项关系的商。]

在 $n$ 重张量空间取最高 $q$-外向量
$ omega_n=sum_(sigma in S_n)(-q)^(op("ell")(sigma)) times.o.big_(k=1)^n e_(sigma(k)). $
以相邻 Hecke 算子递推 $L_(overline(k+1))=R_(k,k+1)L_(overline(k))R_(k,k+1)^(-1)$，所得有序辫子乘积作用于 $omega_n$ 后取恒等多指标处的分量，再乘 $q^(-n(n-1))$，定义 $op("det")_q(L)$。对任意子集及方阵族，分别以自由代数商定义普适非交换局部化与 Cohn 矩阵局部化；应用于 $cal(A)(R,n)$ 即得到局部化反射方程代数。

设 $iota$ 为有限指标集。多重 $frak("sl")_2$ 的泛包络代数可递归分解为张量积，第 $j$ 个站点的生成元满足
$ [S_j^z,S_j^+]=S_j^+, quad [S_j^z,S_j^-]=-S_j^-, quad [S_j^+,S_j^-]=2S_j^z, $
不同站点的生成元两两交换。非齐次 Gaudin Lax 矩阵 $cal(T)(u)$ 的代表元为
$ cal(T)_(11)(u)=alpha+sum_j frac(2u^2,u^2-epsilon_j^2)S_j^z, quad cal(T)_(12)(u)=u beta+sum_j frac(2u epsilon_j,u^2-epsilon_j^2)S_j^+. $
代数转移矩阵为 $tau(u)=sum_(a=1)^2 sum_(b=1)^2 cal(T)_(a,b)(u)cal(T)_(b,a)(u)$。

在普适 Laurent 环 $bb(Z)[T,T^(-1)]$ 中记量子整数为 $[r]_v$，并考虑其在域参数 $q$ 下的对称模型及环参数 $delta$ 下的 Chebyshev 模型。量子阶乘的商给出高斯二项式；对称量子 Catalan 数定义为
$ C_n(v)=T^n mat(delim: "[", 2 n; n)_v-T^(n+1)mat(delim: "[", 2 n; n+1)_v. $
量子阶数是使相应量子整数消失的最小正整数，不存在时取无穷。

#theorem[椭圆 R 矩阵的恒等式与性质][在任意域上，三项加法公式给出
$ theta(u+v)theta(u-v)theta(w)^2=theta(u+w)theta(u-w)theta(v)^2-theta(u)^2theta(v+w)theta(v-w), $
且四项 Fay 恒等式在特征 $2$ 下仍然成立。对任意奇 theta 函数及 $epsilon in lr(\{1,-1\})$，$R^"br"_epsilon$ 满足辫子型动力学 Yang–Baxter 方程，冰规则算子的三重张量嵌入保持颜色多重集。归一化矩阵满足冰规则、权守恒和平移不变性；在有关 theta 因子非零时，
$ overline(R)(0,s)=P, quad overline(R)(u,s)overline(R)^(21)(-u,s)=I, $
且无条件地有 $overline(R)(u,s)^T=overline(R)(u,-s)$。]

#proof[将三重张量空间按颜色多重集分解，冰规则把每个纤维化为二色或三色标量恒等式，再分别使用 Fay 与 Weierstrass 公式。初始条件、权守恒和酉性由 Boltzmann 权直接计算。]

#theorem[Gaudin 模型的可积性][Skrypnyk–Links 非反对称经典 $r$ 矩阵满足修正经典 Yang–Baxter 方程，并与边界矩阵 $cal(J)(u)$ 线性相容。Lax 矩阵满足
$ [cal(T)_1(u),cal(T)_2(v)]=[cal(T)_2(v),r_(12)(u,v)]-[cal(T)_1(u),r_(21)(v,u)]. $
由代数转移矩阵的系数得到的 Gaudin Hamilton 量两两交换。]

#proof[将 Lax 交换关系与 $r$ 矩阵的修正经典 Yang–Baxter 方程组合，边界项在转移矩阵的相应系数中相消，从而得到 Hamilton 量的交换性。]

#theorem[量子整数、高斯二项式与 Catalan 数][对域上的对称模型，恒有
$ [r]_{-q}=-(-1)^r[r]_q, quad [a b]_q=[a]_q[b]_(q^a), $
以及 d'Ocagne 恒等式和 Clebsch–Gordan 乘积公式
$ [a]_q[b+c]_q-[b]_q[a+c]_q=[a-b]_q[c]_q, quad [m]_q[r]_q=sum_(k=0)^(m-1)[r-m+1+2k]_q. $
Chebyshev 模型满足 Cassini 恒等式及强整除关系
$ chevron.l [m]_delta,[n]_delta chevron.r=chevron.l [op("gcd")(m,n)]_delta chevron.r. $
若量子阶数为 $ell$，则 $[n]_delta=0$ 当且仅当 $ell divides n$。普适高斯二项式的系数非负且回文，其支集满足 $abs(m)<=k(n-k)$，并具有 Kummer 分圆分解；根单位处的消失由余数进位条件刻画。量子 Catalan 数满足
$ [n+1]_v C_n(v)=mat(delim: "[", 2 n; n)_v, $
在 $T$ 与 $T^(-1)$ 互换下不变，属于 $bb(Z)[T+T^(-1)]$，并在 $T=1$ 时恢复经典 Catalan 数。]

#proof[先在普适 Laurent 环中证明代数恒等式、三角正交关系和分圆分解，再作参数特化。高斯二项式反演给出 Catalan 吸收式，根单位判据则由分圆因子的重数直接得到。]

#theorem[反射方程代数的结构][Drinfeld 矩阵满足
$ R^2=(q-q^(-1))R+I, quad R_(12)R_(23)R_(12)=R_(23)R_(12)R_(23). $
生成矩阵满足反射方程，并给出 $cal(A)(R,n)$ 的泛性质。若可逆矩阵 $T$ 满足 RTT 关系，且反射矩阵 $K$ 的元素与 $T,T^(-1)$ 的元素交换，则 $T K T^(-1)$ 仍为反射矩阵。二阶与三阶情形中，Pyatov 的 $6$ 条与 $36$ 条有序直化关系分别等价于反射方程。标量局部化与 Cohn 矩阵局部化均保持相应泛性质和中心元，局部化后的生成矩阵仍满足反射方程。辫子外行列式具有函子性，$op("det")_q(I)=q^(-n(n-1))$，并在 $n=0,1,2,3$ 时位于普适代数的中心；特别地，
$ op("det")_q(L)=L_(00)L_(11)-L_(01)L_(10)-(q-q^(-1))q^(-1)L_(00)^2 quad (n=2). $]

#proof[Hecke 关系直接给出辫子关系；RTT 共变性由代入反射关系验证，局部化结论来自泛性质。PBW 等价性由逐项直化得到，而最高 $q$-外向量是相邻 Hecke 算子的共同特征向量，由此推出辫子行列式的中心性。]

例如，恒等函数以及实、复正弦函数都是奇 Riemann theta 函数，而 $u mapsto u^3$ 在 $bb(Q)$ 上不满足加法恒等式。参数 $q=-1$ 的量子环面非交换。量子环面还给出具有可逆矩阵元的二阶、三阶反射矩阵表示；对二阶生成元 $l_(01)$ 作局部化所得代数非平凡。在 $q=i$ 时，高斯二项式满足 $mat(delim: "[", 4; 2)_i=2$、$mat(delim: "[", 4; 1)_i=0$，且 $C_2(i)=-2$。
