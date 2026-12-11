== 一般 $beta$ 随机 Airy 算子的谱与 Tracy–Widom $beta$ 分布的尾部

设 $u$ 是 $[0, infinity)$ 上的绝对连续函数，并且 $u$、$u'$ 都平方可积、$integral_0^infinity x u(x)^2 dif x < infinity$。这样的函数构成 Airy 型形式空间 $L^*$，其范数由
$ norm(u)^2 = norm(u')^2 + norm(u)^2 + integral_0^infinity x u(x)^2 dif x $
给出。若存在 $L >= 0$ 使 $u$ 在 $[L, infinity)$ 上恒为零，则称 $u$ 是紧支撑的；紧支撑元构成子空间 $L_c^*$，它在 $L^*$ 中稠密，而且对任意有限个 $L^2$ 函数 $h_1, dots, h_r$，$L_c^*$ 中与它们都正交的元素在 $L^*$ 的相应正交子空间中仍然稠密。这一稠密性使得所有变分问题都可以先在紧支撑元上求解再取极限。记 $J u$ 为 $u$ 作为 $L^2$ 函数的代表。

称噪声 $B$ 是可容许的，若它的移动平均分解给出的两部分满足通常的局部平方可积与振荡控制；记其振荡常数为 $C$。可容许性在乘以常数时振荡常数按绝对值缩放，在加上常数时保持不变，并且只依赖于 $B$ 在 $[0, infinity)$ 上的取值。

#definition[一般 $beta$ 的随机 Airy 型][设 $beta > 0$，$B$ 为可容许噪声。在 $L^*$ 上定义对称双线性型 $H_beta(B)$，它形式上对应于算子
$ -frac(dif^2, dif x^2) + x + 2 beta^(-1/2) B'(x). $
它连续，且满足 $ abs(H_beta(B)(u, v)) <= (1 + 6 C beta^(-1/2)) norm(u) norm(v) $。]

#theorem[Gårding 不等式][设 $beta > 0$，$B$ 为振荡常数为 $C$ 的可容许噪声。则对一切 $u in L^*$，
$ frac(1, 2) norm(u)^2 <= H_beta(B)(u, u) + lr((1 + frac(4 C^2, beta) + frac(64 C^4, beta^2))) norm(J u)^2. $]
#proof[将噪声型分解为局部平均部分与振荡部分，对紧支撑元作分部积分，再用 Cauchy–Schwarz 不等式控制振荡项；稠密性给出一般情形。]

更精细地，把 $H_beta(B)(u,u)$ 分解为带权 $delta$ 的 Airy 能量积分与 $(1-delta) integral_0^infinity x u(x)^2 dif x$ 两部分，则前者有只依赖 $beta$、$C$、$delta$ 的下界。这一分解是后面尾部估计的主要工具。

形式空间上的另一个基本工具是一维 Sz.-Nagy 插值不等式。它先在紧区间上对端点处为零的绝对连续函数成立：若 $v(b)=0$，则
$ lr((integral_a^b v(x)^4 dif x))^2 <= frac(1, 3) lr((integral_a^b v(x)^2 dif x))^3 integral_a^b v'(x)^2 dif x, $
并且逐点地有 $v(x)^2 <= norm(v)_2 norm(v')_2$。利用 $L_c^*$ 的稠密性，这两条不等式提升到整个 $L^*$。

#theorem[整体插值与 Keller 势界][对一切 $u in L^*$，
$ integral_0^infinity u(x)^4 dif x <= 3^(-1/2) norm(J u)^3 norm(u'). $
此外，若势 $W$ 的负部平方可积，且存在非零的 $v in L^*$ 使 $W v^2$ 可积并满足相应的 Rayleigh 能量上界，则动能与势能之和有只依赖该上界的下界；这一条件并非空条件，例如支在 $[0,1]$ 上的分段线性帐篷函数与常负势阱即可满足。]
#proof[紧区间情形由基本微积分恒等式与 Hölder 不等式得到，逐点界给出四次的可积性与连续性；Keller 界由插值不等式与 $L^2$ 势能估计推出。]

#definition[变分谱][记 $Lambda_r^beta(B)$ 为 $H_beta(B)$ 的第 $r$ 个变分特征值（从 $0$ 起按非降次序排列），即
$ Lambda_r^beta(B) = inf_(V subset.eq L_c^*, dim V = r+1) sup_(u in V, u != 0) frac(H_beta(B)(u, u), norm(J u)^2). $
当 $B$ 可容许时，$Lambda_r^beta(B)$ 是有限实数，并随 $r$ 单调非降且趋于 $+infinity$；若两个型逐点可比，则相应的全部特征值逐点可比；把 $B$ 换成 $B + c_0$ 不改变任何特征值。]

#theorem[紧支撑的 Courant–Fischer 刻画][对每个 $r$，
$ Lambda_r^beta(B) = sup_(h_1, dots, h_r) inf_(u in L_c^*, u perp h_1, dots, h_r, u != 0) frac(H_beta(B)(u, u), norm(J u)^2), $
其中上确界取遍 $r$ 个 $L^2$ 函数。特别地，基态特征值 $Lambda_0^beta(B)$ 等于 Rayleigh 商在 $L^* without lr(\{0\})$ 上的下确界，也等于在 $L^2$ 范数为 $1$ 的紧支撑元上的下确界。]
#proof[由紧支撑正交稠密性把无穷维极小极大问题化为有限余维子空间上的问题，再对有限维子空间应用经典的 Courant–Fischer 论证。]

当 $B$ 取标准布朗运动的样本轨道时，$B$ 几乎必然可容许，并且 $-Lambda_r^beta(B)$ 的联合分布与具体布朗运动的取法无关。由此定义 $op("TW")_beta$ 为 $-Lambda_0^beta(B)$ 的分布律；对每个 $beta$，它是 $bb(R)$ 上的 Borel 概率测度。

#theorem[尾部的精确渐近][设 $beta > 0$。则 $op("TW")_beta$ 没有原子，其分布函数连续，并且两侧尾部对一切 $a in bb(R)$ 都严格为正。进一步，
$ lim_(a -> infinity) a^(-3) log op("TW")_beta((-infinity, -a)) = -frac(beta, 24), $
$ lim_(a -> infinity) a^(-3/2) log op("TW")_beta((a, infinity)) = -frac(2 beta, 3). $]
#proof[左尾下界与右尾下界分别由 Wiener 测度下的 Cameron–Martin 分段线性平移和带权 $delta$ 的 Gårding 估计得到；与之匹配的上界来自变分刻画与插值估计，两侧相合即得极限。闭区间与实数幂的变体相同。]

在确定性的情形，$H_beta(B)$ 退化为广义 Airy 型 $A_(a,b)(u,v) = a lr(chevron.l u', v' chevron.r) + b integral_0^infinity x u(x) v(x) dif x$，其正性由系数 $a$、$b$ 判别；空间伸缩 $(S_s f)(y) = f(y/s)$ 是 $L^*$ 上的连续线性同构，并把可容许噪声映为可容许噪声，从而给出随机 Airy 型之间的 Loewner 比较。
