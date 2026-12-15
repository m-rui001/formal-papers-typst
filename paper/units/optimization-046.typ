== 分式规划的参数化残差、对偶变换与割平面

设 $S$ 为可行集，$f,g:S->bb(R)$ 且 $g>0$。定义比值 $R(x)=f(x)/g(x)$，参数残差与值函数
$ F(q,x)=f(x)-q g(x), quad Phi(q)=op("sup")_(x in S) F(q,x). $
对有限指标集 $I$ 及正分母 $g_i$，令
$ phi(x)=op("min")_(i in I) frac(f_i(x),g_i(x)), quad r(lambda,x)=op("min")_(i in I) lr(f_i(x)-lambda g_i(x)), quad Psi(lambda)=op("sup")_(x in S) r(lambda,x). $
这些对象把单比值与多比值分式规划统一起来。

#theorem[Dinkelbach 最优性与收敛][
若 $x_"opt" in S$ 最大化 $R$ 且 $q_"opt"=R(x_"opt")$，则 $Phi(q_"opt")=F(q_"opt",x_"opt")=0$；反之，$x_"opt"$ 最大化 $R$ 当且仅当它最大化 $F(q_"opt",x)$。广义情形有 $x_"opt"$ 最大化 $phi$ 当且仅当 $Psi(phi(x_"opt"))=0$。若 $0<m<=g_i<=M$（$i in I$），则 $Psi$ 严格反单调且利普希茨常数为 $M$；取 $x_(k+1)$ 最大化 $r(lambda_k,x)$ 并令 $lambda_(k+1)=phi(x_(k+1))$，则
$ 0 <= lambda_"opt" - lambda_(k+1) <= lr(1 - frac(m,M)) thin (lambda_"opt" - lambda_k), $
从而 $lambda_k -> lambda_"opt"$。单比值情形相应有
$ 0 <= q_"opt" - q_k <= lr(1 - frac(g(x_"opt"),M))^k thin (q_"opt" - q_0). $
]

#proof[
将比较 $R(x)>=q$ 改写为 $F(q,x)>=0$，即得最优性判据。迭代中，$x_(k+1)$ 使 $F(q_k,x)$ 取最大，故 $F(q_k,x_(k+1))>=F(q_k,x_k)$，除以 $g(x_(k+1))$ 得 $q_(k+1)>=q_k$。再用 $g(x_"opt")<=M$ 估计残差，即得几何误差界。
]

#theorem[二次变换与对数对偶][
对 $a>=0$、$b>0$，二次变换
$ Q_(a,b)(y)=2 y sqrt(a)-b y^2 = frac(a,b)-b lr(y-frac(sqrt(a),b))^2 <= frac(a,b) $
在 $y=sqrt(a)/b$ 处唯一取等。复形式 $2 op("Re") lr(overline(beta) a)-B norm(beta)^2$ 在 $beta=a/B$ 处达到 $norm(a)^2/B$。因此有限个正分母比值之和可由辅助变量解耦，联合极大化与原比值极大化等价。对数形式
$ Lambda(a,b,gamma)=op("log") lr(1+gamma)-gamma+frac((1+gamma)a,a+b) <= op("log") lr(1+frac(a,b)) $
对 $gamma>-1$ 成立，并在 $gamma=a/b$ 处取等；与二次变换复合即得对数比值和的联合代理。沿块坐标更新辅助变量时目标单调不减，任意聚点满足比值条件与一阶驻点条件。
]

#theorem[Charnes–Cooper 变换][
设 $c,d:E->bb(R)$ 线性，目标为 $R(x)=(c(x)+alpha)/(d(x)+beta)$，可行集由 $x in K$、$A_i(x)<=b_i$ 及 $d(x)+beta>0$ 给出。映射
$ T(x)=lr((frac(x,d(x)+beta), frac(1,d(x)+beta))) $
与把 $(y,t)$ 送到 $y/t$ 的逆映射，在前述可行集与区域 $y in K$、$t>0$、$A_i(y)<=t b_i$、$d(y)+beta t=1$ 之间建立双射，并把原目标化为线性函数 $c(y)+alpha t$。若 $K$ 对正数乘法封闭，两者最优值相等。允许 $t>=0$ 即得齐次化可行集；其闭包由 $t=0$ 的射线控制，在凸性与闭性假设下保持下确界。
]

#theorem[双曲割平面与旋转二阶锥][
对 $a,b in bb(R)$ 及 $zeta,beta>=0$、$zeta beta>=1$，有
$ a b <= frac(1,2) lr(zeta a^2+beta b^2). $
当 $a,b>0$ 时，等号仅在 $(zeta,beta)=(b/a,a/b)$ 取得。该上界经交替极小化给出比值和目标值的单调下降；若一步无严格下降，则各分量的乘积与更新乘子均不变。以正参考点 $(zeta_0,beta_0)$ 生成的割
$ H(zeta,beta)=2-beta sqrt(frac(zeta_0,beta_0))-zeta sqrt(frac(beta_0,zeta_0)) $
在 $zeta,beta>=0$ 且 $zeta beta>=1$ 上非正，等号仅在径向投影 $(zeta_0,beta_0)/sqrt(zeta_0 beta_0)$ 处成立。不断加入被违反的割得到凸外逼近，其全体正参考割的交恰为 $lr(\{ zeta>=0 and beta>=0 | zeta beta>=1 \})$。该区域与 $u^2<=t$ 均可由旋转二阶锥表示；有限维 Lorentz 锥由 $sqrt(sum_j x_j^2)<=x_0$ 刻画。
]

#example[单变量商、混合生产率与广义瑞利商][
在 $x>=0$ 上取非负凹函数 $f$ 与正仿射函数 $a x+b$（$a,b>0$），则 $f/(a x+b)$ 拟凹。若 $f'$ 严格反单调且端点导数符号相反，则唯一驻点为全局最优；在闭区间上最优解是驻点向该区间的投影，导数符号二分法每步将包围区间长度减半。对反单调边际权重，离散混合生产率的最优前缀由交叉条件刻画；连续版本由驻点方程
$ f(p)=frac(integral_0^p f(x) dif x + W, p+m) $
给出，严格反单调时唯一。

有限维复空间中的广义瑞利商亦有闭式解：若 $A$ 自伴正定、$w=A^(-1)zeta$，则
$ frac(abs(B(g))^2, C(g)) <= op("Re") B(w), $
其中 $B(g)=chevron.l g, zeta chevron.r$、$C(g)=chevron.l g, A g chevron.r$，等号在单位方向 $w/norm(w)$ 处取得。把 $A$ 视为干扰加噪声协方差与其秩一扰动之和，应用 Sherman–Morrison 公式可知整体协方差方程的解与该解成比例，归一化后给出同一单位波束形成器。
]
