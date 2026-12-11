== 伽马分布族与高斯分布族的精细结构

形状–尺度伽马分布是本节的基础对象。设 $a>0$、$r>0$，记 $"Gamma"(a, r)$ 为 $(0, infinity)$ 上密度为 $frac(r^a, Gamma(a)) x^(a-1) e^(-r x)$ 的概率测度；形状–尺度参数 $(k, theta)$ 对应 $a=k$、$r=theta^(-1)$，指数分布是 $a=1$ 的特例。伽马密度的尾部比任何多项式衰减都快，而峰值附近的集中程度由形状参数控制。

#definition[指数幂矩][设 $a>0$、$r>0$。对实数 $q$、$tau$，函数 $x |-> x^q e^(-tau x)$ 关于 $"Gamma"(a, r)$ 可积，当且仅当 $-a<q$ 且 $-r<tau$；此时
$ integral x^q e^(-tau x) dif "Gamma"(a, r) = frac(r^a Gamma(a+q), Gamma(a) (r+tau)^(a+q)). $]

#proof[可积性由被积函数在 $0$ 与 $infinity$ 两端的渐近行为决定，边界 $q=-a$ 与 $tau=-r$ 处积分发散；公式由代换 $x |-> (r+tau) x$ 与伽马函数的定义得到。]

对数矩同样有封闭形式。若 $psi$ 为 digamma 函数，则 $integral (log x)^2 dif "Gamma"(a, r) = (psi(a) - log r)^2 + psi^((1))(a)$，因而 $log X$ 的方差恰为 $psi^((1))(a)$；结合形状平移 $a |-> a+k$ 的倾斜恒等式，可得中心化 Fisher 得分的协方差。

#proposition[对数矩与得分协方差][设 $a>0$、$r>0$。则
$ integral (x - a/r) (log x - psi(a) + log r) dif "Gamma"(a, r) = 1/r. $]

独立伽马随机变量的和仍留在同一族内：有限或可数个独立伽马分布的卷积仍是伽马卷积，其拉普拉斯变换为各因子的乘积，正阶累积量逐项相加。按恒等函数作尺寸偏置时，$"Gamma"(a, r)$ 变为 $"Gamma"(a, r) * "Gamma"(1, r)$；而以伽马先验与指数似然作共轭更新时，后验只是把参数换成 $(a+1, r+t)$，预测分布是广义 Pareto 分布。实际计算中常以两矩匹配代替精确卷积：取形状 $mu^2/sigma^2$、尺度 $sigma^2/mu$，所得伽马分布的均值与方差恰为 $mu$ 与 $sigma^2$。

#lemma[尾部衰减与区间反集中][设 $a>0$、$r>0$。则对任意 $c>0$ 存在 $C>0$，使 $R>=1$ 时 $"Gamma"(a, r)({x | R < abs(x)}) <= C R^(-c)$；又存在 $C'>0$，使任意 $0<=u<=v$ 都有 $"Gamma"(a, r)([u, v]) <= C' (v-u)^(min(1, a))$。]

#proof[上尾的 Chernoff 界给出指数衰减，因而弱化为任意多项式阶；区间界由密度在 $0$ 附近的奇性与在正半轴上的有界性分别估计，指数 $min(1, a)$ 是尖锐的。]

两个独立标准伽马变量 $X$、$Y$（形状分别为 $a$、$b$）之积的密度可由修正 Bessel 函数写出：在 $x>0$ 处为
$ frac(2 x^((a+b)/2 - 1) "K"_(a-b)(2 sqrt(x)), Gamma(a) Gamma(b)), $
实幂 $x^q$ 可积当且仅当 $q > -min(a, b)$；当 $a -> infinity$ 时，$a X Y$ 的分布函数趋于 $"Gamma"(b, 1)$ 的分布函数。同一类的 Gamma–Gamma 分布（两个单位均值伽马变量之积）则由 Mellin 变换给出全部矩。

转向高斯分布。设 $mu in bb(R)^d$，$S$ 为半正定矩阵，记 $"N"(mu, S)$ 为相应的多元高斯测度，$phi_(mu, S)$ 为其密度。独立高斯向量之和的均值与协方差分别相加，可数乘积的等价性则由方差序列的平方可和性决定。中心高斯测度几乎必然落在 $S$ 的值域上，其期望泛函在正半定锥上对连续且多项式有界的函数连续。二次型 $chevron.l x, Theta x chevron.r$ 在 $"N"(0, S)$ 下的分布是按 $sqrt(S) Theta sqrt(S)$ 的特征值加权的卡方分布，其 $n$ 阶累积量为 $2^(n-1) (n-1)! op("tr")((Theta S)^n)$。对正定协方差，密度在整个空间上全局 Lipschitz。

#theorem[高斯似然比的有界性][设 $S$、$hat(S)$ 正定。密度之比 $L(delta) = frac(phi_(mu, S)(delta), phi_(hat(mu), hat(S))(delta))$ 在 $bb(R)^d$ 上有上界，当且仅当 $S^(-1) - hat(S)^(-1)$ 半正定；当该差正定时，最大值在
$ delta_0 = (S^(-1) - hat(S)^(-1))^(-1) (S^(-1) mu - hat(S)^(-1) hat(mu)) $
处唯一取得，均值相同的情形下其值为 $sqrt(frac(op("det") hat(S), op("det") S))$。]

#proof[两个非退化高斯密度互相绝对连续；平方配方把 $log L$ 写成常数项减去一个以 $S^(-1) - hat(S)^(-1)$ 为矩阵的二次型，故其上界恰由该矩阵的半正定性决定，正定情形下最大值在配方中心处取得。]

联合高斯变量的条件结构同样是线性的：即使预测变量的协方差矩阵奇异，正规方程也有解，回归残差与预测向量独立，条件期望等于线性预测，条件方差等于残差的无条件方差。标准高斯测度下，两个单位向量的符号相关为 $frac(2, pi) op("arcsin") chevron.l x, x' chevron.r$，由此得到 Grothendieck 恒等式。Stein 型恒等式给出例如
$ integral U V cos Z dif P = ("Cov"(U, V) - "Cov"(U, Z) "Cov"(V, Z)) e^(-"Var"(Z)/2). $
标准高斯的逆 Mills 比 $lambda(z) = phi(z)/(1-Phi(z))$ 满足 $lambda'(z) = lambda(z)(lambda(z) - z)$，并给出截断正态的条件期望 $mu + sigma lambda((c-mu)/sigma)$。

#theorem[Kakutani 二分法与 Feldman–Hájek 定理][设 $lambda_n>0$。可数乘积测度 $product_n "N"(0, lambda_n)$ 与标准高斯乘积测度等价，当且仅当 $sum_n (lambda_n - 1)^2 < infinity$；否则二者互相奇异。更一般地，可分实 Hilbert 空间上两个协方差算子单射的中心高斯测度要么等价、要么互相奇异；在共同的正交基下对角化后，其判据化为上述平方可和条件。]

#proof[一元情形的 Hellinger 亲和度有显式表达式并可按 $1 - O((lambda-1)^2)$ 估计，乘积测度的等价性由亲和度乘积的收敛与否决定；一般情形经协方差算子的谱分解化为一元乘积。]

#remark[其他分布族][同一框架还处理了：单位球面上的 Fisher–Bingham 分布，其归一化常数在矩阵参数平移 $A |-> A + c I$ 下按 $e^(-c)$ 缩放而分布本身不变；四参数 Beta 分布，其偏度与超额峰度可反解出形状参数与支撑端点；形状–尺度 Fréchet 分布，在四次幂律尾下有双侧界 $frac(c, 2) t^(-4) <= mu({x | t <= abs(x)}) <= 2 c t^(-4)$ 与截断高阶矩的对数界；广义 beta-prime 分布，其实幂矩可积当且仅当 $-alpha p < r < beta p$；以及广义伽马卷积类，即有限伽马卷积的弱闭包，其成员由拉普拉斯指数的 Thorin–Bernstein 性质刻画。]
