== 格点差分形式、弱 KAM 理论与奇异性辛约化

在 $bb(Z)^d$ 上，记沿第 $i$ 轴的平移为 $T_i$，并令 $Delta_i=T_i-1$，$nabla_i=1-T_i^{-1}$。离散 $1$-形式 $alpha=(alpha_i)$ 与斜对称离散 $2$-形式 $omega=(omega_(i j))$ 的外微分由
$ (d f)_i=Delta_i f,wide (d alpha)_(i j)=Delta_i alpha_j-Delta_j alpha_i $
给出；对 $2$-形式在单位 $3$-胞腔上的外微分取
$ (d omega)_(i j k)=Delta_i omega_(j k)+Delta_j omega_(k i)+Delta_k omega_(i j). $
若 $L:bb(R)^4-> bb(R)$，四角作用量写作 $L(u_(p q),u_(p+1,q),u_(p,q+1),u_(p+1,q+1))$，矩形格点作用量是其和。类似地，由三个平面四边形拉格朗日量构造可定向的单位立方体多形式作用量。

#definition[离散形式与格点作用量][
离散 $1$、$2$-形式分别赋予每一坐标方向及每一有序坐标方向对的格点函数，并满足 $omega_(j i)=-omega_(i j)$。矩形作用量为
$ S_(M,N)[u]=sum_(p=0)^(M-1)sum_(q=0)^(N-1)L(u_(p q),u_(p+1,q),u_(p,q+1),u_(p+1,q+1)); $
三维多形式作用量由三重平面拉格朗日量在相应六个面上的前向、后向差之和给出。
]

#theorem[离散 Stokes 公式与格点 Euler–Lagrange 方程][
对任意场 $f$ 及 $1$-形式 $alpha$，有 $d(d f)=0$ 与 $d(d alpha)=0$。在单位 $3$-胞腔上，$(d omega)_(i j k)$ 等于三对相对面的有向通量差；在长方体上求和时内部面两两抵消，只剩边界通量。扰动四边形作用量的一个顶点所得导数正是由四个相邻四边形处偏导组成的离散 Euler–Lagrange 表达式；扰动矩形格点的内点得到同一表达式。加上离散全散度不改变该表达式，而三维立方体闭合条件保证 $2$-形式的作用量在跨立方体形变下不变。
]

#proof[
前两式由差分的交换性与望远镜求和得到；面和抵消亦来自内部面方向相反而系数相同。作用量的变分只涉及与该顶点相邻的四边形，故导数逐项相加即得 Euler–Lagrange 方程；全散度的内部贡献相消。
]

设 $E$ 为实赋范空间，$L(q,v)$ 连续、下有界且在速度纤维上一致凸。其 Tonelli 对偶哈密顿量为
$ H(q,p)=op("sup")_(v in E)(p(v)-L(q,v)). $

#definition[后向 Lax–Oleinik 算子与黏性解][
对 $t>0$，Fathi 后向 Lax–Oleinik 算子定义为
$ (T_t^(-)u)(x)=op("inf")_(gamma)(u(gamma(0))+integral_0^t L(gamma(s),gamma'(s))dif s), $
其中下确界取遍满足 $gamma(t)=x$ 的分段 $C^1$ 曲线；$t<=0$ 时取 $T_t^(-)u=u$。称下有界的 $u$ 为临界值 $c$ 的后向弱 KAM 解，若 $T_t^(-)u+c t=u$ 对所有 $t>=0$ 成立。称 $u$ 为 $H(x,d u)=c$ 的黏性子解，若 $u-phi$ 在 $x_0$ 取局部极大时 $H(x_0,d phi(x_0))<=c$；在局部极小时反向不等式定义黏性超解；两者皆成立则为黏性解。
]

#theorem[半群性质、周期压缩与临界值唯一性][
$T_(t+s)^(-)=T_t^(-)circle T_s^(-)$，且 $T_t^(-)$ 保持逐点序、在一致范数下非扩张，并把函数平移常数 $k$ 变为平移 $k$。若 $L$ 关于位置具有整数周期性，则 $T_t^(-)$ 保持该周期性，且存在只依赖于 $L$ 的常数控制单位时间振荡。对 $0<theta<1$，算子 $w↦T_delta^(-)(theta w)$ 在有界函数空间上是 $theta$-压缩，因而存在唯一有界周期不动点。后向弱 KAM 解是上述方程的黏性子解；校准曲线给出对应的超解不等式；若两个弱 KAM 解的差有界，则其临界值相等。对动能拉格朗日量 $L(q,v)=frac(1,2)norm(v)^2$，线性势 $x↦chevron.l v_0,x chevron.r$ 是以 $frac(1,2)norm(v_0)^2$ 为临界值的全局黏性解，而范数函数不是该程函方程的全局黏性解。
]

#proof[
把分段曲线在中间时刻切开可得半群律。临界值比较直接来自非扩张性：将两解之差限制在固定时间内，常数项只能为零。黏性子解与超解不等式分别由弱 KAM 变分原理中的局部极值与校准曲线得到。
]

对 $N$ 体问题，取质量 $m_a$ 与质量内积 $chevron.l q,w chevron.r_M=sum_a m_a chevron.l q_a,w_a chevron.r$，势能为 $U(q)=sum_(a<b) m_a m_b slash norm(q_a-q_b)$，机械能为 $H(q,v)=frac(1,2)norm(v)_M^2-U(q)$。正规中心构型满足 $q$ 无碰撞、$norm(q)_M=1$ 及 $nabla_M U(q)+U(q)q=0$。McGehee 坐标取
$ r=norm(q)_M,quad s=r^(-1)q,quad v=r^(1/2)chevron.l s,p chevron.r_M,quad u=r^(1/2)p-v s. $
全碰撞流形 $Lambda$ 是 $r=0$、$norm(s)_M=1$、$chevron.l s,u chevron.r_M=0$ 且 $v^2+norm(u)_M^2=2U(s)$ 的集合。

#theorem[McGehee 爆破与全碰撞流形][
在非碰撞区域经时间重参数化后，牛顿轨道满足 McGehee 爆破微分方程；$Lambda$ 沿其流不变。在 $Lambda$ 上，
$ v'(tau)=frac(1,2)norm(u(tau))_M^2>=0, $
故径向速度单调不减；非负质量情形下，流形上的平衡点恰为 $r=0$、$u=0$ 且 $s$ 为中心构型的点。正质量时每个中心构型给出两个平衡速度 $v=+-sqrt(2U(s))$，并在任意非平凡内积空间中有两体例子。此外沿无碰撞轨道机械能守恒，且
$ frac(d,dif t)chevron.l q(t),v(t) chevron.r_M=norm(v(t))_M^2-U(q(t))=2H(q(t),v(t))+U(q(t)). $
]

在 $xi in bb(R)^n$ 上，一阶 Faddeev–Jackiw 拉格朗日量取 $cal(L)_(a,V)(xi,dot xi)=a(xi)dot dot xi-V(xi)$，辛矩阵为
$ f_a(xi)_(i j)=partial_i a_j(xi)-partial_j a_i(xi), $
其逆给出广义括号矩阵 $J_a=f_a^(-1)$。$f_a$ 的零模提取代数约束；若零模 $v$ 还满足 $v(xi)dot nabla V(xi)=0$，则称其为 Montani–Wotzasek 规范零模。加入约束 $Omega$ 后，扩展辛矩阵具有分块形式
$ f_a^(1)=mat(delim: "(", f_a, (partial Omega)^T; -partial Omega, 0). $

#theorem[辛矩阵、约束约化与规范对称性][
若 $f_a$ 处处非奇异，则 Faddeev–Jackiw 方程 $f_a(xi)dot xi=nabla V(xi)$ 等价于哈密顿方程 $dot xi=J_a nabla V(xi)$，且 $f_a$ 斜对称。若 $f_a$ 连续可微、斜对称且满足外闭恒等式，则 $J_a$ 满足 Jacobi 恒等式；反之，四维非闭斜对称矩阵场的逆可使 Jacobi 恒等式失效。奇异情形下，左右零模均提取约束，Liao–Huang 堆叠矩阵给出约束相容方程；Barcelos-Neto–Wotzasek 扩展使约束列与提升势的梯度一致，非奇异时约束沿扩展流守恒并与物理量括号交换。规范零模对逐点加法与函数倍乘封闭，其变分只差一个恰当时间导数；在平移不变情形下生成有限规范对称性。三维例子 $a(xi)=(xi_2,xi_2,0)$ 的辛矩阵处处奇异，零模 $-1,1,0$ 提取约束 $xi_0-xi_1$，加入该约束后扩展矩阵行列式恒为 $4$。
]
