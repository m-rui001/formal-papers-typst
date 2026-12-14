== 平均追踪、平面台球与 Hamilton–Jacobi 理论

设 $(X,d)$ 为紧度量空间，$T:X->X$ 连续。对 $A subset bb(N)$，其上渐近密度为 $overline(d)(A)=limsup_(n->infinity) (abs(A inter lr(\{0, dots, n-1\}))) / n$；对序列 $x,y$，Besicovitch 伪度量为 $rho_B(x,y)=limsup_(n->infinity) n^(-1) sum_(j<n) d(x_j,y_j)$。若存在 $N$ 使得任意长度 $n>=N$ 的窗口平均一步误差小于 $delta$，则称该序列为 $delta$-平均伪轨道。平均追踪要求每条这样的伪轨道都可由一条轨道以任意小的 Cesàro 平均误差追踪；渐近平均追踪把固定 $delta$ 改为渐近平均误差趋于零，同时要求追踪误差的 Cesàro 平均趋于零。几乎指定性质由次线性错误数函数和足够长区块的连接条件刻画。每个 $delta$-伪轨道都是阈值 $N=1$ 的平均伪轨道；分段 Cesàro 逼近引理表明，在紧度量空间上渐近平均伪轨道可按越来越长的区块拼接，并由真轨道分段追踪。

#theorem[连接距离][
对 $T$-不变概率测度 $mu,nu$，令 $overline(rho)_T(mu,nu)$ 为所有连接 $rho$ 的期望距离 $integral d(z_1,z_2) dif rho$ 的下确界。在紧度量空间且 $T$ 连续时，该下确界在连接集合的极点处达到；若 $mu,nu$ 遍历，则极点连接关于乘积映射遍历。$overline(rho)_T$ 分离不变概率测度，在不变测度上满足三角不等式，并使遍历测度封闭。若 $x,y$ 分别为 $mu,nu$ 的生成点，则 $overline(rho)_T(mu,nu)<=rho_B((T^[j]x)_j,(T^[j]y)_j)$；对沿序列的拟生成点和子列上密度，相应不等式及实现定理仍成立。
]

平面 Birkhoff 台球以有向直线坐标 $(alpha,p)$ 描述。设凸曲线的支撑函数为 $h$，取 $psi=(phi+phi')/2$、$delta=(phi'-phi)/2$。

#definition[Birkhoff 台球生成函数][
定义生成函数 $S(phi,phi')=2h(psi) sin delta$。其相空间为 $lr(\{(p,phi) | -h(phi+pi)<p<h(phi)\})$，角坐标条带为 $0<delta<pi$。第一个偏导为 $partial_phi S=-p$，混合偏导为 $S_(12)=frac(1,2)(h+h'') sin delta$，故当 $h+h''>0$ 且 $0<delta<pi$ 时产生正扭性，从而给出有向直线坐标下的台球扭转映射。
]

对椭圆 $(x/a)^2+(y/b)^2=1$，置 $lambda_(a,b)(alpha,p)=a^2 sin^2 alpha+b^2 cos^2 alpha-p^2$，相空间为 $cal(L)_(a,b)=lr(\{lambda_(a,b)>0\})$。

#theorem[椭圆台球映射][
由前向撞击点和镜面反射定义的映射 $T_(a,b)$ 保持 $cal(L)_(a,b)$ 与 $lambda_(a,b)$，是全局实解析、双射的辛映射，且其导数行列式为 $1$。当 $a=b$ 时 $T_(a,a)(alpha,p)=(alpha+2 op("arccos")(p/a),p)$；当 $0<b<=a$ 时，过焦点的射线反射后过另一焦点。该映射与轴交换、中心对称及关于坐标轴的反射相容，并满足时间反演关系。
]

共焦二次曲线族的铅笔矩阵经对角化给出两个特征值，用以区分椭圆与双曲焦散。有向直线曲线 $(alpha(s),p(s))$ 的拐点由 $W=p'' alpha'-p' alpha''+p(alpha')^3$ 刻画；平面曲线在一点为普通仿射尖点可由 $Gamma'=0$ 且 $det(Gamma'',Gamma''') != 0$ 等条件判定。多边形台球的展开曲面是 $P times R\/tilde$，其边反射群有限时称为有理；锐角三角形的垂足三角形满足等角反射律，构成周期 $3$ 的 Fagnano 轨道。

在有限维实内积空间 $E$ 上，$C^2$ 函数称为局部一致凸，若其 Hessian 在每个球上一致正定；称为超线性，若对每个 $M$ 存在 $R$ 使 $norm(p)>=R$ 时 $f(p)>=M norm(p)$。

#definition[Fenchel 共轭与参数拉格朗日量][
对 $f:E->bb(R)$，其 Fenchel 共轭为 $f^*(v)=sup_(p in E)(lr(chevron.l p,v chevron.r)-f(p))$。对 Hamilton 量 $H:E times E->bb(R)$，定义参数拉格朗日量 $L(x,v)=sup_(p in E)(lr(chevron.l p,v chevron.r)-H(x,p))$，并以方程 $v=nabla_p H(x,p)$ 的唯一解定义 Legendre 动量 $p=P(x,v)$。
]

#theorem[Legendre–Fenchel 对偶][
若 $f$ 为 $C^2$、局部一致凸且超线性，则 $nabla f$ 为微分同胚，$f^*$ 也为 $C^2$、局部一致凸且超线性，$nabla f^*=(nabla f)^(-1)$ 且 $f^(**)=f$。Young–Fenchel 不等式 $lr(chevron.l p,v chevron.r)<=f(p)+f^*(v)$ 取等当且仅当 $v=nabla f(p)$。对参数 $H$，若每个纤维 $p -> H(x,p)$ 满足上述条件，则 Legendre 动量 $C^1$，$L$ 为 $C^2$，并满足包络公式 $dif L= -partial_x H(x,P) dif x+lr(chevron.l P,dif v chevron.r)$；将动量平移 $P_0$ 会使 $L$ 减去 $lr(chevron.l P_0,v chevron.r)$。
]

#proof[局部一致凸性给出 Hessian 可逆与 $nabla f$ 的单射性，超线性给出满射性；反函数定理给出 $f^*$ 的正则性和导数公式，再次微分即得局部一致凸性。参数情形逐纤维应用即可，临界点处的导数给出包络公式。]

折扣 Crandall–Lions 粘性方程 $delta u+H(x,nabla u)=f$ 的周期子解一致 Lipschitz；比较原理给出周期折扣粘性解的唯一性，令 $delta -> 0$ 可得周期粘性胞元 $H(x,nabla u)=c$。台球方面，沿轨道令 $b_n=S_(12)(z_n)$、$a_n=S_(22)(z_(n-1))+S_(11)(z_n)$，得到离散 Jacobi 方程。正 Jacobi 场由离散 Picone 恒等式推出所有非零有限段变分的二阶变分严格负；局部极大轨道由二阶变分判据刻画，而 Hopf 斜率满足 Riccati 方程，并在连通无共轭点集合上给出局部极大性的判定。
