== 插值、核方法与离散恢复

#definition[三次 Hermite 基][令 $tau=(t-t_0)/h$。在 $[0,1]$ 上定义
$ H_(00)(tau)=2 tau^3-3 tau^2+1, quad H_(10)(tau)=tau^3-2 tau^2+tau, $
$ H_(01)(tau)=-2 tau^3+3 tau^2, quad H_(11)(tau)=tau^3-tau^2. $
它们满足 $H_(00)+H_(01)=1$、$H_(01)+H_(10)+H_(11)=tau$、反射对称性以及 $abs(H_(10)(tau))+abs(H_(11)(tau))<=1/4$。给定实赋范空间 $E$ 中的端点值 $x_0,x_1$ 与导数 $v_0,v_1$，两点插值定义为
$ H(t)=H_(00)(tau) x_0+h H_(10)(tau) v_0+H_(01)(tau) x_1+h H_(11)(tau) v_1. $
]

相邻单元在公共端点处同时匹配值与一阶导数时，此构造给出全局 $C^1$ 分片插值；其误差由下面的尖锐余项控制。

#theorem[尖锐 $O(h^4)$ 误差界][设 $h>0$，$f in C^4([t_0,t_0+h],E)$ 且 $norm(f^((4))(s))<=M_4$。则对 $t in [t_0,t_0+h]$，
$ norm(f(t)-H(t))<=frac(M_4 h^4,384). $
常数 $1/384$ 是尖锐的：$f(t)=t^4$ 在 $[0,1]$ 的中点达到等号。]
#proof[标量情形将误差与 $(s-t_0)^2(s-t_0-h)^2$ 作比较，反复应用四重 Rolle 定理，得某个 $xi in (t_0,t_0+h)$ 满足
$ f(t)-H(t)=frac((t-t_0)^2(t-t_0-h)^2,24) f^((4))(xi). $
向量值情形经线性泛函化归为标量情形；取上确界即得所述估计，而四次单项式在中点说明常数不能改进。]

把端点值及一至三阶导数作为八个自由度，可同样构造七次 Hermite 基。均匀网格上的拼接保持函数及其一阶导数连续；在六点 Gauss–Legendre 配置下，缩减的 Dirichlet 配置矩阵具有半带宽 $6$，且当步长非零、配置点互异并落在 $(0,1)$ 内时无条件可逆。配合离散分部积分，Crank–Nicolson 格式给出单步离散 $L^2$ 压缩。

#proposition[张量帽函数与 Smolyak 网格][置 $phi.alt_1(t)=max(1-abs(t),0)$。对有限指标集 $I$，张量帽函数 $product_(i in I)phi.alt_1(y_i)$ 非负且连续；其平移在活动超立方体上构成单位分解并精确复现仿射函数，因此规则网格多线性插值保单调，且对 Lipschitz 函数有一阶误差 $O(Delta x)$。若一维节点族嵌套，则水平 $kappa$ 的 Smolyak 指标集
$ Sigma_(d,kappa)=\{nu in bb(N)^d | sum_(j=1)^d nu_j <= kappa\} $
的基数为 $binom(d+kappa,kappa)$；稀疏网格点数 $N(d,kappa)$ 满足 $N(d,kappa)<=2^kappa binom(d+kappa,kappa)$，并在 $d>=2$、$kappa>=1$ 时严格少于满张量网格。]

一般节点的 Lagrange 插值可用重心形式表示。令 $w_j=(product_(k != j)(x_j-x_k))^(-1)$，则
$ p(t)=frac(sum_(j=0)^n frac(w_j,t-x_j) f_j, sum_(j=0)^n frac(w_j,t-x_j)) $
在每个非节点处给出同一插值多项式，并在 $t=x_j$ 处连续延拓为 $f_j$；即使将权换为任意非零数，节点奇性仍可去。对第一类 Chebyshev 节点，Lebesgue 常数 $Lambda_n$ 满足
$ Lambda_n<=frac(2,pi) log(n+1)+1, $
而 Lebesgue 引理给出 $norm(f-p_n)_infinity <= (1+Lambda_n)E_n(f)$。第二类节点上的重心权则由 Salzer 公式给出。在平面插值中，赋值映射满射等价于节点的 $n$-独立性，双射等价于 $n$-适定性；线分割定理说明，落在次数 $k$ 的代数曲线上的独立节点数至多为 $binom(n+2,2)-binom(n-k+2,2)$。

#definition[径向核与 Wendland 核][称 $W:bb(R) -> bb(R)$ 为截断半径 $h$ 的径向磨光核，若它紧支撑、$C^1$、为偶函数，并在 $abs(r)<h$ 时严格为正、在此范围外恒为零，且满足 $W'(0)=0$。令
$ psi_ell(r)=max(1-abs(r),0)^ell (ell abs(r)+1), quad K_d(x,y)=psi_(floor(d/2)+3)(norm(x-y)). $
$K_d$ 是 $d$ 维 $C^2$ Wendland 核；将相应的五次 Wendland 剖面按极坐标归一化，便得到单位质量的径向核。]

#theorem[核的正定性与再生][上述径向磨光核满足严格正性刻画 $W(r)>0 <=> abs(r)<h$。对可测集 $D$，平滑体积分数
$ Phi_D(x)=integral_D W(norm(x-y)) dif y $
落在 $[0,1]$ 中；当 $D$ 为闭集时，$Phi_D(x)=1$ 当且仅当开球 $B(x,h)$ 包含于 $D$。Wendland 核在维数不超过 $d$ 的实内积空间中严格正定，因而任意互异节点的配置 Gram 矩阵正定；其正则性恰为 $C^2$，一般不属于 $C^3$。此外，归一化 sinc 核 $"sinc"_pi (t)=frac(sin(pi t),pi t)$ 在整数点构成克罗内克增量，并满足再生卷积
$ integral_(bb(R)) "sinc"_pi (t-x) "sinc"_pi (t-y) dif t = "sinc"_pi (x-y). $
]

离散恢复方面，Prony 矩 $h_m=sum_j c_j z_j^m$ 的 Hankel 矩阵分解为 $V^T D V$（$D$ 以权为对角元），故在域上可逆当且仅当节点互异且所有权非零，相应的 Hankel 方程唯一恢复 Prony 系数。多面体网格上的杂交高阶离散则以局部多项式空间和破碎 Sobolev 范数为骨架：$d$ 元 $k$ 次多项式空间的维数为 $binom(d+k,k)$，胞腔误差可按网格尺寸 $h$ 的一致幂次聚合。
