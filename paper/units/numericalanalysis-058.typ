== 时间积分的稳定性、守恒性与阶条件

设 $E$ 为 Banach 空间。对步长 $Delta t>0$，曲线 $w:bb(R)->E$ 的后向差分商定义为

#definition[后向差分商][
  对于 $Delta t > 0$，$w: bb(R) -> E$，令
  $ partial_t^+ w(t) = frac(w(t) - w(t - Delta t), Delta t). $
]

该算子关于函数线性，在常值曲线上为零；当 $Delta t!=0$ 时乘回步长即得后向增量。在均匀网格 $t_n=n Delta t$ 上，每个差分商是相邻区间上导数的平均，由 Cauchy–Schwarz 不等式得到一致 $L^2$ 估计。

#theorem[后向差分的网格 $L^2$ 稳定性][
  若 $w$ 在 $[0,N Delta t]$ 上连续可微，则
  $ Delta t sum_(n=1)^N norm(partial_t^+ w(n Delta t))^2 <= integral_0^(N Delta t) norm(w'(t))^2 dif t. $
  类似地，$[a,b]$ 上有 $norm(w(b)-w(a))^2 <= (b-a) integral_a^b norm(w'(t))^2 dif t$。
]

#proof[
  对每个网格单元用 $norm(w(t_n)-w(t_(n-1)))^2 <= Delta t integral_(t_(n-1))^(t_n) norm(w'(t))^2 dif t$，除以 $Delta t$ 后求和即可。二阶情形将后向 Taylor 积分余项 $(b-a)u'(b)-(u(b)-u(a))=integral_a^b (t-a)u''(t) dif t$ 应用于各单元，得到截断误差的离散 $L^2$ 界 $frac(1,3) (Delta t)^2 integral_0^(N Delta t) norm(u''(t))^2 dif t$。
]

累积误差由离散 Grönwall 不等式控制。若 $u,beta:bb(N)->bb(R)$，$A in bb(R)$，且 $beta_i>=0$、$u_n<=A+sum_(i=0)^(n-1) beta_i u_i$，则

#theorem[离散 Grönwall 不等式][
  对整数 $j$ 有
  $ u_j <= A product_(i=0)^(j-1)(1+beta_i) <= A upright("exp")(sum_(i=0)^(j-1) beta_i), $
  后一不等式在通常的非负性条件下成立。
]

证明由乘积恒等式 $product_(i=0)^(j-1)(1+beta_i)=1+sum_(i=0)^(j-1) beta_i product_(m=0)^(i-1)(1+beta_m)$ 归纳吸收。隐式、滞后耗散和线性强迫版本由同样的吸收技巧与离散极化恒等式 $2a(a-b)=a^2-b^2+(a-b)^2$ 得到；当 $a Delta t<=1/2$ 时无需额外的小性条件。均匀网格上的 Caputo $L^1$ 离散采用权 $delta_p(alpha)=(p+1)^(1-alpha)-p^(1-alpha)$；当 $0<alpha<1$ 时权严格递减，分部求和将历史差分重排为正系数项，在仿射函数上精确，并有 $O(Delta eta^(2-alpha))$ 截断误差。

为保持耗散与哈密顿结构，考虑内积空间上的泛函 $H$。

#definition[离散梯度][
  映射 $g:H times H -> H$ 称为 $H$ 的离散梯度，若
  $ lr(chevron.l g(y,x), y-x chevron.r) = H(y)-H(x) $
  对所有 $x,y$ 成立；若还有 $g(x,x)=nabla H(x)$，则称其为相容离散梯度。
]

一维情形在 $y!= x$ 时离散梯度唯一为 $(H(y)-H(x))/(y-x)$。平均向量场、Gonzalez 中点和 Itoh–Abe 坐标增量构造都是相容离散梯度；坐标版本在闭球内有局部 Banach 压缩可解性，并有二阶展开。若一步满足 $x_1-x_0=Delta t B(x_1,x_0)g(x_1,x_0)$ 且 $B$ 半负定，则
$ H(x_1)-H(x_0)=lr(chevron.l g(x_1,x_0),x_1-x_0 chevron.r)=Delta t lr(chevron.l g(x_1,x_0),B(x_1,x_0)g(x_1,x_0) chevron.r)<=0, $
故离散梯度步保持能量单调性；斜对称的 $B$ 保持与流正交的另一不变量。对称半步组合给出时间对称格式。

算子分裂以两个步长指标传播族 $phi.alt_D,phi.alt_R$ 为基本对象，对称 Strang 步为 $S_{Delta t}=phi.alt_D(Delta t/2)circle.small phi.alt_R(Delta t)circle.small phi.alt_D(Delta t/2)$。若 $phi.alt_D(Delta t/2)circle.small phi.alt_D(Delta t/2)=phi.alt_D(Delta t)$，则 $N+1$ 个 Strang 步可望远镜消去为初始半步、一个 $phi.alt_R$ 与 $N$ 个合并内步；这一合并对强连续半群、群和子步 Euler 都成立。若 $J$ 在两个基本步下不增，则迭代保持 $J$；范数空间上迭代的 Lipschitz 因子为 $(C_D^2 C_R)^N$。子步 Euler 的稳定性由 CFL 条件控制，且一致子步数下的 Lipschitz 界由 $upright("exp")(Delta t K)$ 控制。线性 carryover 分裂中，显式-隐式顺序在垂直半步之后取水平两步可消去全部二阶交叉项，冻结预测状态则留下 $O(Delta t^2)$ 缺陷。

Runge–Kutta 方法的阶由 Butcher 有根树描述。对表 $(A,b,c)$ 和树 $tau$，递归定义基本微分与树权 $Phi(tau)$，密度记为 $gamma(tau)$。

#theorem[Butcher 阶定理][
  表 $(A,b,c)$ 具有 $p$ 阶，当且仅当对所有 $abs(tau)<=p$ 的有根树 $tau$ 有
  $ Phi(tau)=frac(1,gamma(tau)). $
  对显式表，这等价于局部误差 $O(h^(p+1))$。
]

代数稳定条件 $b_i>=0$ 且 $M_(i j)=b_i a_(i j)+b_j a_(j i)-b_i b_j$ 半正定，蕴含 $B$-稳定，并在稳定函数有定义时蕴含 $A$-稳定；若 $R_T(z)->0$ 当 $abs(z)->infinity$，则得到 $L$-稳定。对称表 $M=0$ 保持二次不变量，并给出辛流定理。简化假设 $B(p),C(q),D(r)$ 通过超收敛定理推出树阶，三级 Radau IIA 达到 $5$ 阶且为尖锐。配置 Runge–Kutta 表由节点 Lagrange 插值的积分生成，满足 $C(M+1)$，并由求积次数得到 $B(d+1)$ 和读出超收敛；修正中点方法用显式校正迭代实现，其稳定函数为 $(z+2)/(2-z)$，$A$-稳定但非 $L$-稳定。嵌入对 $(b,hat(b))$ 的误差估计为 $h sum_i (hat(b)_i-b_i) f(Y_i)$。阻尼 Chebyshev 稳定化则给出负实轴稳定区间下界 $beta(epsilon.alt)s^2<ell_s^epsilon.alt$，其阶段递推具有闭式 Chebyshev 表示。
