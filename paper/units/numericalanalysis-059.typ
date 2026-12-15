== 时间积分离散化方法的结构与误差估计

本节讨论二阶振荡系统、分数阶演化方程、刚性系统及几何系统的离散化。以下从单步格式出发，依次说明逼近界、离散分数阶算子、稳定性估计与一般阶条件。

#definition[滤波三角积分器][考虑标量二阶振荡方程 $u'' + omega^2 u = g(u)$。设 $k$ 为步长，$omega$ 为频率，精确传播矩阵为
$ M(k, omega) = mat(delim: "(", cos(k omega), k "sinc"(k omega); -omega sin(k omega), cos(k omega)) , $
其中 $"sinc"(x) = sin x \/ x$ 且在 $x = 0$ 取 $1$。滤波单步格式保留该线性传播，并在位移分量中加入 $(k^2 \/ 2) psi(k omega) g(phi(k omega) u)$。常用滤波器有 $psi(x) = "sinc"(x)$、$phi(x) = "sinc"(x \/ 2)^2$，以及 Grimm–Hochbruck 组合 $ "sinc"(x) "sinc"(x \/ 2)^2$、$cos x "sinc"(x)^2$、$ "sinc"(x)^3$。]

#theorem[三角逼近与谐振子判据][对任意实数 $x$ 及 $0 <= gamma <= 1$，有 $|sin x| <= |x|^gamma$；并且 $|"sinc"(x) - 1| <= x^2 \/ 6$ 及 $|"sinc"(x) - 1| <= 2|x|^gamma$（$0 <= gamma <= 2$）。在区间 $[0,k]$ 上，余弦传播核的一步时间 $L^2$ 缺陷不超过
$ frac(4, 2 gamma + 1) k^(2 gamma + 1) omega^(2 gamma) , $
缩放 $"sinc"$ 核有同类界，而位移核具有与频率无关的三次界 $k^3 \/ 3$。对 Störmer–Verlet，修正二次能量
$ tilde(H)_(k,omega)(u,v) = frac(1,2) lr((omega^2 (1 - (k omega \/ 2)^2) u^2 + v^2)) $
在 $(0,0)$ 外正定当且仅当 $omega != 0$ 且 $|k omega| < 2$。界内轨道一致有界；越界时存在模大于 $1$ 的实特征值，轨道指数增长。前向 Euler 严格增能，后向 Euler 严格耗能，而精确三角步保持能量。]

#definition[变步长 L1 Caputo 差分][设 $t_k$ 在基指标后严格递增，$rho_k = t_k - t_(k-1)$。L1 Caputo 权定义为
$ A_(n-k)^((n)) = frac((t_n - t_(k-1))^(1-beta) - (t_n - t_k)^(1-beta), Gamma(2-beta) (t_k - t_(k-1))) , $
离散算子为
$ cal(D)_(n_0)^beta v_n = sum_(k = n_0 + 1)^n A_(n-k)^((n)) (v_k - v_(k-1)) . $
互补核 $P_(n-j)^((n))$ 由对偶恒等式 $sum_j P_(n-j)^((n)) A_(j-k)^((j)) = 1$ 递归确定；归一化核 $G$ 满足 $P_(n-j)^((n)) = Gamma(2-beta) rho_n^beta G_(n,j)$。]

#theorem[离散 L1 算子的稳定性][设 $H$ 为实内积空间。L1 算子满足离散矫顽性
$ frac(1,2) cal(D)_N^beta (norm(v)^2)^n <= chevron.l cal(D)_N^beta v^n, v^n chevron.r . $
互补核对偶给出精确离散反演
$ sum_(j = n_0 + 1)^n P_(n-j)^((n)) cal(D)_(n_0)^beta v_j = v_n - v_(n_0) . $
由此得到离散比较原理：若初值及所有差分逐点有序，则终值有序；在任意严格单调网格上还成立 Kopteva 型障碍与稳定性估计。]

#theorem[离散 Grönwall 与误差传播][设 $mu > 0$，谐波权递推满足
$ e_n <= frac(mu,n) sum_(i=1)^(n-1) e_i + delta . $
则 $e_n <= delta F_mu(n)$，其中 $F_mu$ 是相应的谐波权因子。该因子在 $0 < mu < 1$ 时一致有界，在 $mu = 1$ 时不超过 $log n + 1$，在 $mu > 1$ 时渐近等价于 $n^(mu - 1) \/ ((mu - 1) Gamma(mu))$。隐式格式的乘积因子 $product (1 - Delta t a_k)^(-1)$ 给出同类估计。连续流则由 Lady Windermere 分解把局部缺陷经 $exp(L t)$ 累积，得到阶 $p$ 格式的全局误差 $O(h^p)$。]

#theorem[一般阶条件与结构保持][一般 Runge–Kutta 方法由 Butcher 表 $(A,b,c)$ 给出，其阶 $p$ 条件可统一写成：对每个阶不超过 $p$ 的 Butcher 树 $tau$，方法树权等于 $1 \/ gamma(tau)$，其中 $gamma(tau)$ 为树密度。Gauss–Legendre 配置法满足 $B(2M+2)$ 与 $C(M+1)$，并等价于相应 Petrov–Galerkin 条件；Lobatto IIIC 格式刚性精确且 $A$-稳定；IMEX 表在共享节点下分离隐式、显式及交叉树条件。分裂格式的伴随由逆序并交换算子得到，可逆传播子满足精确伴随反演；分级辛分裂由升序与降序半步的对称复合得到，保持时间对称性。Kahan–Hirota–Kimura 离散化将二次向量场极化，得到双有理的一步映射。]
