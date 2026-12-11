== 动理学输运：自由流、碰撞算子与自洽场

设 $d >= 1$。自由输运方程 $(partial_t + v dot nabla_x) u = F$ 在相空间 $bb(R)^d times bb(R)^d$ 上的特征流是剪切 $(x, v) mapsto (x - t v, v)$。它保持乘积 Lebesgue 测度，因而传播算子 $(U(t) f)(x, v) = f(x - t v, v)$ 构成单参数群，在每个 $L^a$ 上等距，并在 $1 <= a < infinity$ 时强连续，其 $L^2$ 伴随为 $U(-t)$。速度权 $chevron.l v chevron.r^ell = (1 + norm(v)^2)^(ell/2)$ 与 $U(t)$ 交换，所以带权与无权的动理学 Strichartz 估计彼此等价；借助对偶的 Duhamel 算子，同样的结论适用于带强迫项的温和解。

#definition[平移动理学矩][对 $tau in bb(R)$ 与 $k >= 0$，定义逐点速度矩 $m_k(tau, x) = integral_(bb(R)^d) norm(x - tau v)^k f(x, v) dif v$ 与总平移矩 $M_k(tau)[f] = integral_(bb(R)^d) m_k(tau, x) dif x$。]

剪切换元把总质量与平移矩分别化为 $integral integral f(x + tau v, v) dif v dif x = integral integral f dif v dif x$ 与 $M_k(tau)[f] = integral norm(y)^k (integral f(y + tau v, v) dif v) dif y$。

#theorem[空间密度的色散界][设 $tau > 0$，$k >= 0$，$F > 0$，$0 <= f(x, v) <= F$，并记 $rho(x) = integral f(x, v) dif v$。则
$ norm(rho)_(L^((d+k)/d)(bb(R)^d)) <= (omega_d + 1) F^(k/(d+k)) tau^(-k d/(d+k)) M_k(tau)[f]^(d/(d+k)). $]

#proof[先固定 $x$ 证明 $rho(x) <= (omega_d + 1) F^(k/(d+k)) tau^(-k d/(d+k)) m_k(tau, x)^(d/(d+k))$：把速度空间分成 $norm(x - tau v) < r$ 及其补集，前者用上界 $F$ 积分，后者用 $k$ 次矩控制，再对 $r$ 优化；两端取 $frac(d+k, d)$ 次幂后在 $bb(R)^d$ 上积分即得。]

示性函数表明该估计关于 $d >= 1$、$tau > 0$ 以及一致上界 $F$ 都是最优的。另一方面，对 $0 <= p <= ell$、$q >= 0$、$p + q > 0$ 有矩插值 $M_ell(tau)[f] <= M_(ell-p)(tau)[f]^(q/(p+q)) M_(ell+q)(tau)[f]^(p/(p+q))$，其逐点形式与乘积可积形式相同。

#definition[麦克斯韦平衡态与 BGK 碰撞算子][给定密度 $rho$、平均速度 $u$ 与温度 $theta > 0$，令 $M_(rho,u,theta)(v) = rho (2 pi theta)^(-d/2) "exp"(-norm(v-u)^2/(2 theta))$。对速度分布 $f$，记其质量、平均速度与温度为 $(rho[f], u[f], theta[f])$，并令局部平衡态 $M[f] = M_(rho[f], u[f], theta[f])$。BGK 算子定义为 $Q(f)(v) = frac(tau, epsilon) (M[f](v) - f(v))$。]

麦克斯韦分布的总质量为 $rho$，一阶与二阶中心矩分别为 $0$ 与 $d rho theta$；反过来，从 $M_(rho,u,theta)$ 提取流体矩恰好还原参数 $(rho, u, theta)$，且投影 $f mapsto M[f]$ 是幂等的。

#theorem[BGK 算子的守恒律与平衡态][设 $f$ 可积且 $theta[f] > 0$。则 $integral Q(f)(v) dif v = 0$；在相应的可积性假设下，动量与动能也守恒。若 $tau != 0$ 且 $epsilon != 0$，则 $Q(f) = 0$ 当且仅当 $f = M[f]$。对正的 $f$，由对数不等式 $(a-b) "log"(b/a) <= 0$ 可得碰撞熵产非正。]

#proof[守恒律来自 $M[f]$ 与 $f$ 具有相同的流体矩；把 $M[f]$ 的对数展开为 $1$、$v$、$norm(v)^2$ 的线性组合并与守恒律配对，即得熵产估计；零点刻画由 $tau/epsilon != 0$ 时 $Q(f) = 0$ 直接读出。]

一维多项式热算子 $cal(T)_s = "exp"(frac(s,2) partial_X^2)$ 在 $bb(R)[X]$ 上由有限微分级数定义，满足群律 $cal(T)_s compose cal(T)_t = cal(T)_(s+t)$，与求导交换，保持次数与首项系数，并满足递推 $cal(T)_s (X P) = X cal(T)_s P + s cal(T)_s P'$。

#theorem[后向热算子保持实根性][设 $s > 0$。若非零多项式 $P in bb(R)[X]$ 的根全为实数，则 $cal(T)_(-s) P$ 的根也全为实数，并且全是单根。]

#proof[把 $cal(T)_(-s)$ 写成 Euler 型因子 $(I - frac(s, 2(m+1)) partial_X^2)^(m+1)$ 当 $m -> infinity$ 时的极限；每个因子由 Rolle 型交错性质保持实根性，再用根的连续性与 Cauchy 根界取极限。]

正向热算子则不保持实根性，因为 $cal(T)_s(X^2) = X^2 + s$。一维高斯矩多项式 $Delta_k(v, theta)$ 正是 $cal(T)_theta$ 作用于单项式的结果，满足三项递推 $Delta_(k+2) = v Delta_(k+1) + (k+1) theta Delta_k$ 与热方程；正半程高斯矩满足同一递推，并与负半程矩之和为 $Delta_k$。普朗克核的积分 $integral_0^infinity x^3/("exp"(x)-1) dif x = pi^4/15$ 则给出 Stefan–Boltzmann 定律 $integral_0^infinity 4 pi B(nu, T) dif nu = a_r c T^4$。

#theorem[相对论速度映射的雅可比行列式][设 $E$ 为 $d$ 维实内积空间，$1 <= c <= infinity$，$theta in [0,1]$，$gamma_c(p) = sqrt(1 + c^(-2) norm(p)^2)$，$v_(c,theta)(p) = theta gamma_c(p)^(-1) p + (1-theta) p$。则 $v_(c,theta)$ 光滑且全局单射，并且
$ op("det") D v_(c,theta)(p) = (theta gamma_c(p)^(-1) + 1 - theta)^(d-1) (theta gamma_c(p)^(-3) + 1 - theta) >= gamma_c(p)^(-(d+2)) > 0. $]

#proof[导数在径向 $p$ 及其正交补上分别是 $theta gamma_c(p)^(-3) + 1 - theta$ 与 $theta gamma_c(p)^(-1) + 1 - theta$ 倍的恒等，故行列式为两个特征值之积；单射性由严格单调性 $chevron.l v_(c,theta)(p_1) - v_(c,theta)(p_2), p_1 - p_2 chevron.r > 0$ 得到。]

相应的自由流 $T_c^theta[h](t, x) = integral h(x - t v_(c,theta)(p), p) dif p$ 满足 $L^1$ 守恒；当 $h$ 受 $chevron.l x chevron.r^s chevron.l p chevron.r^(d+2)$ 加权控制且 $s > d$ 时，其 $L^infinity$ 范数有一致于 $(c, theta)$ 的 $(1+t)^(-d)$ 衰减。

#theorem[牛顿场的分解估计与散度恒等式][设 $d >= 2$，$K_d(z) = (d omega_d)^(-1) norm(z)^(-d) z$，$E_d[rho](x) = integral rho(y) K_d(x - y) dif y$。若 $1 <= p < d < q < infinity$，则 $E_d[rho]$ 的逐点大小由 $norm(rho)_(L^p)$ 与 $norm(rho)_(L^q)$ 控制；$d = 3$ 时 $K_3$ 即库仑核。若 $rho$ 可微、有界且可积，则 $E_d[rho]$ 可微，满足 $op("div") E_d[rho] = rho$，且其导数有对数型分解界。]

相应的势 $U_d[rho] = -(G_d * rho)$ 满足 $Delta U_d[rho] = rho$ 与 $nabla U_d[rho] = E_d[rho]$；对 $rho in L^1 inter L^infinity$，场能量 $integral norm(E_d[rho])^2$ 有限，并在 $integral rho > 0$ 时严格为正，同时有分部积分与维里恒等式。对排斥型 Vlasov–Poisson 方程，特征流解 $X' = V$、$V' = E(t, X)$，在局部正则场假设下存在唯一并保持相空间体积；沿特征线，非负性、$L^infinity$ 界与总质量均被保持，真空初值给出整体经典解。

伽利略群 $bb(G)(E) = bb(R) times E times E$ 的乘法非交换，其左不变自由输运场与速度场的换位子生成纯空间平移；各向异性膨胀 $D_lambda^((theta))(t, x, v) = (lambda^theta t, lambda^(theta+1) x, lambda v)$ 给出 $theta$-齐次范数与左不变拟距离，并与对称的 Imbert–Silvestre 距离可比。球面 $S^(n-1)$ 上，弦角算子 $T_ell phi(eta) = integral ell(norm(eta - v)) phi(v) dif sigma(v)$ 是紧自伴算子；对非负归一核，第一谐波特征值在 $n >= 2$ 时严格小于 $1$，并由此得到正交流体分解 $f = Pi_1 f + (f - Pi_1 f)$ 的唯一性。半空间问题中，通量守恒的反照率算子与壁面反射算子的复合 $I - P compose R$ 在紧性假设下是 Fredholm 算子，其可解性由法向通量权的正交条件刻画。
