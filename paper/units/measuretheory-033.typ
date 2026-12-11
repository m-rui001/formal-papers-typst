== 加权齐次负 Sobolev 半范数与二阶 Zolotarev 距离

设 $E$ 为实赋范空间，$T subset E$ 可测，$mu$ 为 $T$ 上的测度，$w : E -> bb(R)$ 为非负权函数。称 $phi : E -> bb(R)$ 为光滑有界检验函数，若它二阶连续可微，函数值与一阶导数均有全局界，且 $D phi$ 为全局 Lipschitz 映射；其全体记为 $cal(P)$。对 $phi in cal(P)$ 定义加权 Dirichlet 能量 $cal(E)_w (phi) = integral_T w(x) norm(D phi (x))^2 dif mu$。

#definition[加权齐次负 Sobolev 半范数][对可测函数 $h : E -> bb(R)$ 令
$ norm(h)_(H^(-1)(T, w)) = sup_phi abs(integral_T h(x) phi(x) dif mu) $，
上确界取遍 $cal(P)$ 中满足 $cal(E)_w (phi) <= 1$ 的函数，该量取值于 $[0, infinity]$。当 $w equiv 1$ 时简记为 $norm(h)_(H^(-1)(T))$。]

#theorem[Poincaré–Wirtinger 估计][若 $T$ 为有界凸开区域，则存在仅依赖于 $T$ 的常数 $C$，使每个零均值的 $h in L^2(T)$ 满足
$ norm(h)_(H^(-1)(T)) <= C norm(h)_(L^2(T)) $。]

#proof[取以 $h$ 为源的 Poisson 问题的解作检验函数，用区域的凸性控制其梯度能量，再由分部积分把能量改写为对偶配对。]

加权漂移 Laplace 算子的分部积分公式与弱梯度表示把上述上确界改写为加权能量的下确界，半范数的齐次性与伸缩性由此直接得到。

对凸区域上的有界概率密度 $f$ 与扰动 $h$，二次 Wasserstein 距离与 $norm(h)_(H^(-1)(T))$ 之间存在非渐近的双边比较，其常数只依赖于区域与密度的界；证明基于线性插值的 Benamou–Brenier 作用量估计。区域必须连通：存在紧的不连通区域使该比较失效。对无穷小扰动 $f + epsilon h$，$W_2$ 的一阶线性化极限与 $W_2^2$ 的线性化极限都由 $norm(h)_(H^(-1)(T))$ 给出；交换高斯分布与对角高斯分布的 Bures–Wasserstein 距离有显式闭式，且 $W_2^2$ 关于对角高斯参数联合凸。

#definition[$C^(1,1)$ 势与二阶 Zolotarev 距离][设 $E$ 为有限维实内积空间。称 $u : E -> bb(R)$ 具有 $1$-Lipschitz 梯度，若 $u$ 连续可微且 $nabla u$ 为 $1$-Lipschitz 映射；这等价于 $u$ 可微且其导数为 $1$-Lipschitz。对有限 Borel 测度 $mu, nu$ 定义
$ Z_2(mu, nu) = sup_u (integral u dif nu - integral u dif mu) $，
上确界取遍所有具有 $1$-Lipschitz 梯度的 $u$，取值于 $[0, infinity]$。]

这一函数类有多种刻画：Le Gruyer 的三点刻画；以及凸性-半凹刻画，即 $x |-> norm(x)^2/2 - u(x)$ 与 $x |-> norm(x)^2/2 + u(x)$ 都凸。函数 $norm(x)^2/2$ 属于此类而 $norm(x)^2$ 不属于；原点归一化 $u(x) - u(0) - chevron.l nabla u(0), x chevron.r$ 保持该性质。

#theorem[Zolotarev 距离的基本性质][$Z_2$ 满足三角不等式，并在平移下不变、在数乘伸缩 $x |-> c x$ 下二次齐次。若 $mu, nu$ 的一阶矩可积而均值不同，则 $Z_2(mu, nu) = infinity$；等均值且二阶矩有限的概率测度使 $Z_2$ 有限。若 $mu$ 在凸随机序下先于 $nu$，则
$ (op("Var")(nu) - op("Var")(mu))/2 <= Z_2(mu, nu) $。
对等均值的 $mu, nu in cal(P)_2(E)$，存在具有 $1$-Lipschitz 梯度的势达到上确界。]

#definition[平衡三方案][对 $E^3$ 上的概率测度 $pi$ 定义三点代价
$ J(pi) = frac(1,2) integral_(E^3) (norm(z - x)^2 + norm(z - y)^2) dif pi $。
称 $pi$ 为 $mu$ 与 $nu$ 之间的平衡三方案，若它是二阶矩有限的概率测度，前两个边缘分别为 $mu$ 与 $nu$，且对每个光滑向量场 $Phi$ 有 $integral chevron.l z - x, Phi(x) chevron.r dif pi = 0$，对第二个变量同理；记此类为 $Sigma(mu, nu)$。]

这一条件等价于 $(1,3)$ 与 $(2,3)$ 两个二元边缘分别是一步鞅耦合。平衡三方案保证 $mu$ 与 $nu$ 均值相等，且 $mu$ 在凸随机序下先于第三边缘。

#theorem[方差分解与对偶][设 $pi in Sigma(mu, nu)$，$rho$ 为其第三边缘，则
$ J(pi) = V(rho) - frac(1,2)(V(mu) + V(nu)) $，且 $Z_2(mu, nu) <= J(pi)$。
若 $mu, nu in cal(P)_2(E)$ 的均值同为 $m$，则 $mu times nu$ 沿 $(x, y) |-> (x, y, x + y - m)$ 的推前是一个平衡三方案，并且存在 $bar(pi) in Sigma(mu, nu)$ 达到 $inf_(pi in Sigma(mu, nu)) J(pi)$。]

#proof[方差分解由展开二次型并用鞅条件消去交叉项得到；弱对偶则是对每个 $C^(1,1)$ 势逐点应用二阶上界后积分。存在性由弱紧性与代价的下半连续性给出。]

强对偶断言 $Z_2(mu, nu) = inf_(pi in Sigma(mu, nu)) J(pi)$。其逐点最优性判据由保持 $2$-半凹性的凸化（函数 $z |-> norm(z)^2 - Phi(z)$ 的凸包）与中点梯度目标
$ z_u(x, y) = frac(x + y, 2) + frac(nabla u(y) - nabla u(x), 2) $
给出：最优势与最优三方案使质量集中在 $z = z_u(x, y)$ 上。相异的 Dirac 测度之间不存在平衡三方案。
