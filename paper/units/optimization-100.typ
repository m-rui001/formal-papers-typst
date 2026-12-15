== 变分分析中的闭径向锥、邻近算子与次微分

设 $E$ 为实赋范空间，$S subset.eq E$，$x_0 in E$。

#definition[闭径向锥][闭径向锥定义为非负径向位移集合的闭包：
$ cal(R)(S; x_0) = "cl" lr(\{ c(y - x_0) | c >= 0, y in S \}) . $
它总是闭集，对集合包含单调且对非负伸缩齐次，并在 $S$ 与 $x_0$ 同时平移时不变；当且仅当 $S$ 非空时 $0 in cal(R)(S; x_0)$。]

当 $S$ 凸且 $x_0 in S$ 时，上述锥与 Bouligand 切锥 $T_B(S; x_0)$ 一致；一般情形只有 $T_B(S; x_0) subset.eq cal(R)(S; x_0)$。对广义实值函数 $f$，其径向上图导数由
$ f'_r(x_0; h) = op("inf") \{ y | (h, y) in cal(R)(op("epi") f; (x_0, f(x_0))) \} $
给出；其上图闭，方向函数下半连续，且 $x_0$ 为全局极小点当且仅当 $f'_r(x_0; h) >= 0$ 对所有 $h$ 成立。

#definition[外二阶切集][在 $x$ 处沿 $u$ 的外二阶切集为
$ T^2(S; x, u) = lr(\{ v | exists (t_k) (w_k), t_k > 0 and t_k -> 0 and w_k -> v and x + t_k u + 1/2 t_k^2 w_k in S \}) . $
它闭，且若非空则 $u in T_B(S; x)$；零方向满足 $T^2(S; x, 0) = T_B(S; x)$，并对 $u$ 的非负伸缩呈平方齐次。]

#theorem[多面体二阶切集][设 $P = lr(\{ y | forall i, L_i y <= b_i \})$ 为实赋范空间中的多面体，$x in P$。则对每个方向 $u$，
$ T^2(P; x, u) = T_B(lr(T_B(P; x)); u) , $
且内、外二阶切集相等；换言之，在 $L_i x = b_i$ 且 $L_i u = 0$ 的主动约束上，切向量 $v$ 恰须满足 $L_i v <= 0$。]

其要点是把零阶与一阶主动项分开：一阶项决定 $T_B(P; x)$，二阶项只在 $L_i u = 0$ 的约束上继续起作用；反过来沿线性化多面体的方向拼接即可得到所需抛物曲线。

在实 Hilbert 空间 $H$ 中，对广义实值函数 $phi$ 定义 Moreau–Yosida 包络与预解集
$ e_tau phi(x) = op("inf")_z lr( phi(z) + 1/(2tau) norm(z - x)^2 ) ,$
$ J_tau phi(x) = op("argmin")_z lr( phi(z) + 1/(2tau) norm(z - x)^2 ) . $
当 $J_tau phi(x)$ 为单点集时，记其元素为 $op("prox")_(tau phi)(x)$。

#theorem[Moreau–Yosida 正则性][若 $phi$ 为真、下半连续、凸函数且 $tau > 0$，则 $J_tau phi(x)$ 为单点，$e_tau phi$ 在每点 Fréchet 可微，且
$ "grad" e_tau phi(x) = 1/tau lr(x - op("prox")_(tau phi)(x)) ; $
该梯度 $tau^(-1)$-Lipschitz，并成立 Moreau 分解与包络恒等式
$ J_tau phi(x) + tau J_(1/tau) phi^star(x/tau) = x ,$
$ e_tau phi(x) + e_(1/tau) phi^star(x/tau) = (norm(x)^2)/(2tau) . $
更一般地，对 $rho$-凸、下半连续的 $phi$，只要 $1 + rho tau > 0$，邻近点仍唯一，邻近映射的 Lipschitz 常数为 $(1 + rho tau)^(-1)$，而包络梯度公式不变。]

#proof[唯一性来自二次泛函的严格凸性；一阶最优条件 $tau^(-1)(x - p) in partial phi(p)$ 给出预解集的次微分刻画，与共轭次微分互换即得 Moreau 分解。对包络作差分并利用邻近算子的非扩张性，得到梯度公式及 Lipschitz 界；$rho$-凸情形把 $phi - (rho/2) norm(dot)^2$ 化为凸函数，并吸收因子 $1 + rho tau$。]

对集值映射 $K : H -> cal(P)(H)$ 与算子 $A : H -> H$，拟变分不等式要求 $x in K(x)$ 且 $chevron.l A(x), y - x chevron.r >= 0$ 对所有 $y in K(x)$ 成立。若 $K(x)$ 非空闭凸，令 $T_gamma(x) = P_(K(x))(x - gamma A(x))$，则 Noor 刻画表明 $x$ 为解当且仅当 $x = T_gamma(x)$。当 $A$ 为 $mu$-强单调且 $L$-Lipschitz、投影关于参数 Lipschitz 常数为 $lambda$ 时，条件
$ lambda + sqrt(1 - mu^2/L^2) < 1 $
保证唯一可解；步长满足
$ abs(gamma - mu/L^2) < sqrt(mu^2 - L^2 lambda(2 - lambda))/L^2 $
时，$T_gamma$ 为严格压缩。相邻的次微分机制还给出可分离函数的坐标分解、二阶次微分的强凸下界与强度量正则性、邻近正则集上度量投影的局部唯一性，以及 Robinson–Ursescu 度量正则性和图收敛与 Painlevé–Kuratowski 集合收敛的等价。

#theorem[半代数 KL 定理][设 $phi : bb(R)^n -> overline(bb(R))$ 不取 $-infinity$，且其图像 $lr(\{ (x, t) | phi(x) = t \})$ 为半代数集。则 $phi$ 在每个有限点满足幂型次微分 Kurdyka–Łojasiewicz 不等式，因而是次微分 KL 函数；半代数性对求和、线性拉回与半代数指标封闭。进一步，与 $abs(w)^q$（$q > 1$）的可分离幂扰动保持该性质，而收缩因子趋于 $0$ 的递归非精确包络保持求和性。]
