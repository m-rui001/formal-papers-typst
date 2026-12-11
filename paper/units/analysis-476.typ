== 分裂复数、Smirnov 域与次调和逼近

实分裂复数代数 $bb(R)[omega] = lr(\{ x + y omega : x, y in bb(R) \})$ 满足 $omega^2 = 1$。按坐标赋予欧氏内积后，它是二维实内积空间，与 $bb(R)^2$ 线性等距同构。

#theorem[范数的乘法界][对任意 $z, w in bb(R)[omega]$，有 $ norm(z w) <= sqrt(2) norm(z) norm(w) $，且常数 $sqrt(2)$ 不可改进。]

#proof[在幂等坐标下乘法逐分量进行，欧氏范数与 $max(abs(u), abs(v))$ 相差至多 $sqrt(2)$ 倍；取 $z = w = 1 + omega$ 见等号。]

幂等坐标 $x + y omega mapsto (x + y, x - y)$ 给出代数同构 $bb(R)[omega] tilde.equiv bb(R) times bb(R)$。借此逐分量地定义偏序、格运算与上、下确界，得到 Dedekind 完备的格序环；双曲模为 $abs(x + y omega)_k = abs(x + y) e_+ + abs(x - y) e_-$，其中 $e_+ = (1 + omega)/2$、$e_- = (1 - omega)/2$，可逆元的逆与零因子上的伪逆也由幂等坐标显式给出。

在右楔 $W_+ = lr(\{ x + y omega : x > 0, x^2 - y^2 > 0 \})$ 上，双曲极半径 $rho(z) = sqrt(x^2 - y^2)$ 与双曲极角 $theta(z) = (log(x + y) - log(x - y)) / 2$ 给出唯一的分解 $z = rho(z) e^(omega theta(z))$，其中 $e^(omega t) = cosh t + omega sinh t$。开双曲环 $lr(\{ x + y omega : x > 0, a < x^2 - y^2 < b \})$ 单连通当且仅当 $a < b$ 且 $b > 0$。

曲线 $gamma : bb(R) -> bb(C)$ 在 $[a, b]$ 上连续且有界变差时称为可求长路径，其长度 $L(gamma)$ 是全变差。弧长测度与 Banach 空间值的围道积分沿单位速率的自然参数化定义，绝对连续时围道积分就是 $integral_a^b f(gamma(t)) gamma'(t) dif t$。基本估计是 $norm(integral_gamma f(z) dif z) <= norm(f)_(L^infinity(gamma)) L(gamma)$。可求长 Jordan 曲线的弧长测度与曲线迹上的一维 Hausdorff 测度一致。闭曲线上两点的较短弧长不超过弦长的常数倍时，称其为 Lavrentiev 曲线；其迹是 Ahlfors–David 正则集，任意两条 Lavrentiev 曲线有一致的 Cauchy 控制。

#theorem[可求长 Jordan 曲线上的 Cauchy–Goursat 定理][设 $gamma$ 是有界变差的 Jordan 曲线，$f$ 在它所围成的区域上全纯并具有使围道积分有意义的边界行为，则 $integral_gamma f(z) dif z = 0$。]

#proof[用一致 Cauchy 控制把曲线分割成小弧，在每段上应用局部 Cauchy 定理，再令分割加细。]

设 $Omega$ 是由可求长 Jordan 曲线围成的正向区域。$H^infinity(Omega)$ 是 $Omega$ 上的有界全纯函数类，非切向极限与边界迹借助 Stolz 锥定义。单位圆盘上处处不为零、径向边界值几乎处处非零且 Poisson 缺陷为零的全纯函数称为外函数。若存在保角 Jordan 参数化 $phi$ 使 $phi'$ 为外函数，则称 $Omega$ 为 Smirnov 域；$E^1(Omega)$ 是使 $integral_0^(2 pi) norm(f(phi(r e^(i t))) phi'(r e^(i t))) dif t$ 对 $r in (0, 1)$ 一致有界的全纯函数类。单位圆盘是 Smirnov 域。

设 $alpha < 1$。$cal(P)(alpha)$ 是单位圆盘上满足 $p(0) = 1$ 且 $op("Re") p(z) >= alpha$ 的全纯函数类，$cal(P) = cal(P)(0)$。

#theorem[McCarty 对数导数估计][设 $0 <= alpha < 1$，$p in cal(P)(alpha)$，$p'(0) = 2 b (1 - alpha)$ 且 $norm(b) <= 1$。则对每个 $norm(z) < 1$，$norm(z p'(z) / p(z))$ 不超过由 $alpha$、$b$ 与 $norm(z)$ 显式给出的量，且此界最佳。]

#proof[把 $p$ 用 Schwarz 映射参数化，问题化为正实部函数的对数导数估计。极值函数是有理函数 $p_(alpha, b)(z) = frac(1 + (overline(b) + (1 - 2 alpha) b) z + (1 - 2 alpha) z^2, 1 + (overline(b) - b) z - z^2)$，它在实半径上取等号；一般复 $b$ 的情形由旋转伸缩得到。]

设 $Phi$ 在单位圆盘上全纯、单射且 $Phi(0) = 1$。规范化解析函数 $f$ 称为 $Phi$-星形的，若 $z f'(z) / f(z) in Phi(bb(D))$；半径 $r$ 的圆盘上的情形由 $z mapsto f(r z) / r$ 归约。函数族 $cal(M)$ 的星形半径是使 $cal(M)$ 中每个函数都在半径 $r$ 的圆盘上 $Phi$-星形的 $r in (0, 1]$ 的上确界，常由半径多项式在 $(0, 1)$ 内的最小根给出。经典核包括阶 $alpha$ 核 $frac(1 + (1 - 2 alpha) z, 1 - z)$、双纽核 $sqrt(1 + z)$、抛物核、指数核 $e^z$、正弦核 $1 + sin z$ 与强星形核 $((1 + z) / (1 - z))^gamma$ 等。

#proposition[经典核的像与圆盘判据][
  - 阶 $alpha$ 核的像恰是半平面 $lr(\{ w : op("Re") w > alpha \})$；
  - 双纽核的像是 $lr(\{ w : norm(w^2 - 1) < 1, op("Re") w > 0 \})$，包含圆盘 $norm(w - 1) < sqrt(2) - 1$；
  - 抛物核的像是 $lr(\{ w : norm(w - 1) < op("Re") w \})$，当 $frac(1, 2) < a <= frac(3, 2)$ 且 $R <= a - frac(1, 2)$ 时包含圆盘 $norm(w - a) < R$；
  - 指数核的像是 $lr(\{ w != 0 : norm(log w) < 1 \})$；
  - 当 $0 < gamma <= 1$ 时，强星形核的像是扇形 $lr(\{ w != 0 : abs(op("arg") w) < gamma pi / 2 \})$，包含满足 $R <= a sin(gamma pi / 2)$ 的圆盘 $norm(w - a) < R$；
  - 其余各核有类似的像与圆盘判据。
]

$f$ 属于 $Phi$-凸类当且仅当 $z f'(z)$ 属于 $Phi$-星形类。对指数核，每个 $h in cal(P)$ 经 Cayley–Schwarz 变换 $w$ 给出指数星形类中的函数，使 $z f'(z) / f(z) = e^(w(z))$；指数凸类中则由 $1 + z f''(z) / f'(z) = e^(w(z))$ 实现。取 $h(z) = (1 + z^n) / (1 - z^n)$ 即得 $e^(z^n)$，前几个 Taylor 系数由 $h$ 的系数显式给出；对数系数猜想断言 $abs(gamma_n) <= 1 / (2 n)$。

平面次调和函数是在 $bb(C)$ 上多重次调和且不恒为 $-infinity$ 的函数；连续函数 $phi$ 次调和当且仅当圆均值不等式 $phi(z) <= frac(1, 2 pi) integral_0^(2 pi) phi(z + r e^(i t)) dif t$ 恒成立。若对每个 $epsilon > 0$ 都有 $u(z) <= C + norm(z)^(rho + epsilon)$，则称 $u$ 的增长阶至多 $rho$。Yulmukhametov 意义下的逼近要求：除去一族半径可和、尾半径和为 $o(R^(rho - beta))$ 的圆盘之后，$u$ 与整函数 $F$ 的对数模在外部区域上相互控制；实仿射调和势被 $e^(a z + b)$ 逼近，多项式的对数模也有相应的整函数逼近。这些假设都是尖锐的：恒为 $-infinity$ 的函数没有逼近，$e^(norm(z))$ 没有有限增长阶，尾半径和的指数也不能改进。

#theorem[Ransford 粘合引理][设 $S subset U$ 是复赋范空间 $V$ 中的开集，$u$ 在 $U$ 上多重次调和，$v$ 在 $S$ 上多重次调和，且对每个 $zeta in U inter partial S$ 有 $limsup_(z -> zeta, z in S) v(z) <= u(zeta)$。则在 $S$ 上取 $max(u, v)$、在 $U without S$ 上取 $u$ 所得的函数在 $U$ 上多重次调和。]

#proof[在单位圆盘上用边界数据的 Poisson 调和延拓作上界比较，再局部应用极大值原理。]

对二阶连续可微函数，$Delta u >= 0$ 与多重次调和等价。径向函数满足 $Delta h(norm(z)) = h''(norm(z)) + h'(norm(z)) / norm(z)$，而 $g(log norm(z))$ 次调和当且仅当 $g$ 凸；连续多重次调和函数的孤立奇点可去。由此，$e^(sqrt(norm(z)))$ 与在圆盘内取常数、外部取 $exp(log norm(z) / log log norm(z))$ 的分段径向势都是次调和的。

#theorem[穿孔引理][设 $u$ 在 $bb(C)$ 上连续且次调和，$lr(\{ bb(D)(a_k, r_k) \})$ 是局部有限的两两不交的圆盘族，使得 $z mapsto u(z) - frac(m_k, 4) norm(z - a_k)^2$ 在 $bb(D)(a_k, r_k)$ 上严格次调和。则存在 $bb(C)$ 上的次调和函数，它在每个圆盘之外等于 $u$，在圆盘之内由 $u$ 的 Poisson 调和延拓与一个在中心取 $-infinity$ 的局部模型粘合而成。]

#proof[逐个圆盘比较 Poisson 延拓与局部模型并应用粘合引理；局部有限性保证整体次调和。]
