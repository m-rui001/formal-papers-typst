== 加权 $overline(partial)$ 算子的形式伴随、Hörmander 估计与 Friedrichs 逼近

设 $iota$ 为有限全序指标集，$bb(C)^iota$ 的坐标记为 $z = (z_j)_(j in iota)$，$dif mu$ 为其上的 Lebesgue 测度。给定实值权函数 $phi$，以 $L^2(e^(-phi) dif mu)$ 记关于测度 $e^(-phi(z)) dif mu(z)$ 平方可积的函数空间。当 $phi$ 连续时，连续紧支撑函数属于该空间，而其中的元素均局部可积，故可在其上取分布导数。

#definition[扭转 Wirtinger 导数与加权形式伴随][
设 $phi in C^2(bb(C)^iota, bb(R))$。对光滑函数 $w$ 与 $j in iota$，令
$ delta_j^phi w = frac(partial w, partial z_j) - frac(partial phi, partial z_j) w. $
对 $(0,1)$ 型形式 $f = (f_j)_(j in iota)$，令
$ theta.alt_phi^((1)) f = - sum_(j in iota) delta_j^phi f_j; $
一般地，对系数由有限子集 $K subset iota$ 标记的 $(0,q+1)$ 型形式，令
$ (theta.alt_phi f)_K = - sum_(j in.not K) (-1)^(m(j,K)) delta_j^phi f_(K union \{j\}), $
其中 $m(j,K)$ 为 $K$ 中小于 $j$ 的指标个数。
]

若 $phi$ 与 $w$ 在开集 $U$ 上为 $C^n$，且 $m + 1 <= n$，则 $delta_j^phi w$ 在 $U$ 上为 $C^m$。

#lemma[Levi 换位子与加权分部积分][
设 $phi$ 与 $w$ 在 $z$ 处二阶可微，则
$ e^(phi(z)) frac(partial, partial z_j)(e^(-phi) w)(z) = (delta_j^phi w)(z), $
且
$ lr([delta_j^phi, frac(partial, partial overline(z_k))]) w = cal(L)_phi(z)(e_k, e_j) w(z), $
其中 $cal(L)_phi$ 为 $phi$ 的 Levi 形式，$e_j$ 为第 $j$ 个坐标方向。若 $u$、$w$ 在开集 $U$ 上为 $C^1$ 且其中之一紧支撑于 $U$，则 $-delta_j^phi$ 是 $frac(partial, partial overline(z_j))$ 关于 $e^(-phi) dif mu$ 的伴随；因而 $theta.alt_phi^((1))$ 及其一般次数的变体是 $overline(partial)$ 的加权形式伴随。
]
#proof[前两式由 Leibniz 法则与二阶导数的对称性直接算出；伴随性则是对 $integral u overline(frac(partial w, partial overline(z_j))) e^(-phi) dif mu$ 分部积分，支撑条件使边界项消失。]

#theorem[Morrey–Kohn–Hörmander 恒等式与 Hörmander 加权估计][
设 $U subset bb(C)^iota$ 为开集，$phi$ 在 $U$ 上为 $C^2$，$f$ 为紧支撑于 $U$ 的 $C^2$ 的 $(0,q+1)$ 型形式。则 $overline(partial) f$ 与 $theta.alt_phi f$ 的加权 $L^2$ 范数平方之和可表示为 $sum_(j,K) integral abs(delta_j^phi f_K)^2 e^(-phi) dif mu$ 与一个由 Levi 形式给出的曲率项之和。若 Levi 形式满足下界
$ "Re" cal(L)_phi(z)(v,v) >= c(z) sum_(j in iota) abs(v_j)^2, quad z in U, $
其中 $c$ 在 $U$ 上连续，则 $integral_U c(z) norm(f(z))^2 e^(-phi(z)) dif mu(z)$ 被 $overline(partial) f$ 与 $theta.alt_phi f$ 的加权 $L^2$ 范数平方之和控制；$q = 0$ 即 $(0,1)$ 型形式的相应估计。
]
#proof[展开 $integral norm(theta.alt_phi f)^2 e^(-phi) dif mu$，用 Levi 换位子把交叉项改写为 Levi 形式与 $f$ 的配对，即得恒等式；舍去其中非负的平方项便得到估计。]

#example[Bargmann–Fock 权与平坦权][
权 $phi(z) = sum_(j in iota) abs(z_j)^2$ 在 $bb(C)^iota$ 上为 $C^2$ 且满足 $c = 1$ 的严格 Levi 下界，故上述估计非空。反之，当 $iota$ 非空时，平坦权 $phi = 0$ 不给出全局 $L^2$ 强制性：不存在常数 $c_0 > 0$，使 $c_0 sum_j integral norm(f_j)^2 dif mu$ 对所有紧支撑 $C^2$ 形式都被无权的 $(0,2)$ 旋度项与 $norm(theta.alt_0^((1)) f)^2$ 控制，这由伸缩 $z mapsto lambda z$ 时两端的缩放阶数不同可见。
]

设 $phi$ 连续，记 $cal(H)_phi$ 为 $L^2(e^(-phi) dif mu)$ 中在 $bb(C)^iota$ 上分布意义下 $overline(partial)$ 闭的 $(0,1)$ 型形式所成的子空间。它是闭的 Hilbert 子空间，其元素恰为与所有紧支撑光滑测试函数的配对恒为零者。紧支撑 $C^2$ 函数的 $overline(partial)$ 梯度属于 $cal(H)_phi$；在 $bb(C)^2$ 上 $cal(H)_phi$ 非平凡，并且存在不属于它的元素。

#theorem[Friedrichs 逼近与全局加权强制性][
设 $g in cal(H)_phi$ 的弱 $theta.alt_phi^((1))$ 散度为 $theta$，$chi$ 为光滑紧支撑实值截断函数。则 $chi g$ 的卷积磨光满足磨光后的 Hörmander 加权估计，其交换子项在磨光半径趋于零时消失。设 $c >= c_0 > 0$ 在 $bb(C)^iota$ 上成立，$psi$ 为紧支撑 $C^2$ 的 $(0,1)$ 型形式，$Psi$ 为 $psi$ 在 $cal(H)_phi$ 上的正交投影。则 $Psi$ 与 $psi$ 对任意 $f in cal(H)_phi$ 的配对相同，其弱 $theta.alt_phi^((1))$ 散度为 $theta.alt_phi^((1)) psi$，且 $integral c(z) norm(Psi(z))^2 e^(-phi(z)) dif mu(z)$ 被 $overline(partial) Psi$ 与 $theta.alt_phi^((1)) psi$ 的加权 $L^2$ 范数平方之和控制；特别地，$theta.alt_phi^((1)) psi$ 与 $cal(H)_phi$ 中元素配对时满足 Cauchy–Schwarz 对偶估计。
]
#proof[先对截断形式 $chi g$ 作卷积磨光，磨光核的一阶矩估计给出交换子的一致控制；令磨光半径趋于零，再令 $chi$ 沿径向趋于 $1$，由弱紧性得到全局估计。投影的配对与散度性质则由 $cal(H)_phi$ 的闭性及加权分部积分推出。]

#theorem[单位球的一致全纯支撑隆起][
设 $B subset bb(C)^(n+1)$ 为欧氏单位球，$p$ 为其边界点。则存在在 $p$ 处对 $B$ 作扇形与切缝锥形 bumping 得到的严格嵌套伪凸区域 $Omega_"half" subset Omega_"star"$，其配套的整全纯线性支撑函数为 $Phi(z) = chevron.l p, z - p chevron.r$，且相应的几何与解析数据可取得与 $p$ 无关的一致常数。
]
#proof[在 $p$ 处取以支撑超平面为底的切缝锥，并用 $Phi$ 的水平集作截断，即得嵌套的伪凸区域；支撑函数的线性性使所得估计对 $p$ 一致。]
