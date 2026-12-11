== 强连续半群：构造、逼近、稳定性与遍历

设 $X$ 为赋范空间。一族有界线性算子 $(S(t))_(t >= 0)$ 称为 $X$ 上的强连续半群，若 $S(0) = "id"$，$S(s+t) = S(s) S(t)$，且对每个 $x in X$ 有 $S(t) x -> x$（$t -> 0^+$）。其无穷小生成元是线性算子 $A$，定义域由使 $t^(-1) (S(t) x - x)$ 在 $t -> 0^+$ 时有极限的 $x$ 组成。若存在 $M >= 1$ 与 $omega in bb(R)$ 使 $norm(S(t)) <= M e^(omega t)$，则称 $(omega, M)$ 为增长界。

#definition[预解式与 Yosida 逼近][对闭算子 $A$，记 $rho(A)$ 为使 $lambda "id" - A$ 为双射的 $lambda$ 全体，并令 $R(lambda, A) = (lambda "id" - A)^(-1)$。对 $mu > omega$ 置 $A_mu = mu (mu R(mu, A) - "id")$。]

半群的基本构造包括时间重标度、直积、不变子空间上的限制以及沿连续线性等价的相似搬运：它们分别把生成元变为 $c A$、按坐标作用、限制在闭不变子空间上，并保持增长界。对偶与伴随半群是另一类构造：在自反空间上，对偶半群仍为强连续半群；Hilbert 空间上由内积得到的伴随半群满足 $norm(S(t)^dagger) = norm(S(t))$，其生成元正是 $A$ 的伴随，预解式满足 $R(lambda, A^dagger) = R(overline(lambda), A)^dagger$，谱与预解集也相互对应。

#theorem[Yosida 逼近与 Trotter–Kato 定理][设 $S$ 的增长界为 $(omega, M)$。则对 $mu > max(omega, 0)$ 与 $t >= 0$ 有 $norm(e^(t A_mu)) <= M e^(t mu omega / (mu - omega))$；当 $mu -> +infinity$ 时 $A_mu x -> A x$（$x in D(A)$），且 $e^(t A_mu) x -> S(t) x$ 在每个紧时间区间上一致。若半群 $S$ 与族 $T_i$ 具有公共增长界，且在某个 $mu_0 > omega$ 处 $R(mu_0, A_(T_i)) x -> R(mu_0, A) x$，则 $T_i(t) x -> S(t) x$ 在紧时间区间上一致；反之，沿可数生成的滤子，点态收敛蕴含预解式收敛。]

闭凸集的不变性同样由预解式刻画：闭凸集 $C$ 在所有 $S(t)$ 下不变，当且仅当它在所有 $mu R(mu, A)$（$mu > max(omega, 0)$）下不变；闭凸锥情形可把 $mu R(mu, A)$ 换成 $R(mu, A)$。

#theorem[Duhamel 公式与非齐次问题][设 $A$ 生成 Banach 空间上的强连续半群，$f$ 在 $[0, infinity)$ 上连续。则 $u(t) = S(t) x + integral_0^t S(t - s) f(s) dif s$ 是 $u' = A u + f$、$u(0) = x$ 的唯一温和解；若 $x in D(A)$、$f(s) in D(A)$ 且 $s mapsto A f(s)$ 连续，则它是经典解。]

有界扰动 $B$ 的生成元是 $A + B$，增长界为 $(omega + M norm(B), M)$；若 $B$ 与每个 $S(t)$ 交换，则增长界改进为 $(omega + norm(B), M)$，且 $S(t)$ 可展开为 Dyson–Phillips 迭代积分级数，在算子范数下收敛并带阶乘余项估计。同类的变易常数公式给出抽象边界控制系统的 Fattorini 温和解与常定义域非自治发展族的 Kato 理论；后者的 Duhamel 解连续，并在生成元具有 Lipschitz 导数时具有经典正则性。

#theorem[稳定性的谱刻画][设 $S$ 为复 Hilbert 空间上一致有界的复线性强连续半群，生成元为 $A$。则 $S$ 一致指数稳定当且仅当 $i bb(R) subset rho(A)$ 且 $norm(R(i omega, A))$ 关于 $omega$ 一致有界；对任意 $alpha > 0$，$S$ 为 $alpha$ 阶多项式稳定当且仅当 $i bb(R) subset rho(A)$ 且 $norm(R(i omega, A)) = O((1 + abs(omega))^alpha)$。]

在 Banach 空间上，一致指数稳定等价于每个轨道的 $p$ 次幂范数在 $(0, infinity)$ 上可积（$1 <= p < infinity$）。若 $A$ 有紧预解式，则谱为纯点谱；若压缩半群满足 $sigma(A) inter i bb(R)$ 可数且 $A$ 没有纯虚特征值，则它强稳定。指数二分由与半群交换的幂等投影刻画，并在 Banach 空间上等价于时间一算子的谱不交单位圆。解析性方面，一致有界半群为有界解析半群当且仅当 $norm(A S(t)) <= C / t$（$t > 0$），此时 $-A$ 是某个角度的扇形算子。

#theorem[平均遍历定理][设 $S$ 是 Banach 空间上一致有界的强连续半群，$C(t) x = t^(-1) integral_0^t S(s) x dif s$。则 $C(t) x$ 收敛的 $x$ 构成闭子空间，它是不动点子空间与生成元值域闭包的直和；$C(t) x$ 收敛当且仅当 Abel 平均 $lambda R(lambda, A) x$ 收敛，且二者极限相同。]

Eberlein 的抽象形式把这一结论推广到有界交换凸算子半群：若轨道相对弱紧，则按左整除定序的网强收敛到一个幂等投影，其值域是公共不动点集。对具有相对紧轨道的强连续群，双侧 Cesàro 平均给出平均遍历投影，相应的 Bohr–Fourier 投影族给出可数谱支集与谱合成。

双连续半群理论把上述框架搬到 Saks 空间上：在混合拓扑中强连续且范数局部等度连续的半群具有双闭且双稠定的生成元，其预解式由 Laplace 积分给出，并满足相应的 Lumer–Phillips 型生成定理。一致有界的强连续余弦算子族通过 Weierstrass 公式 $W(t) x = integral K_t(s) C(s) x dif s$ 给出强连续半群，二者生成元相同。

#example[阻尼二阶方程][设 $j : V -> H$ 为单射连续线性映射，$L$ 为 $V$ 上的闭算子，$B$ 为 $H$ 上的有界算子，则 $u'' + L u + B u' = 0$ 化为能量空间上的二分量一阶系统，其生成元定义域为 $D(L) times "range"(j)$。]
