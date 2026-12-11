== 分位数损失与分位数平均的协调性

设 $tau in (0,1)$。水平为 $tau$ 的分位数损失（又称折线损失）定义为
$ rho_tau (x) = x (tau - bb(1)_(x <= 0)) = cases(tau x & "若" x >= 0, (tau - 1) x & "若" x < 0) $。
它逐点等于 $max(tau x, (tau - 1) x)$，因而是次可加的。记
$ c_tau = max(tau, 1 - tau) $ 与 $ C_tau = max((1 - tau) / tau, tau / (1 - tau)) $，则对一切实数 $x$ 有
$ (1 - c_tau) abs(x) <= rho_tau (x) <= c_tau abs(x) $，并且 $ rho_tau (-x) <= C_tau rho_tau (x) $。
对坐标求和得到向量分位数损失 $ rho_(tau, I) (x) = sum_(i in I) rho_tau (x_i) $，三角不等式与符号反转不等式逐坐标继承。两个常数都是最优的：在 $tau = 1/4$ 时 $c_tau = 3/4$、$C_tau = 3$，并在 $x = 4$ 处取到等号。

Knight 恒等式把平移后的损失之差分解为线性斜率项与两个非负的边界超额项：
$ rho_tau (z - theta.alt) - rho_tau (z - theta) = (theta.alt - theta)(bb(1)_(z <= theta) - tau) + R(z, theta, theta.alt) $，其中 $R >= 0$。
对概率空间上可积的随机变量 $Z$ 取期望即得期望形式的恒等式，这是分位数 $M$-估计论证的核心。

#theorem[总体分位数刻画][设 $Z$ 为概率测度 $mu$ 上的实随机变量。若
$ mu(Z < theta) <= tau <= mu(Z <= theta) $，则 $theta$ 使
$ theta.alt |-> integral rho_tau (Z - theta.alt) dif mu $ 在 $bb(R)$ 上取最小值。]

#proof[将 Knight 恒等式取期望：线性项的期望由两个尾概率之差控制，其符号与 $theta.alt - theta$ 相反，边界超额项非负，故目标函数在 $theta.alt = theta$ 处不增。]

特别地，下 $tau$-分位数是极小点，满足 $mu(Z <= theta) = tau$ 的精确水平点也是极小点。

设 $I$ 为有限指标集，$ L_I = lr(\{ x in bb(R)^I | x_i = 0 "对" i in.not I \}) $，并设 $P_I$ 为保留 $I$ 中坐标、将其余坐标置零的线性投影。

#theorem[坐标投影的分位数最优性][对 $tau in [0,1]$，$P_I x$ 在 $L_I$ 上极小化 $y |-> rho_(tau, I)(x - y)$；当 $tau in (0,1)$ 时极小点唯一，且该损失在 $L_I$ 上的下确界等于 $rho_(tau, I)(x - P_I x)$。]

#proof[损失按坐标相加，而 $L_I$ 中的 $y$ 在 $I$ 之外不贡献损失，故可逐坐标极小化；唯一性来自 $tau in (0,1)$ 时折线损失在每个坐标上的严格性。]

投影损失随支撑集 $I$ 单调变化，互补坐标投影满足对称差恒等式，并有柯西–施瓦茨型估计
$ rho_(tau, I)(P_I x) <= c_tau sqrt(abs(I)) sqrt(sum_(i in I) x_i^2) $。

下面转向分位数函数本身。记 $Q_mu (u)$ 与 $Q_mu^+ (u)$ 分别为概率测度 $mu$ 的下、上分位数。给定截断水平 $epsilon$ 与不对称权重 $gamma$，$gamma$-不对称分位数平均定义为
$ A_mu^gamma (epsilon) = (Q_mu (gamma epsilon) + Q_mu (1 - epsilon)) / 2 $。
当 $gamma = 1$ 时它就是对称的分位数间中点。它在正仿射变换下等变：若 $0 < b$、$0 < gamma$ 且 $epsilon in (0, 1/(1+gamma)]$，则把 $mu$ 沿 $x |-> a + b x$ 推送后，分位数平均沿同一映射变化。若 $mu$ 在 $(-infinity, 0)$ 上无质量，则 $A_mu^gamma (epsilon) >= 0$。

#definition[参数族的协调性][二元函数 $f(s, alpha)$ 在参数点 $alpha_0$ 处关于指标集 $S$ 具有一致的导数符号，是指对每个 $s in S$，函数 $alpha |-> f(s, alpha)$ 在 $alpha_0$ 处可微，且这些导数或者全非负、或者全非正。单参数测度族 $(mu_alpha)$ 称为在 $alpha_0$ 处 $gamma$-协调的，如果 $(epsilon, alpha) |-> A_(mu_alpha)^gamma (epsilon)$ 关于 $S = [0, 1/(1+gamma)]$ 具有一致的导数符号；$gamma = 1$ 时简称为协调的。在参数集 $A$ 的每一点处 $gamma$-协调，则称为在 $A$ 上 $gamma$-协调。]

再设 $bar(mu)^((k))$ 为 $k$ 重乘积测度在取平均映射 $x |-> (x_1 + dots + x_k)/k$ 下的推送，并令
$ H_mu^((k)) (epsilon, gamma) = A_(bar(mu)^((k)))^gamma (epsilon) $，即对称 $k$ 元 Hodges–Lehmann 分位数平均。若对一切 $k >= 1$ 与 $epsilon in [0, 1/(1+gamma)]$，函数 $alpha |-> H_(mu_alpha)^((k)) (epsilon, gamma)$ 在 $alpha_0$ 处的导数全非负或全非正，则称该族在 $alpha_0$ 处 $gamma$-$U$-协调。

#theorem[典型参数族的协调性][设 $(mu_alpha)$ 为实 Borel 概率测度族。
- 若 $mu_alpha$ 关于 $c(alpha)$ 反射对称且分布函数严格递增，则该族在每个参数点处既协调又 $U$-协调；
- 对任意概率测度 $nu$、$0 < s$ 与 $0 < gamma$，由 $nu$ 沿 $x |-> m + s x$ 推送得到的位置族在每个 $m_0$ 处 $gamma$-协调；
- 若 $nu$ 集中在 $[0, infinity)$ 上，固定 $m$ 与 $s_0 > 0$，则由 $nu$ 沿 $x |-> m + s x$ 推送得到的尺度族在 $s_0$ 处 $gamma$-协调且 $gamma$-$U$-协调；
- 高斯位置族对每个方差 $v >= 0$ 在每个 $m_0$ 处协调且 $U$-协调，高斯方差族对每个 $v_0 > 0$ 亦然；速率为 $1$ 的指数分布沿 $x |-> s x$ 推送所得的尺度族在每个 $s_0 > 0$ 处 $gamma$-协调。]

#proof[反射对称时，下、上分位数满足 $Q_mu (u) + Q_mu^+ (1 - u) = 2c$，对称分位数平均恒等于 $c$，而 $k$ 元平均律仍保持该对称性及分布函数的严格单调性。位置族与尺度族的情形由正仿射等变性给出，非负支撑保证尺度变化时两个分位数同向移动。]

#remark[非负支撑不可去][把速率为 $1$ 的指数分布沿 $x |-> s (x - 1)$ 推送所得的中心化尺度族在 $s = 1$ 处不是协调的，其对称分位数平均在该点不具有一致的导数符号。因此尺度协调性中的非负支撑假设是本质的。]
