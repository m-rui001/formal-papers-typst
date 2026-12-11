== 泊松随机积分、Skorokhod 反射与尺度函数

设 $(L, cal(L))$ 为可测空间，$ell$ 为其上的测度。$L$ 上全体测度构成的空间带有由强度 $ell$ 决定的泊松律，其拉普拉斯泛函由指数公式给出。保持 $ell$ 的映射 $T : L -> L$ 诱导配置空间上的推移，它保持泊松律。强度有限时，空配置的概率为 $exp(-ell(L))$；强度为 $ell_1$ 与 $ell_2$ 的两个独立泊松律的叠加恰为强度 $ell_1 + ell_2$ 的泊松律。

#definition[泊松可积与泊松随机积分][可测函数 $f : L -> bb(R)$ 称为关于 $ell$ 泊松可积，若 $integral_L min(abs(f(x))^2, 1) dif ell(x) < infinity$。对 $sigma$-有限的 $ell$，泊松随机积分 $I_ell(f)$ 是配置空间上的可测函数，由小跳的补偿积分与大跳积分之和定义。]

#theorem[泊松积分的补偿表示与等变性][设 $ell$ 为有限测度，$f$ 关于 $ell$ 泊松可积。则对几乎处处的配置 $theta$，
$ I_ell(f)(theta) = integral f dif theta - integral_(lr(\{x | abs(f(x)) <= 1\})) f(x) dif ell(x) $；
特别地，对满足 $ell(A) < infinity$ 的可测集 $A$，有 $I_ell(bold(1)_A)(theta) = theta(A) - ell(A)$。若 $T$ 保持 $ell$，则 $x mapsto f(T(x))$ 的泊松积分等于 $I_ell(f)$ 与推移的复合。有限族泊松可积函数的线性组合的特征函数由 $ell$ 上的补偿指数积分给出。]

#proof[按跳幅大小分解配置后逐项计算即可得到补偿表示与示性函数公式；等变性由泊松律在保测推移下的不变性推出，指数公式则由泊松律的拉普拉斯泛函得到。]

#definition[Skorokhod 反射][设 $y : bb(R) -> bb(R)$，$z_0 >= 0$。调节过程与反射轨道分别定义为
$ I(t) = max(0, -(op("inf")_(s in [0, t]) y(s) + z_0)) $，$ Z(t) = z_0 + y(t) + I(t) $。]

对右连续有左极限的 $y$，若 $y(0) = 0$ 且 $z_0 >= 0$，则 $(Z, I)$ 是半直线上的 Skorokhod 问题的唯一解：$Z >= 0$，$I$ 单调右连续且 $I(0) = 0$，$Z = z_0 + y + I$，而 $I$ 只在 $Z = 0$ 处增长。映射 $(z_0, y) mapsto I$ 关于一致范数是 $1$-Lipschitz 的，而 $Z$ 关于初值与路径增量单调；若 $y$ 在 $t$ 处有右导数 $r$，则 $Z$ 在 $t$ 处的右导数为 $cases(r & "若" Z(t) > 0, max(r, 0) & "若" Z(t) = 0)$。反射轨道在正游程上与 $y$ 同步增长，在 $Z = 0$ 处只作必要的推动。以累积输入 $x$ 与单位释放速率驱动的存储量满足边界积分方程 $ z(t) = z_0 + (x(t) - t) + integral_0^t bold(1)_{z(s) = 0} dif s $，而调节过程的跳满足 $I(t) - I(t^-) = max((x(t) - x(t^-)) - Z(t^-), 0)$。

在闭区间 $[a, b]$ 上，双侧推移由显式公式给出
$ Xi(t) = max(min(max(x(0) - b, 0), op("inf")_(u in [0, t]) (x(u) - a)), op("sup")_(s in [0, t]) min(x(s) - b, op("inf")_(u in [s, t]) (x(u) - a))) $，
反射轨道为 $Gamma(t) = x(t) - Xi(t)$。

#theorem[双侧反射的稳定性与分解][设 $a < b$，$x$ 在 $[0, T]$ 上连续。则 $Gamma$ 取值于 $[a, b]$，$Xi$ 连续且有界变差；推移关于一致范数是 $1$-Lipschitz 的，反射是 $2$-Lipschitz 的，两者常数皆最优。将 $Xi$ 作 Jordan 分解得到连续单调的调节过程 $L, U$，满足 $U - L = Xi$ 与 $Gamma = x + L - U$，且 $(Gamma, L, U)$ 是双侧 Skorokhod 问题的唯一解。若驱动路径为 $z_0 + integral_0^t mu(s, Z(s)) dif s + x(t) - x(0)$，其中 $mu$ 连续且局部 Lipschitz，则相应的双侧反射常微分方程有唯一的连续解。]

#proof[显式公式给出因果性与稳定性估计，连续性由公式中的运行下确界得到；调节过程由全变差的 Jordan 分解构造，唯一性由 Tanaka 型论证给出，反射常微分方程的解则由 Bielecki 范数下的压缩映射得到。]

#definition[r-尺度函数][设 $psi : bb(R) -> bb(R)$，$r >= 0$，并记右逆 $Phi(r) = op("sup") lr(\{w >= 0 | psi(w) <= r\})$。函数 $W : bb(R) -> bb(R)$ 称为 $psi$ 在速率 $r$ 处的尺度函数，若 $W$ 在 $(-infinity, 0)$ 上为零、在 $[0, infinity)$ 上非负连续，且对一切 $w > Phi(r)$ 有 $integral_0^infinity e^(-w y) W(y) dif y = 1 / (psi(w) - r)$。]

#theorem[尺度函数的存在唯一性与流出公式][设 $L$ 为谱负 Lévy 过程，其 Laplace 指数 $psi$ 满足 $psi(0) = 0$ 且在 $+infinity$ 处发散。则对每个 $r > 0$ 存在唯一的 $r$-尺度函数 $W^{(r)}$，并且 $log W^{(r)}$ 在 $(0, infinity)$ 上为凹函数。记 $K^{(r)}(x) = 1 + r integral_0^x W^{(r)}(y) dif y$，则对 $0 <= x <= u$ 与 $u > 0$，
$ bb(E)_x[e^(-r tau_u^+)] = W^{(r)}(x) / W^{(r)}(u) $，$ bb(E)_x[e^(-r tau_0^-)] = K^{(r)}(x) - (r / Phi(r)) W^{(r)}(x) $；
对反射过程的首达时刻有 $bb(E)[e^(-r tau^("inv")(u))] = K^{(r)}(z) / K^{(r)}(u)$。]

#proof[存在性由首次流出概率的 Laplace 变换构造，唯一性由 Laplace 变换的唯一性得到；双侧流出公式由强 Markov 性与尺度函数的定义推出，反射公式则是更新方程的解。]

尺度函数理论建立在谱单侧过程的首次通过理论之上。若 $psi(theta) = q > 0$ 且 $a > 0$，则首次严格上穿时刻 $tau_a^+$ 可测，并且 $bb(E)[e^(-q tau_a^+)] = e^(-theta a)$；在独立的速率为 $q$ 的指数时刻，运行上确界的尾为 $e^(-theta a)$，其期望为 $1/theta$。右逆 $Phi$ 在 $[0, infinity)$ 上连续且严格递增，并在 $+infinity$ 处发散；尺度函数满足更新方程 $W^{(r)}(x) = W_0(x) + r integral_0^x W_0(y) W^{(r)}(x - y) dif y$，并在 $r arrow.b 0$ 时逐点收敛到 $0$-尺度函数 $W_0$。

参数化族给出具体的例子。Gamma 从属过程的 Lévy 密度为 $(a / x) e^(-x / b)$，其 Laplace 指数为 $a log(1 + b lambda)$；逆高斯从属过程的密度为 $(delta / sqrt(2 pi x^3)) e^(-gamma^2 x / 2)$，Laplace 指数为 $delta (sqrt(gamma^2 + 2 lambda) - gamma)$。谱正 $alpha$-稳定的 Lévy 测度为 $sigma x^(-(alpha + 1)) dif x$，其中 $0 < alpha < 2$；当 $alpha < 1$ 时它有限变差，当 $alpha >= 1$ 时无限变差。Tempered 稳定测度与 CGMY 测度的特征指数同样具有显式闭式。
