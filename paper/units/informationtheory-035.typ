== 相对熵的凸性、变分原理与度量结构

设 $X$ 为可测空间，$mu$、$nu$ 为其上的有限测度。相对熵以 $nu$ 为参考测度度量 $mu$ 的偏离，在 $mu$ 不绝对连续于 $nu$ 时取 $+infinity$。其标量生成元 $phi(x, y) = x log(x / y)$ 在 $y > 0$ 时关于 $x$ 凸，并满足透视不等式
$ (y_1 + y_2) phi((x_1 + x_2) / (y_1 + y_2)) <= y_1 phi(x_1 / y_1) + y_2 phi(x_2 / y_2) ，$
等号仅在 $x_1 y_2 = x_2 y_1$ 时成立；取有限和即得对数和不等式。

#definition[相对熵及其对称化][
  对有限测度 $mu$、$nu$，相对熵 $D(mu parallel nu)$ 定义为其密度比的积分 $integral f log f dif nu$，其中 $f$ 是 $mu$ 关于 $nu$ 的密度。Jeffreys 散度为对称化 $D_"J"(mu, nu) = D(mu parallel nu) + D(nu parallel mu)$；Jensen–Shannon 散度取中点混合 $m = (mu + nu) / 2$，定义为 $D_"JS"(mu, nu) = (D(mu parallel m) + D(nu parallel m)) / 2$。
]

#theorem[联合凸性与数据处理][
  对任意有限测度 $mu_1, mu_2, nu_1, nu_2$ 与权重 $a, b >= 0$，$a + b = 1$，有
  $ D(a mu_1 + b mu_2 parallel a nu_1 + b nu_2) <= a D(mu_1 parallel nu_1) + b D(mu_2 parallel nu_2) 。$
  将两个测度沿同一可测映射推前，或沿同一 Markov 核推送，均不增大相对熵；Jeffreys 散度与 Jensen–Shannon 散度继承这两条性质。
]
#proof[将各测度对公共支配测度作密度分解，逐点应用两点透视不等式再积分；数据处理不等式由同一分解与条件期望的收缩性得到，Markov 核的情形在可数生成条件下逐纤维处理。]

设 $P$ 为概率测度，$h$ 为 $P$-几乎处处有界的可测损失，步长 $eta$ 为实数。指数加权更新 $P^(eta, h)$ 是 $P$ 按密度 $exp(-eta h)$ 的重加权，即 $P^(eta, h)(dif x) = exp(-eta h(x)) Z^(-1) P(dif x)$，其中 $Z = integral exp(-eta h) dif P$。它是概率测度，并且 $D(R parallel P^(eta, h))$ 有限当且仅当 $D(R parallel P)$ 有限；同一固定步长下的两次更新合并为损失之和的一次更新。

#theorem[熵镜面下降的变分恒等式][
  对满足 $D(R parallel P) != infinity$ 的概率测度 $R$ 与有界损失 $h$，
  $ eta integral h dif R + D(R parallel P) = D(R parallel P^(eta, h)) - log Z 。$
  因此 $-log Z$ 是左端泛函在所有这类 $R$ 上的下确界，且仅在 $R = P^(eta, h)$ 时取到。
]
#proof[把 $P^(eta, h)$ 的密度代入相对熵的定义并逐点展开，交叉项恰为 $integral h dif R$；取等情形由相对熵为零当且仅当两个测度相等得到。]

#corollary[一步镜面下降界][
  若 $abs(h) <= M$ 在 $P$-几乎处处成立，则对任意满足 $D(Q parallel P) != infinity$ 的概率测度 $Q$ 与 $eta >= 0$，
  $ D(Q parallel P) - D(Q parallel P^(eta, h)) >= eta (integral h dif P - integral h dif Q) - eta^2 M^2 / 2 。$
  沿一列损失累加即得望远镜形式的遗憾界。
]
#proof[对 $-eta h$ 应用对称的 Hoeffding 矩母函数界
$ integral exp(v X) dif P <= exp(v integral X dif P + v^2 M^2 / 2) ，$
代入变分恒等式并舍去非负的相对熵项。]

#theorem[高斯测度的闭式与矩投影最优性][
  两个非退化一元高斯测度之间的相对熵为
  $ D(N(m_1, v_1) parallel N(m_2, v_2)) = (log (v_2 / v_1) + (v_1 + (m_1 - m_2)^2) / v_2 - 1) / 2 ，$
  其 Jeffreys 散度为 $((v_1 - v_2)^2 + (v_1 + v_2) (m_1 - m_2)^2) / (2 v_1 v_2)$。更一般地，若概率测度 $P$ 的二阶矩有限、均值为 $m$、方差为 $v > 0$，则矩匹配的高斯测度 $N(m, v)$ 在具有这些矩的概率测度中唯一极小化相对于任一非退化高斯参考测度的相对熵。
]
#proof[对数似然比是二次多项式，用平移二次矩的偏差–方差分解计算积分；最优性由高斯勾股恒等式给出，其余项为非负的 $D(P parallel N(m, v))$。]

#theorem[Jensen–Shannon 距离的度量结构][
  $d_"JS"(mu, nu) = sqrt(D_"JS"(mu, nu))$ 是有限测度空间上的度量。对概率测度有 $d_"JS"(mu, nu) <= sqrt(log 2)$，且 $D_"JS"(mu, nu) = log 2$ 当且仅当 $mu$ 与 $nu$ 互奇异；同时
  $ norm(mu - nu)_"TV"^2 <= 8 D_"JS"(mu, nu) ， quad D_"JS"(mu, nu) <= (log 2 / 2) norm(mu - nu)_"TV" 。$
]
#proof[标量核 $a log(2a / (a + b)) + b log(2b / (a + b))$ 可写成平方积分 $integral_0^infinity (f_a(u) - f_b(u))^2 dif u$，其中 $f_a(u) = (1 - exp(-a u / 2)) / u$；平方根的三角不等式由 $L^2$ 范数得到，两侧界分别来自 Pinsker 不等式与逐点估计。]

互信息是相对熵的特例：$I(rho) = D(rho parallel rho_1 times.o rho_2)$，其中 $rho_1$、$rho_2$ 是 $rho$ 的两个边缘。它为零当且仅当 $rho$ 是乘积测度，并满足链式法则 $I(X; (Y, Z)) = I(X; Z) + I(X; Y | Z)$。对 $n + 1$ 个坐标的乘积空间，去掉一个坐标的边缘相对熵之和不超过 $n$ 倍的联合相对熵，多信息有相应的推论。若一簇概率测度被有限族 $(P_l)_(l in J)$ 以相对熵 $epsilon$ 覆盖，则到其均匀混合的平均相对熵不超过 $epsilon + log abs(J)$，且均匀混合极小化平均相对熵。在有限概率单纯形上，Jensen–Shannon 散度与平方 Hellinger 距离相互控制：$(log 2) H^2 <= D_"JS" <= H^2$，并与三角判别式和总变差范数有相应的两侧界；其平方根可等距嵌入 $L^2((0, infinity))$，从而在无穷远处也给出三角不等式。
