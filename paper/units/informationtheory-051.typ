== 概率密度与经典统计散度

设 $X$ 为可测空间，$mu$ 为 $X$ 上的测度。本节把概率测度写成关于 $mu$ 的密度，并在密度层面比较它们，由此得到信息论中几种经典散度的积分公式与基本性质。

#definition[概率密度][
可积函数 $p : X -> bb(R)$ 称为 $mu$ 的非负概率密度，记作 $p in cal(P)_+(mu)$，若对一切 $x in X$ 有 $p(x) >= 0$ 且 $integral p dif mu = 1$。若进一步对一切 $x$ 有 $p(x) > 0$，则称 $p$ 为严格正概率密度，记作 $p in cal(P)(mu)$。显然 $cal(P)(mu) subset.eq cal(P)_+(mu)$。
]

每个 $p in cal(P)_+(mu)$ 给出 $X$ 上的概率测度 $P_p$，其对可测集 $A$ 的取值为 $P_p(A) = integral_A p dif mu$；当 $p$ 严格正时，同一构造仍给出概率测度 $P_p$。若 $p, q in cal(P)(mu)$ 且 $lambda in [0, 1]$，则凸组合 $(1 - lambda) p + lambda q$ 仍是严格正概率密度，并且对应的测度就是测度的凸组合 $P_((1 - lambda) p + lambda q) = (1 - lambda) P_p + lambda P_q$。这些构造对同构与直积封闭。

#proposition[密度之间的测度论桥梁][
设 $p in cal(P)_+(mu)$，$q in cal(P)(mu)$。则 $P_p$ 关于 $P_q$ 绝对连续，其 Radon–Nikodym 导数在 $P_q$-几乎处处等于 $p(x) / q(x)$；等价地，$P_p$ 是 $P_q$ 以 $p / q$ 为密度的测度。特别地，$mu$ 关于 $P_q$ 绝对连续。此外，两个测度之间的全变差距离满足
$ op("TV")(P_p, P_q) = integral abs(p(x) - q(x)) dif mu. $
]

因此在密度层面比较概率测度时，只需比较密度函数本身。严格正性保证分母处处非零，于是对数似然比 $log(p(x) / q(x))$ 在 $P_p$-几乎处处有定义，并与测度论意义下的对数似然比一致。

#theorem[Kullback–Leibler 散度与 Gibbs 不等式][
对 $p in cal(P)_+(mu)$ 与 $q in cal(P)(mu)$，定义
$ D_"KL"[p parallel q] = integral p(x) log frac(p(x), q(x)) dif mu in [0, infinity]. $
该散度有限当且仅当函数 $x mapsto p(x) log(p(x) / q(x))$ 关于 $mu$ 可积；此时它与测度论定义的 Kullback–Leibler 散度取值相同，并且 $D_"KL"[p parallel q] >= 0$。
]
#proof[
在 $p(x) > 0$ 处对 $t = q(x) / p(x)$ 应用 $log t <= t - 1$，在 $p(x) = 0$ 处被积函数为零；两端积分并利用 $integral p dif mu = integral q dif mu = 1$ 即得非负性。可积性的等价刻画与取值的等同则由 Radon–Nikodym 导数的上述表示推出。
]

把两个方向的散度相加，得到 Jeffreys 散度 $D_"J"[p parallel q] = D_"KL"[p parallel q] + D_"KL"[q parallel p]$，其取值仍在 $[0, infinity]$ 中。另一种对称化方式是先取平均密度 $m = (p + q) / 2$，再分别对 $m$ 求散度并取平均。

#theorem[Jensen–Shannon 散度][
对 $p, q in cal(P)(mu)$，Jensen–Shannon 散度是对称的，即 $D_"JS"[p parallel q] = D_"JS"[q parallel p]$，且满足精确范围
$ 0 <= D_"JS"[p parallel q] <= log 2. $
它可以写成单积分
$ D_"JS"[p parallel q] = frac(1, 2) integral p(x) log frac(p(x), m(x)) dif mu + frac(1, 2) integral q(x) log frac(q(x), m(x)) dif mu, quad m = frac(p + q, 2). $
]

偏散度则用凸组合代替平均密度：对 $lambda in [0, 1]$，令 $D_"S"^(lambda)[p parallel q] = D_"KL"[p parallel (1 - lambda) p + lambda q]$，其积分形式为 $integral p(x) log frac(p(x), (1 - lambda) p(x) + lambda q(x)) dif mu$。当 $p = q$ 时，无论 $lambda$ 如何取值，这两种散度都为零。

#example[有限样本空间上的密度][
在两点空间上取计数测度，权重为 $w in (0, 1)$ 与 $1 - w$ 的函数给出严格正概率密度；一般地，$n$ 个点上的任意正权重向量，只要各分量之和为 $1$，也给出严格正概率密度。这些例子说明严格正密度并非空谈，并且在两点空间上可以具体取到严格小于 $log 2$ 的 Jensen–Shannon 散度以及有限的 Kullback–Leibler、Jeffreys 与偏散度。另一方面，取在一点为零的权重，即得到属于 $cal(P)_+(mu)$ 而不属于 $cal(P)(mu)$ 的密度。
]
