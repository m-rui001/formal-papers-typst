== 复标量高斯信道与加性白高斯噪声容量

#definition[复标量高斯测度][
将 $bb(C)$ 视为实平面。给定 $m in bb(C)$ 与 $v >= 0$，以 $mu_(m,v)$ 表示以 $m$ 为均值、以 $v$ 为复方差参数的复标量高斯测度：实、虚坐标的协方差矩阵为 $(v \/ 2) I_2$。其 Bochner 均值为 $m$，且
$ integral_bb(C) abs(z - m)^2 dif mu_(m,v)(z) = v. $
当 $v = 0$ 时，$mu_(m,v)$ 退化为点质量 $delta_m$。该测度在复伸缩下满足 $a Z tilde.eq mu_(a m, v abs(a)^2)$；在实平面坐标中，它是旋转不变的。
]

#definition[复加性白高斯噪声信道][
设信道增益 $g in bb(C)$、噪声方差 $sigma^2 > 0$。对输入符号 $x in bb(C)$，转移测度为
$ K_(g,sigma^2)(x, dot.o) = mu_(g x, sigma^2), $
即输出可写为 $Y = g X + Z$，其中噪声 $Z tilde.eq mu_(0,sigma^2)$ 与输入独立；在实平面坐标下，输出分布是输入经 $g$ 伸缩后的分布与中心噪声测度的加性卷积。对输入概率测度 $mu$，记其输出律为 $K_(g,sigma^2) mu$，相应的互信息为 $I(mu; K_(g,sigma^2))$。给定输入功率预算 $P >= 0$，记
$ C(g,P,sigma^2) = log(1 + frac(P abs(g)^2, sigma^2)), $
单位为每信道使用的奈特。
]

#lemma[高斯相对熵][
对 $v_1, v_2 > 0$，两个非退化复标量高斯测度之间的相对熵有限，且
$ D(mu_(m_1,v_1), mu_(m_2,v_2)) = log frac(v_2, v_1) + frac(v_1, v_2) + frac(abs(m_1 - m_2)^2, v_2) - 1. $
此外，若 $X tilde.eq mu_(m,P)$，则经过信道后的输出满足
$ K_(g,sigma^2) mu_(m,P) = mu_(g m, P abs(g)^2 + sigma^2). $
]

#theorem[复标量加性白高斯噪声信道容量][
设 $g in bb(C)$、$P >= 0$、$sigma^2 > 0$。对任意具有有限二阶矩且满足
$ integral_bb(C) abs(x)^2 dif mu(x) <= P $
的输入概率测度 $mu$，有逆定理
$ I(mu; K_(g,sigma^2)) <= log(1 + frac(P abs(g)^2, sigma^2)) = C(g,P,sigma^2). $
该上界可由中心高斯输入 $mu_(0,P)$ 达到，即
$ I(mu_(0,P); K_(g,sigma^2)) = C(g,P,sigma^2). $
若以比特计，则上式两端同除以 $log 2$；因此达到容量的输入仍是 $mu_(0,P)$。
]

#proof[
将互信息写成输入—输出联合测度相对于其乘积测度的相对熵，并以上述高斯相对熵公式估计。Kemperman 功率松弛恒等式把输入二阶矩不足 $P$ 所产生的项与一个非负相对熵分离，从而得到 $mu$ 的互信息不超过 $C(g,P,sigma^2)$。当输入为 $mu_(0,P)$ 时，输出为 $mu_(0,P abs(g)^2 + sigma^2)$；此时相对熵公式中的各项恰好相消，故所有不等式取等。
]

#corollary[单位信噪比][
取 $g = 1$、$P = 1$、$sigma^2 = 1$，则
$ C(1,1,1) = log 2, $
即每个信道使用的容量为 $1$ 比特。对任意满足平均功率不超过 $1$ 的输入测度 $mu$，互信息至多为 $log 2$ 奈特；中心高斯输入 $mu_(0,1)$ 恰达到该上界，因而此上界既非空泛又精确。
]
