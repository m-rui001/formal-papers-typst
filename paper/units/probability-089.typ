== 一维 Kac–Rice 公式与转移核的测度论基础

设 $Y$ 是开集 $U$ 上的中心化高斯过程，其协方差核 $r(s,t) = bb(E)[Y(s)Y(t)]$ 在 $U times U$ 上二阶连续可微，样本轨道在紧区间 $[a,b] subset.eq U$ 上连续可微。记 $r_(10) = partial_1 r$、$r_(01) = partial_2 r$、$r_(11) = partial_1 partial_2 r$。过程的一阶射丛 $t mapsto (Y(t), Y'(t))$ 仍构成中心化高斯向量，其协方差由下述矩阵给出。

#definition[一阶射丛协方差与一维 Kac–Rice 密度][
对 $s in [a,b]$ 令
$ Omega(s) = mat(delim: "(", r(s,s), r_(10)(s,s); r_(10)(s,s), r_(11)(s,s)) $
并记条件方差 $omega(s) = r_(11)(s,s) - r_(10)(s,s)^2 / r(s,s)$。零点处的一阶矩密度为
$ rho_1(s) = 1/(2 pi sqrt(op("det") Omega(s))) integral_(-infinity)^(infinity) abs(y) exp(- y^2/(2 omega(s))) dif y, $
当 $r(s,s) > 0$ 且 $op("det") Omega(s) > 0$ 时它化为 $rho_1(s) = sqrt(op("det") Omega(s)) / (pi r(s,s))$。对任意水平 $u$，上穿密度与总穿越密度分别为
$ rho_u^+(s) = integral_0^(infinity) y p_(Omega(s))(u,y) dif y, quad rho_u(s) = integral_(-infinity)^(infinity) abs(y) p_(Omega(s))(u,y) dif y, $
其中 $p_(Omega(s))$ 是协方差为 $Omega(s)$ 的二维中心高斯密度；下穿密度由 $u mapsto -u$ 的符号反转得到。
]

这些公式的证明依赖若干关于联合密度与转移核的测度论事实。若 $(X,Y)$ 具有联合勒贝格密度 $f$，则剪切成对 $(X, X+Y)$ 的密度为 $(x,s) mapsto f(x, s-x)$；当 $f$ 支在第一象限时，$X+Y$ 的密度为 $s mapsto integral_0^s f(x, s-x) dif x$。把 $f$ 按纤维归一化即得条件密度核 $kappa_g(u, dif v) = g(u,v) / integral g(u,t) dif t dif v$，它给出联合分布的分解 $P_((U,V)) = P_U times.o kappa_g$。在标准 Borel 空间上，有限测度的正则条件概率核存在；对完美概率测度，这一分解定理在可数生成的可测空间上无条件成立，并且具有图截面形式。条件期望在 Hilbert 空间中表现为正交投影：嵌套子 $sigma$-代数给出勾股恒等式，沿递增子 $sigma$-代数序列的单调 $L^2$ 收敛成立。

此外还需要：有限凸混合保持马尔可夫核与推前测度的相容性；马尔可夫转移密度诱导的积分算子保持 $L^1$ 质量，并在双随机情形下压缩 $L^infinity$ 与 $L^2$；由转移核生成的 $sigma$-代数是使一切 $x mapsto R(x,B)$ 可测的最粗 $sigma$-代数；两对随机元共享条件分布律，当且仅当存在共同的马尔可夫分解核，该关系对可测后处理与条件坐标上的倾斜保持不变；有限非空集合与非负矩阵（列随机矩阵）构成带复制、丢弃与均匀态的范畴，其态与有限概率分布一一对应。Chentsov 的噪声表示表明，任意二元概率测度都可以由其第一边缘与一个独立的均匀噪声经可测映射生成。

#lemma[水平穿越的 Bulinskaya 引理][
若 $Y$ 的样本轨道在 $[a,b]$ 上为 $C^1$，且各 $Y(t)$ 的方差在 $[a,b]$ 上有正下界，则几乎必然地 $Y$ 在 $[a,b]$ 上没有切触水平 $u$ 的点，即 $Y(t) = u$ 时必有 $Y'(t) != 0$。若进一步 $t mapsto (Y(t), Y'(t))$ 联合高斯且 $op("det") Omega(t)$ 有正下界，则同一结论对零点成立。
]
#proof[差商在 $L^2$ 中收敛到样本导数，故过程值与导数的有限族联合高斯；在可数网格上方差非退化保证几乎必然地不取水平 $u$，再对每个有理水平与每个二进网格取可数交。]

由这一引理，紧区间上无切触穿越的连续函数其水平集有限，第 $p$ 层二进网格上相邻格点的严格变号次数单调不减，并在网格避开该水平时最终等于水平集的基数。这为把穿越数写成可数极限提供了可测的离散逼近。

#theorem[一阶矩的 Kac–Rice 公式][
设 $Y$ 为中心化高斯过程，样本轨道在 $U supset.eq [a,b]$ 上连续可微，协方差核在 $U times U$ 上二阶连续可微，且在 $[a,b]$ 上 $op("det") Omega(s) > 0$。则严格上穿数 $N_u^+ = op("card") lr(\{ t in [a,b] | Y(t) = u and Y'(t) > 0 \})$ 可积，且
$ bb(E)[N_u^+] = integral_a^b rho_u^+(s) dif s. $
取 $u = 0$ 并去掉导数条件，即得零点个数 $N$ 的公式 $bb(E)[N] = integral_a^b rho_1(s) dif s$；下穿与总穿越的公式由符号反转与加性分解得到。
]
#proof[在第 $p$ 层二进网格上，穿越数是相邻格点严格变号的个数，由 Bulinskaya 引理它几乎必然收敛到 $N_u^+$；逐层取期望并用 Tonelli 定理，即得期望等于密度的积分。]

#theorem[二阶矩与方差公式][
在上述假设下，若再设 $Y$ 的样本轨道二阶连续可微，记 $rho_2(s,t)$ 为由四点射丛 $(Y(s),Y(t),Y'(s),Y'(t))$ 的 $4 times 4$ 协方差矩阵及其 Schur 补给出的二阶矩密度，它在对角线 $s = t$ 上取零。若 $rho_2$ 在 $[a,b]^2$ 上勒贝格可积，则 $N in L^2$，且
$ bb(E)[N(N-1)] = integral_a^b integral_a^b rho_2(s,t) dif t dif s, $
$ op("Var")[N] = integral_a^b integral_a^b (rho_2(s,t) - rho_1(s) rho_1(t)) dif t dif s. $
对任意水平 $u$，把 $rho_2$ 换成上穿或总穿越的二阶密度，同样的阶乘二阶矩与方差公式成立。
]
#proof[先对两个不相交的闭子区间证明乘积计数的期望等于密度的二重积分，再令子区间趋于整个区间；可积性由 Tonelli 定理给出。]

#corollary[Rice 上确界界][
设 $Z$ 为中心化、样本轨道连续、单位方差的高斯过程，协方差核在 $U supset.eq [a,b]$ 上二阶连续可微，且 $r_(11)(t,t) > 0$。则对任意 $u$，
$ bb(P)(op("sup")_(t in [a,b]) Z(t) > u) <= exp(-u^2/2) / (2 pi) integral_a^b sqrt(r_(11)(t,t)) dif t + (1 - Phi(u)), $
其中 $Phi$ 为标准正态分布函数；两侧情形由 $Z mapsto -Z$ 得到。
]
#proof[对每个 $t$，用二元高斯向量 $(Z(a), Z(t))$ 的象限概率界估计上穿概率，再对 $t$ 积分并与端点事件合并。]

上述定理均非空泛：平稳余弦过程 $Y(t) = xi_1 cos t + xi_2 sin t$ 与随机三次多项式分别满足一阶矩、二阶矩公式的全部假设。
