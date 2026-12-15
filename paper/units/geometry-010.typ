== 紧 Kähler 流形上的复 Monge–Ampère 方程

设 $(M,sigma)$ 为紧连通复 $n$ 维流形，$n >= 1$，其中 $sigma$ 是 Kähler 形式；在局部全纯坐标中记 $H_sigma$ 为其 Hermite 矩阵。

#definition[Kähler 势与 Monge–Ampère 比][
对光滑实函数 $phi : M -> RR$，若
$ sigma_phi = sigma + i partial bar(partial) phi $
仍为 Kähler 形式，则称 $phi$ 为 Kähler 势，并按 $op("sup")_M phi = 0$ 归一化。其 Monge–Ampère 比是局部坐标中两体积形式之比
$ op("MA")_sigma(phi) = frac(op("det")(H_sigma + H_(i partial bar(partial) phi)), op("det")(H_sigma)) . $
]

以下恒在光滑势函数类中讨论。局部坐标公式把复结构与实 Laplace 算子联系起来。

#proposition[坐标公式与全局 $i partial bar(partial)$ 引理][
在任意全纯坐标中，光滑函数 $f$ 的 Laplace–Beltrami 算子为
$ Delta_(g_sigma) f = 4 sum_(alpha,beta) op("Re") lr( (H_sigma^(-1))_(beta alpha) partial_alpha partial_(bar(beta)) f ) . $
当 $k+1=n$ 时，还有点态楔积恒等式
$ sigma^k and i partial bar(partial) f = frac(1, 2(k+1)) Delta_(g_sigma) f thin sigma^(k+1). $
对两个 Kähler 形式 $sigma,tau$，其 Ricci 形式满足
$ rho_tau - rho_sigma = -i partial bar(partial) log(frac(tau^n, sigma^n)). $
此外，紧连通 Kähler 流形上每个外恰当且 $J$-不变的实二形式 $eta$ 都可全局写成 $i partial bar(partial) F$。
]
#proof[前两式由 Wirtinger 链式法则和体积形式展开直接得到，Ricci 差公式来自 Christoffel 符号与行列式对数求导。最后一个断言先在局部解出原函数，再利用紧致 Kähler 流形上零均值泊松方程的光滑可解性与局部转换的相容性拼接为全局原函数。]

复 Monge–Ampère 方程的先验估计可分为零阶、二阶与 Hölder 三类。

#theorem[可积性与零阶估计][
设 $Q >= 1$。对归一化光滑 Kähler 势 $phi$，存在只依赖于 $(M,sigma,Q)$ 的常数 $C$，使
$ integral_M exp(-Q phi) thin sigma^n <= C . $
若进一步 $op("MA")_sigma(phi) <= B$，则存在只依赖于 $(M,sigma,B)$ 的 $C_0$，使
$ norm(phi)_infinity <= C_0 . $
]
#proof[第一估计沿复直线切片，归结为二维复圆盘上非正次调和函数的 $L^Q$ 界；局部二次 Kähler 障碍与有限覆盖把切片估计合成为整体估计。第二估计把 Błocki 的 Alexandrov–Bakelman–Pucci 接触集测度控制用于 Monge–Ampère 体积测度，极值点处的接触集比较给出零阶上界。]

#theorem[复 Monge–Ampère 方程的 Hölder 估计][
设 $0 < alpha < 1$。若光滑 Kähler 势 $phi$ 在方程 $sigma_phi^n = exp(F) sigma^n$ 的局部图卡上满足一致度量等价，并有给定 $C^0$ 界，则其图卡 $C^(2,alpha)$ 范数受只依赖于背景几何、$alpha$ 与这些界的常数控制；仅有 $C^0$ 界时，方程本身与 $C^0$ 数据仍给出相应的 $C^(2,alpha)$ 估计。进一步，$C^(2,alpha)$ 解可由椭圆 Schauder 正则性逐次提升为光滑解。
]
#proof[取局部 $i partial bar(partial)$ 原函数后，方程成为 Euclid 空间中的复 Monge–Ampère 方程；一致椭圆性使复 Evans–Krylov 内部估计适用，从而给出图卡上的局部界。有限全纯图册上的 Schauder 估计把这些局部界拼接起来，随后逐阶求导以提升正则性。]

#theorem[Yau 的二阶估计][
设 $F$ 光滑，并给定 $op("osc") phi$、$norm(F)_infinity$ 以及背景 Laplace 算子的界。则方程 $sigma_phi^n = exp(F) sigma^n$ 的任一光滑解满足
$ c H_sigma <= H_(sigma_phi) <= C H_sigma $
其中 $c,C>0$ 只依赖于这些数据与背景几何。沿连续性参数路径，同样的界可以一致选取。
]
#proof[在同时二次 Kähler 法坐标下，对 $log op("tr")(H_sigma^(-1) H_(sigma_phi))$ 计算 Laplace 算子。Yau 的 Cauchy–Schwarz 下界消去可能产生负贡献的项，极值原理控制该迹函数；结合已得零阶估计即可恢复常数 $c,C$。]

#theorem[连续性方法与 Yau 存在定理][
令 $F$ 为光滑函数，并满足体积归一化条件
$ integral_M exp(F) thin sigma^n = integral_M sigma^n . $
则方程 $sigma_phi^n = exp(F) sigma^n$ 存在满足 $op("sup")_M phi = 0$ 的光滑 Kähler 势解。更一般地，对参数 $t in [0,1]$，方程 $sigma_phi^n = exp(t F+c) sigma^n$ 关于 $(phi,c)$ 的连续集非空、开且闭。
]
#proof[线性化算子 $u |-> frac(1,2) Delta_(g_tau) u - u$ 是 $C^(2,alpha)(M)$ 到 $C^(0,alpha)(M)$ 的连续线性同构，Banach 逆函数定理给出连续集的开性。Yau 二阶估计、Evans–Krylov–Schauder 估计与紧性给出闭性；$t=0$ 时取常势函数即可解，故连续集覆盖整个区间，取 $t=1$ 便得到所需存在性。]
