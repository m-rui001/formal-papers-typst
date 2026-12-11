== 泊松线过程与停时集

设 $X$ 为可测空间，记 $cal(M)(X)$ 为 $X$ 上测度的全体。对可测集 $K subset X$，限制映射 $nu mapsto nu|_K$ 在 $cal(M)(X)$ 上拉回一个 $sigma$-代数，记作 $cal(F)_K$，即使限制映射可测的最小的 $sigma$-代数。停时集正是这一族 $sigma$-代数的停时类比：$cal(F)_K$ 只记录测度在 $K$ 上的行为。

#definition[停时集][设 $cal(C)$ 是由 $X$ 的可测子集构成的可数族，$W$ 把每个测度 $nu$ 映为 $cal(C)$ 中的一个集合。若对每个 $K in cal(C)$，事件 $lr(\{ nu | W(nu) = K \})$ 都属于 $cal(F)_K$，则称 $W$ 为取值于 $cal(C)$ 的停时集。]

常值闭球 $nu mapsto overline(B)(0, R)$ 是最简单的紧停时集。更一般地，给定一列半径与阈值 $c$，取使闭球的测度首次达到 $c$ 的指标，也可得到停时集的例子。构造中反复使用的技术工具是二进逼近：尺度为 $2^(-n)$ 的闭二进立方体的有限并构成可数族，用它们从外部逼近集合便得到随尺度加密的 $sigma$-代数族，可测性与停止性质借此化归到有限并的情形。

#theorem[Zuyev 强马尔可夫性质][设 $Phi$ 是 $bb(R)^d$ 上的泊松随机测度，$W$ 为其紧停时集。则在 $W$ 处停止后，过程仍具有泊松随机测度的强马尔可夫性质，即停止后的测度仍按原强度测度服从泊松随机测度，并且与停止前所获得的信息独立。]
#proof[关键是证明事件 $lr(\{ nu | W(nu) = K \})$ 关于限制 $sigma$-代数 $cal(F)_K$ 可测，从而可对停时集作可数分解。借助闭二进立方体的外逼近把问题化归到有限并，再用泊松随机测度在不相交区域上的独立性取极限即得。]

该性质对带标记的空间同样成立，包括柱面扩张与局部有限的情形。

下面转向平面上的直线。用单位向量 $u(theta) = (cos theta, sin theta)$ 表示法向，直线由法向角与偏移两个参数确定。

#definition[法向偏移参数化与弦长][对 $theta, r in bb(R)$，令
$ gamma_(theta, r)(v) = r u(theta) + v (-sin theta, cos theta), quad v in bb(R). $
记 $L(theta, r) = lr(\{ x in bb(R)^2 | chevron.l u(theta), x chevron.r = r \})$，并称 $ell_S(theta, r) = lambda_1 (gamma_(theta, r)^(-1)(S))$ 为直线 $L(theta, r)$ 落在集合 $S$ 中的弦长，其值在 $[0, infinity]$ 中。]

对每个 $theta, r$，映射 $v mapsto gamma_(theta, r)(v)$ 是 $bb(R)$ 到 $bb(R)^2$ 的等距嵌入，这是由于 $u(theta)$ 与其正交向量构成标准正交基；标架 $(r, v) mapsto gamma_(theta, r)(v)$ 保持平面 Lebesgue 测度，是平面上的线性换元。由等距性，对任意 $S subset bb(R)^2$ 还有 $ell_S(theta, r) = cal(H)^1 (L(theta, r) inter S)$。

#theorem[平面 Cauchy–Crofton 恒等式][对任意 Borel 集 $S subset bb(R)^2$，
$ integral_0^(2 pi) integral_0^infinity ell_S(theta, r) dif r dif theta = pi lambda_2(S). $
若 $S$ 的面积有限，则两边皆为有限实数，恒等式在实数意义下成立。]
#proof[对示性函数用标架的保测度性作换元，再经单调逼近推广到任意 Borel 集。]

#example[闭圆盘][对半径 $R$ 的闭圆盘，水平直线在偏移 $r in [0, R]$ 处的弦长为 $2 sqrt(R^2 - r^2)$，从而
$ integral_0^(2 pi) integral_0^infinity ell_(overline(B)(0, R))(theta, r) dif r dif theta = pi^2 R^2. $]

#definition[齐次平面泊松线过程][令 $cal(D) = lr(\{ (theta, r) | 0 <= theta < 2 pi, r > 0 \})$。强度为 $lambda_L$ 的齐次平面泊松线过程，是指 $cal(D)$ 上的泊松随机测度，其强度测度为 $lambda_L$ 乘以平面 Lebesgue 测度在 $cal(D)$ 上的限制。每个原子 $(theta, r)$ 对应一条直线 $L(theta, r)$。]

以此线过程为随机强度的泊松点过程称为泊松线 Cox 过程；齐次情形与独立标记情形分别在 $bb(R)^2$ 与 $bb(R)^2 times M$ 上考虑，其中标记空间 $M$ 上的强度测度与线过程独立。

Cauchy–Crofton 恒等式表明：把一条直线的两个参数按 Lebesgue 测度平均，其落在 $S$ 中的弦长恰好还原 $S$ 的面积，这正是线 Cox 过程与齐次泊松点过程相区别的几何来源。
