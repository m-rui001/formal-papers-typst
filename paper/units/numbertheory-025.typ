== 弱 Jacobi 形式与素于 p 的 CM 自同态的良约化

设 $bb(H)$ 为上半平面，$m in bb(N)$。权 $0$、指标 $m$ 的弱 Jacobi 形式是 $bb(H) times bb(C)$ 上的函数，它关于两个变量全纯，并按指标 $m$ 的乘子在模群的变换与椭圆平移下保持不变。

#definition[弱 Jacobi 形式][设 $phi : bb(H) times bb(C) -> bb(C)$，$m in bb(N)$。称 $phi$ 为权 $0$、指标 $m$ 的全纯弱 Jacobi 形式，如果对每个 $z in bb(C)$，函数 $tau mapsto phi(tau, z)$ 在 $bb(H)$ 上全纯，对每个 $tau in bb(H)$，函数 $z mapsto phi(tau, z)$ 在 $bb(C)$ 上全纯，并且对任意 $mat(delim: "(", a, b; c, d) in "SL"_2(bb(Z))$ 及 $lambda, mu in bb(Z)$ 有
$ phi(frac(a tau + b, c tau + d), frac(z, c tau + d)) = e^(2 pi i m frac(c z^2, c tau + d)) phi(tau, z), $
$ phi(tau, z + lambda tau + mu) = e^(- 2 pi i m (lambda^2 tau + 2 lambda z)) phi(tau, z). $]

弱 Jacobi 形式由其 Fourier 系数唯一确定。其展开只要求 $n >= 0$ 的项出现，而不对 $n$ 与 $l$ 之间的关系作任何正性限制。

#definition[弱 Jacobi 展开][设 $c : bb(N) times bb(Z) -> bb(C)$。称 $c$ 为 $phi$ 的弱 Jacobi 展开，如果对每个 $n in bb(N)$，级数 $sum_(l in bb(Z)) c(n, l) e^(2 pi i l z)$ 收敛于某个函数 $f_n(z)$，并且对一切 $tau in bb(H)$、$z in bb(C)$ 有
$ phi(tau, z) = sum_(n >= 0) f_n(z) e^(2 pi i n tau). $]

#theorem[Fourier 展开的唯一性][设 $phi$ 为权 $0$、指标 $m$ 的全纯弱 Jacobi 形式。若 $c$ 与 $c'$ 都是 $phi$ 的弱 Jacobi 展开，则对一切 $n in bb(N)$ 与 $l in bb(Z)$ 有 $c(n, l) = c'(n, l)$。]

#proof[对每个固定的 $z$，$phi(tau, z)$ 关于 $q = e^(2 pi i tau)$ 的展开系数由 $phi$ 本身唯一确定，因而每个 $f_n$ 由 $phi$ 唯一确定；再对 $f_n$ 应用复指数级数展开的唯一性，即得系数相等。]

固定指标 $m$，权 $0$、指标 $m$ 的全纯弱 Jacobi 形式按逐点运算构成复向量空间 $J_m$。由展开的唯一性，$phi mapsto (c(n, l))$ 是从 $J_m$ 到函数空间 $bb(N) times bb(Z) -> bb(C)$ 的典范复线性映射，它是单射，于是关于形式的问题可以化为关于其系数的问题；反之，给定一组系数并验证相应的级数收敛且所得函数满足变换公式，即可得到一个弱 Jacobi 形式。

指标分别为 $m_1$ 与 $m_2$ 的两个弱 Jacobi 形式之积是指标为 $m_1 + m_2$ 的弱 Jacobi 形式，两个乘子相乘恰好给出指标之和的乘子，这一封闭性正是弱 Jacobi 形式区别于通常 Jacobi 形式之处：指数有界的系数在乘积下仍然指数有界，而无需正性条件。对有限支撑且指数有界的 Fourier 数据，相应的形式在乘积下封闭，其乘积的展开由两个因子的展开逐项相乘得到，
$ c_(12)(n, l) = sum_(n_1 + n_2 = n) sum_(l_1 + l_2 = l) c_1(n_1, l_1) c_2(n_2, l_2), $
其中所涉及的系数和都是有限和，因此乘积的系数可以直接由因子的系数算出。

#remark[系数刻画][由唯一性，弱 Jacobi 形式可以完全由其系数函数刻画：判断一个函数是否为弱 Jacobi 形式，等价于判断其系数是否满足上述收敛性以及由变换公式导出的系数关系。因此 $J_m$ 的结构可以在系数空间中描述。]

下面转向局部域上的约化。设 $K$ 为非阿基米德局部域，$cal(O)_K$ 为其整数环，剩余域为 $k_K$，剩余特征为 $p$。设 $W$ 是 $K$ 上的椭圆曲线，它在 $cal(O)_K$ 上有良约化，并带有自同态 $phi$，满足
$ phi^2 - b phi + c = 0, quad b^2 - 4c < 0, $
其中 $b, c in bb(Z)$，且 $c$ 在 $k_K$ 中的像非零。条件 $b^2 - 4c < 0$ 表明 $phi$ 是虚二次型的 CM 自同态，而 $c$ 为单位表明该自同态的次数素于剩余特征 $p$。

#proposition[素于 p 的 CM 自同态的约化][在上述假设下，存在剩余域的有限扩张 $k$，其上约化曲线 $W_k$ 带有自同态 $phi_k$，使得 $phi$ 沿约化变为 $phi_k$，并且 $phi_k$ 满足同一关系 $phi_k^2 - b phi_k + c = 0$。特别地，$phi_k$ 仍是素于 $p$ 的 CM 自同态。]

#proof[由于 $phi$ 的次数素于 $p$，其核是有限平展子群概形，可以按 Vélu 的公式整体延拓到整模型上，相应的商仍是具有良约化的椭圆曲线，而 $phi$ 沿商同源下降。取特殊纤维，并在必要时把剩余域扩大为使核与商均有定义的有限扩张，即得所需的自同态。]
