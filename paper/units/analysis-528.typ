== Orlicz 空间、对偶与一维 Orlicz–Sobolev 空间

设 $(alpha, cal(A), mu)$ 为测度空间，$E$ 为实赋范空间，$Phi : bb(R) -> bb(R)$ 为实 $N$-函数，即凸、偶、在原点取零，并满足 $Phi(t)/t -> 0$（$t -> 0^+$）与 $Phi(t)/t -> infinity$（$t -> infinity$）。记 $Psi$ 为 $Phi$ 的余函数，则 Legendre–Fenchel 双共轭给出 $Psi$ 的余函数恰为 $Phi$。

#definition[Bochner–Orlicz 空间与 Morse–Transue 子空间][
Bochner–Orlicz 空间 $L^Phi(mu; E)$ 是 $alpha -> E$ 的 $mu$-几乎处处等价类中使 Luxemburg 范数
$ norm(f)_(L^Phi) = op("inf") lr(\{ lambda > 0 | integral_alpha Phi(norm(f)/lambda) dif mu <= 1 \}) $
有限者，它在数乘与加法下成为赋范向量空间。记 $E^Phi(mu)$ 为由有限测度可测集上的常值示性函数 $c 1_s$ 的线性张成在范数下取闭包得到的闭子空间。
]

空间 $L^Phi(mu; E)$ 无条件地完备：任何 Cauchy 列都收敛且极限仍在空间中，这里不需要 $"Delta"_2$ 条件。若 $mu$ 与 $E$ 可分，则 $E^Phi(mu)$ 可分。若 $Phi$ 满足全局 $"Delta"_2$ 条件且 $mu$ 为 $sigma$-有限，则 $E^Phi(mu) = L^Phi(mu)$，从而整个空间可分；反之在直线上的 Lebesgue 测度下常函数 $1$ 一般不属于 $L^Phi$，说明无 $"Delta"_2$ 时两者确有区别。

#theorem[Orlicz 对偶与弱\* 紧性][
配对 $chevron.l u, v chevron.r = integral chevron.l u(x), v(x) chevron.r dif mu$ 是连续双线性映射 $L^Phi(mu; E) times L^Psi(mu; E) -> bb(R)$，且在 $sigma$-有限测度空间上它限制到 $E^Psi(mu)$ 上是单射。进一步，$E^Psi(mu)$ 上每个连续线性泛函都由某个 $u in L^Phi(mu; E)$ 唯一表示，即 $(E^Psi(mu))^* tilde.equiv L^Phi(mu; E)$，此处不需要 $"Delta"_2$。$L^Phi(mu; E)$ 中任一范数有界序列都有弱\* 收敛子列；模 $integral Phi(norm(f_n)) dif mu$ 关于几乎处处收敛与弱\* 收敛均下半连续，Luxemburg 范数亦然。
]
#proof[表示定理由 Young 不等式给出范数控制，再以截断与可数可加性构造代表元；下半连续性由 Fatou 引理与对偶配对的逐点极限得到。]

#theorem[齐次 Orlicz–Sobolev 空间与 Donaldson–Trudinger 嵌入][
设 $E$ 为 $N$ 维实内积空间，$mu$ 为其上的加性 Haar 测度，$N >= 2$，且 $Phi$ 的增长介于指数 $ell$ 与 $m$ 之间（$1 <= ell <= m < N$）。令 $D^{1,Phi}(E)$ 为测试函数梯度在 $L^Phi(mu; E)$ 中的闭包。则存在只依赖 $E$ 与 $mu$ 的常数 $C$，使每个测试函数 $phi in cal(D)(E)$ 满足
$ integral_E Phi_*(abs(phi)/C) dif mu <= integral_E Phi(norm(nabla phi)) dif mu, $
其中 $Phi_*$ 为 $Phi$ 的 Sobolev 共轭函数；恒等映射 $phi |-> phi$ 延拓为连续线性嵌入 $D^{1,Phi}(E) arrow.r.hook L^{Phi_*}(mu)$，该嵌入是单射，且 $D^{1,Phi}(E)$ 的每个元素恰为其像的弱 Fréchet 梯度。
]
#proof[对测试函数用分层表示与 Young 不等式得到模估计，再由稠密性延拓到闭包；弱梯度的识别由测试函数上的分部积分与极限的唯一性得到。]

#theorem[一维区间上的 Orlicz–Sobolev 空间][
设 $a < b$。$W^{1,Phi}((a,b); E)$ 是 $L^Phi((a,b); E) times L^Phi((a,b); E)$ 中满足 $u$ 以 $u'$ 为弱导数的元素对 $(u,u')$ 构成的闭子空间，此结论不需要 $"Delta"_2$。每个元素有 $[a,b]$ 上的连续代表 $tilde(u)$，并有显式连续模：取 $omega(delta) = 2 / Psi^(-1)(delta^(-1))$，则
$ norm(tilde(u)(s) - tilde(u)(t)) <= omega(abs(s - t)) norm(u')_(L^Phi). $
特别地，当 $a < b$ 时 $norm(tilde(u))_sup$ 有显式上界。
]
#proof[闭性由弱导数定义的线性性与 Luxemburg 范数的完备性得到；连续代表由基本定理的积分表示给出，模估计来自 $integral_s^t u'$ 的模控制与 $Phi$ 的余函数。]

#theorem[紧区间与全直线上的紧性][
设 $(u_n,u_n')$ 在 $W^{1,Phi}((a,b); E)$ 中范数有界。则存在子列，使 $u_n$ 在 $[a,b]$ 上一致收敛、$u_n'$ 弱\* 收敛，并且极限仍属于 $W^{1,Phi}((a,b); E)$。在全直线上，若局部 $W^{1,Phi}$ 范数一致有界，则由对角线法得到同样的结论。弱\* 收敛可传递到可测子集，子集上的模下半连续性亦成立。
]
#proof[由显式连续模得到等度连续性，再结合范数有界与弱\* 序列紧性应用 Arzelà–Ascoli 定理；极限仍满足弱导数关系由弱\* 极限与测试函数的配对取极限得到。]

#remark[非空性与失效情形][
阶跃函数在 $(a,b)$ 上不弱可微，因此不属于 $W^{1,Phi}((a,b))$；非零常值函数满足局部 Orlicz–Sobolev 条件，时间平移、时间反射与在公共点处取值相同的两条曲线的拼接都保持这一条件。区间连续模在单位步长处严格为正。
]
