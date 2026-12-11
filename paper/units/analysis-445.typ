== 对称 Fock 空间与玻色算子

设 $H$ 为复希尔伯特空间。记 $H^(times.o n)$ 为 $n$ 重完备张量幂，并约定 $H^(times.o 0) = bb(C)$。由纯张量幂 $f^(times.o n)$ 生成的闭线性子空间称为对称 $n$ 粒子空间，记作 $H^("sym" n)$。这些纯对称幂在其中稠密，因而从 $H^("sym" n)$ 出发的连续线性映射以及其中的向量都由它们在纯对称幂上的取值唯一确定。

#definition[对称 Fock 空间][对称 Fock 空间是希尔伯特直和 $ cal(F)_s (H) = plus.o.big_(n=0)^infinity H^("sym" n) $，其元素记为 $Psi = (psi_n)_(n in bb(N))$。有限粒子向量构成的子空间在 $cal(F)_s (H)$ 中稠密。]

在 $H^("sym" (n+1))$ 上把第一个张量因子与 $f$ 作内积的收缩保持对称子空间，限制后得到有界湮灭算子 $a_n (f) : H^("sym" (n+1)) -> H^("sym" n)$，其伴随为产生算子 $a_n^* (f)$。真空 $Omega$ 是第 $0$ 截面上的单位向量。指数向量与归一化相干态分别为
$ epsilon.alt(f) = plus.o.big_(n=0)^infinity f^(times.o n) / sqrt(n!) , quad C(f) = op("exp")(- norm(f)^2 / 2) epsilon.alt(f) . $
它们满足再生核公式 $ lr(chevron.l epsilon.alt(f), epsilon.alt(g) chevron.r) = op("exp") lr(chevron.l f, g chevron.r) $；映射 $f mapsto epsilon.alt(f)$ 连续，且指数向量的线性包在 $cal(F)_s (H)$ 中稠密。

#theorem[截面上的正则对易关系][对任意 $f, g in H$ 有 $a_0 (f) a_0^* (g) = lr(chevron.l f, g chevron.r) "id"$；对任意 $n$，
$ a_(n+1) (f) a_(n+1)^* (g) - a_n^* (g) a_n (f) = lr(chevron.l f, g chevron.r) "id" . $
不同截面上的湮灭算子两两交换，产生算子亦然。]
#proof[在纯对称幂上直接计算，再用稠密性把恒等式延拓到整个截面。]

粒子数算子 $N$ 在第 $n$ 截面上乘以 $n$，其定义域 $cal(D)(N)$ 是使所得向量仍平方可和的 $Psi$ 全体。$N$ 非负自伴，$N^(1/2)$ 与 $(N+1)^(1/2)$ 是相应的截面乘子算子，且
$ norm((N+1)^(1/2) Psi)^2 = norm(N^(1/2) Psi)^2 + norm(Psi)^2 . $
每个指数向量属于所有 $(N+1)^p$（$p in bb(R)$）的定义域。

#theorem[相干向量构成核][指数向量的有限线性组合构成 $N^(1/2)$ 的核：对任意 $Psi in cal(D)(N^(1/2))$ 与 $epsilon.alt > 0$，存在这样的有限线性组合 $Phi$ 使 $norm(Psi - Phi) + norm(N^(1/2)(Psi - Phi)) < epsilon.alt$。]
#proof[先用有限粒子向量逼近，再以单位根作离散 Fourier 平均把各截面上的纯对称幂换成指数向量的线性组合；两种图范数由上述勾股恒等式互相控制。]

对有界算子 $T$ 有函子式二次量子化 $Gamma(T)$，当 $norm(T) <= 1$ 时它是压缩，当 $T$ 酉时它是酉。微分二次量子化按截面定义：自伴算子 $A$ 在第 $n$ 截面上诱导强连续酉群 $t mapsto (op("exp")(i t A))^("sym" n)$，其 Stone 生成元记作 $upright("d")Gamma_n (A)$。

#theorem[微分二次量子化][设 $A$ 为 $H$ 上的自伴算子，则 $upright("d")Gamma(A) = plus.o.big_(n=0)^infinity upright("d")Gamma_n (A)$ 在 $cal(F)_s (H)$ 上自伴；$A$ 非负时它也非负。它的分数幂按截面分解，并且
$ op("exp")(i t upright("d")Gamma(A)) = Gamma(op("exp")(i t A)) . $
此外 $upright("d")Gamma(1) = N$，有界自伴算子的情形与由 Leibniz 法则给出的截面算子一致，二次型单调性随之成立。]
#proof[对每个截面应用 Stone 定理，再使用希尔伯特直和上自伴算子与分数幂的逐坐标分解。]

由截面算子可拼出定义在 $cal(D)(N^(1/2))$ 上的无界湮灭算子 $a(f)$ 与产生算子 $a^* (f)$，以及 Segal 场 $Phi_S (f) = a^* (f) + a(f)$ 和斜厄米场 $A(f) = a^* (f) - a(f)$。它们满足相对界 $norm(a(f) Psi) <= norm(f) norm(N^(1/2) Psi)$ 及 $norm(a^* (f) Psi) <= norm(f) norm((N+1)^(1/2) Psi)$，在 $cal(D)(N)$ 上有 $a(f) a^* (g) - a^* (g) a(f) = lr(chevron.l f, g chevron.r) "id"$，并且指数向量是 $a(f)$ 的特征向量。

#definition[Weyl 算子][对 $f in H$，Weyl 算子 $W(f)$ 是 $cal(F)_s (H)$ 上的酉算子，由
$ W(f) epsilon.alt(g) = op("exp")(- norm(f)^2 / 2 - lr(chevron.l f, g chevron.r)) epsilon.alt(g + f) $
唯一确定。]
#theorem[Weyl 关系及其生成元][对任意 $f, g in H$，
$ W(f) W(g) = op("exp")(- i thin op("Im") lr(chevron.l f, g chevron.r)) W(f + g) , quad W(f)^* = W(-f) . $
单参数群 $t mapsto W(t f)$ 强连续，在 $cal(D)(N^(1/2))$ 上强可微，导数为 $A(f)$，且
$ norm(W(f) Psi - Psi) <= norm(A(f) Psi) <= 2 norm(f) norm((N+1)^(1/2) Psi) . $]
#proof[先在指数向量上验证关系，再用其线性包的稠密性与等距性延拓；差商估计由 $A(f)$ 的相对界给出。]

Weyl 共轭保持 $cal(D)(N^(1/2))$，并给出 Bogoliubov 平移
$ W(f)^* a(g) W(f) = a(g) + lr(chevron.l g, f chevron.r) "id" , $
产生算子与两种场算子有相应的平移公式；同时 $norm(N^(1/2) W(f) Psi) <= norm(N^(1/2) Psi) + norm(f) norm(Psi)$，而 $upright("d")Gamma(A)^(1/2)$ 的定义域在 $f in cal(D)(A^(1/2))$ 时也被保持。

单模情形 $H = bb(C)$ 中，数态 ${lr(chevron.l n chevron.r)}$ 构成 $cal(F)_s (bb(C))$ 的标准正交基，并经 Hermite 基与 $L^2 (bb(R))$ 典范酉等价。位置伸缩酉算子 $D(r)$ 满足 $D(r)^(-1) a D(r) = op("cosh") r thin a - op("sinh") r thin a^*$。压缩算子由相位旋转与伸缩复合而成，$t mapsto S(t z)$ 是强连续酉群，其 Stone 生成元在 $cal(D)(N)$ 上为 $frac(i, 2) (z (a^*)^2 - overline(z) a^2)$。多模情形 $H = bb(C)^k$ 则有占有数基与 $ell^2 (bb(N)^k)$ 之间的典范等距。

#theorem[位移热态的相干重叠][设 $N >= 0$，$alpha, beta in bb(C)^k$，以几何权重 $w_N (n) = frac(1, N+1) (frac(N, N+1))^n$ 的乘积作对角算子定义热态 $S_N^k (0)$，并令 $S_N^k (alpha) = W(alpha) S_N^k (0) W(alpha)^*$。则 $S_N^k (alpha)$ 是密度算子，且对相干态投影 $P_(C(beta))$ 有
$ op("tr")(S_N^k (alpha) P_(C(beta))) = frac(1, (N+1)^k) op("exp")(- norm(alpha - beta)^2 / (N+1)) . $]
#proof[在占有数基下把矩阵元分解为各模的几何级数，逐模求和后相乘。]
