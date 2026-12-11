== 算子理想：Araki 展开式、双算子积分与 Gelfand–Bernstein 数

设 $E, F$ 为赋范空间，$T : E -> F$ 为有界线性算子。其第 $n$ 个 Gelfand 数 $c_n(T)$ 是 $T$ 在余维数不超过 $n$ 的子空间上限制范数的下确界，Kolmogorov 数 $d_n(T)$ 是 $T$ 模去维数不超过 $n$ 的子空间所得商算子范数的下确界，逼近数 $a_n(T)$ 是用秩不超过 $n$ 的算子逼近 $T$ 的误差下确界，Bernstein 数 $b_n(T)$ 则是 $T$ 在维数大于 $n$ 的子空间的单位球面上所取最小范数的上确界。这些量有良好的演算性质：Gelfand 数满足混合指标次可加性与次乘性、后复合与前复合的范数界以及标量齐次性，从而满足 $s$-数的五条公理；Kolmogorov 数同样次可加，并在与度量满射预复合时保持不变。

#theorem[s-数的比较与对偶][
在实数域或复数域上，恒有 $c_n(T) <= a_n(T)$、$d_n(T) <= a_n(T)$ 与 $b_n(T) <= min(c_n(T), d_n(T))$。对伴随算子有 $d_n(T^*) = c_n(T)$ 与 $c_n(T^*) <= d_n(T)$，当 $F$ 自反时后一式取等。若 $E$ 为 Hilbert 空间而 $F$ 为内积空间，则四种数完全重合：$b_n(T) = c_n(T) = d_n(T) = a_n(T)$。此外逼近数可由 Gelfand 数控制：$a_n(T) <= (1 + sqrt(n)) c_n(T)$。
]

#proof[前几条由子空间与商空间的对偶性以及 Borsuk–Ulam 型论证得到，Hilbert 空间情形用正交分解。最后一条把 $T$ 分解为核空间上的秩 $n$ 扰动与限制在余维数 $n$ 的子空间上的部分，再取拓扑闭包并与 Gelfand 数比较。]

#example[三维空间上的严格分离][
对 $B : ell_infinity^3 -> ell_2^3$，$B(x_0, x_1, x_2) = (x_0 + x_1, x_0 + x_2, x_1 + x_2)$，有 $b_1(B) = c_1(B) = sqrt(2) < sqrt(8/3) = d_1(B) = a_1(B)$；其转置 $B^* : ell_2^3 -> ell_1^3$ 满足 $c_1(B^*) = sqrt(8/3)$。
]

现设 $H$ 为复 Hilbert 空间，$D$ 为 $H$ 上可能无界的自伴算子，$E_D$ 为其谱测度。谱酉群定义为 $ e^(i t D) = integral_(-infinity)^infinity e^(i t r) dif E_D(r) $，它满足群律、伴随关系 $(e^(i t D))^* = e^(-i t D)$、保范性与强连续性，并在 $D$ 的本征向量上按相应本征值作用。给定有界算子 $R$，Araki 的第 $n$ 个 Dyson 单形项由 $ E_n (xi) = (i xi)^n integral_(Delta_n) e^(i s_0 xi D) R e^(i s_1 xi D) ... R e^(i s_n xi D) dif s $ 定义，其中积分取遍 $n$ 维满单形上的重心坐标；它满足 $norm(E_n(xi)) <= (abs(xi) norm(R))^n / n!$ 以及 Volterra 型递推。

#theorem[Araki 展开式][
级数 $sum_(n=0)^infinity t^n E_n (xi)$ 在算子范数下绝对收敛，其和记作 $e^(i xi (D + t R))$，并满足 $norm(e^(i xi (D + t R))) <= exp(abs(t) abs(xi) norm(R))$、Duhamel 方程 $ e^(i xi (D + t R)) x = e^(i xi D) x + i t integral_0^xi e^(i (xi - sigma) D) R (e^(i sigma (D + t R)) x) dif sigma $ 以及上链恒等式 $e^(i (xi_1 + xi_2)(D + t R)) = e^(i xi_1 (D + t R)) compose e^(i xi_2 (D + t R))$。
]

#proof[单形项的范数界给出级数的绝对收敛，Duhamel 方程与上链恒等式由单形上的分部积分与重排得到。]

若 $f(x) = integral hat(f)(xi) e^(i xi x) dif xi$ 且各阶矩满足 $integral abs(hat(f)(xi)) abs(xi)^n dif xi <= C^(n+1)$（$C >= 1$），则可定义扰动函数演算 $ f(D + t R) = integral hat(f)(xi) e^(i xi (D + t R)) dif xi $。当 $abs(t) C norm(R) < 1$ 时有 $norm(f(D + t R)) <= C / (1 - abs(t) C norm(R))$，且它按 $t$ 展开的幂级数在算子范数下收敛。高斯函数 $x |-> e^(-x^2)$ 满足上述条件（可取 $C = 3$），而权函数 $(1 + xi^2)^(-1)$ 因二阶矩发散而不满足。若进一步 $(D - i)^(-s)$ 属于迹类理想，且 $f$ 与各 $f(x)(x - i)^m$（$m <= s$）同时满足上述条件，则 $f(D + t R)$ 为迹类算子，其迹作为 $t$ 的函数实解析且光滑，在 $t = 0$ 处的第 $n$ 阶 Taylor 系数为 $n!$ 乘以第 $n$ 个展开项的迹。

设 $P, Q$ 为分别作用在标准 Borel 空间 $X, Y$ 上且相互可交换的投影值测度。二者在 $X times Y$ 上存在唯一的联合乘积投影值测度 $P times.o Q$，满足 $(P times.o Q)(A times B) = P(A) Q(B)$；沿第一投影推前即回到 $P$，且乘积符号的积分分解为 $integral f(x) g(y) dif(P times.o Q) = (integral f dif P) compose (integral g dif Q)$。在紧 Hausdorff 第二可数空间上，由连续函数代数上的张量表示构造的乘积测度与之一致。在 Hilbert–Schmidt 空间上，左乘与右乘给出可交换的谱测度，其乘积测度对符号 $Phi$ 的积分即 Birman–Solomyak 双算子积分，它满足伴随律与迹配对对称性。借助迹类空间与有界算子之间的等距对偶，可定义迹类 Schur 乘子及其范数；若 $Phi(x, y) = sum_n phi_n(x) psi_n(y)$ 且两族函数的平方和分别有界于 $M_1, M_2$，则 $Phi$ 为迹类 Schur 乘子，范数不超过 $M_1 M_2$。

#theorem[Birman–Solomyak 奇异值尾界][
设 $T : H_1 -> H_2$ 为有界算子且 Hilbert–Schmidt 能量有限，则 $s_n(T) <= norm(T)_(upright("HS")) / sqrt(n + 1)$。若 $T$ 的有限秩 Hilbert–Schmidt 逼近误差按多项式速率衰减（逼近的秩不超过 $(2N+1)^d$），则其奇异值具有逐点弱 $ell^p$ 型衰减；若误差按二进尺度可和，则奇异值满足某个 $gamma >= 0$ 的加权平方可和性，而反序非负序列的加权平方可和性又蕴含 $(k + 1)^(1/2 + gamma/2) s_k -> 0$。
]
