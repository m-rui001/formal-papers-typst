== Deligne 超 Kloosterman 和的界

设 $p$ 为素数，$bb(C)_p$ 为 $bb(Q)_p$ 的代数闭完备化。Artin–Hasse 指数级数
$ E_p(X) = op("exp")(sum_(m >= 0) X^(p^m) / p^m) $
的系数由递推 $k c_k = sum_(p^m <= k) c_(k - p^m)$ 唯一确定，并满足函数方程 $E_p(X)^p = op("exp")(p X) E_p(X^p)$。

#theorem[Artin–Hasse 级数的整性][
对每个素数 $p >= 2$，$E_p(X)$ 及其逆级数 $E_p(X)^(-1)$ 的全部系数都属于 $bb(Z)_((p))$，因而落在 $bb(C)_p$ 的赋值环中。
]
#proof[
对系数递推作归纳，并用 $p$-进赋值控制递推中出现的各 $p^m$ 项；逆级数的整性由同一递推的对偶形式得到。
]

Dwork 的分裂函数来自 Artin–Hasse 级数的一个根。取 $pi in bb(C)_p$ 使 $pi^(p-1) = -p$；在闭球 $norm(u - 1) <= p^(-1)$ 上，由 $pi$ 的各次幂构成的级数给出一个压缩自映射，其唯一不动点 $u^*$ 给出 $gamma = pi u^*$，满足 $sum_(m >= 0) gamma^(p^m) / p^m = 0$。相应的分裂函数 $theta^+(y)$ 满足
$ theta^+(y)^p = op("exp")(p gamma y) op("exp")(sum_(m >= 0) (gamma y)^(p^(m+1)) / p^m) $，
并且 $theta^+(1)^p = 1$ 而 $theta^+(1) != 1$；这给出 Teichmüller 提升与加性特征的构造。权指数 $b = 1/(p-1) + 1/4$ 与 $c = 3/(4(p-1))$ 决定了后文 Koszul 复形与 Frobenius 算子的收敛半径。

#definition[Dwork 过收敛空间][
设 $n >= 1$，$rho > 0$。Dwork 空间 $cal(D)_(p, n, rho)$ 是 $bb(C)_p$ 上由多元幂级数 $sum_v a_v x^v$ 构成的 Banach 代数，其条件为 $norm(a_v) p^(rho sum_j v_j) -> 0$，其中 $v$ 遍历 $n$ 重指标。
]

在 $n = m + 1$ 维时，以 $cal(D)_(p, m+1, rho)$ 为系数构造 Koszul 复形，其第 $r$ 次微分为 $r$-形式上的 Koszul 微分，并满足 $d_(r+1) d_r = 0$。对符号 $s in bb(Z)^times$ 作扭曲后，相对算子为 $D_(i,s) - D_(m,s)$，首选同伦与余项的复合满足压缩估计 $norm(d_R s_L) <= p^(-1/4) < 1$，于是超度量 Neumann 级数给出同伦算子以及到上同调的投影。由此定义 Frobenius 矩阵 $A_p^s(t)$ 与 $A_q^s(t)$。

#theorem[Dwork 迹公式][
设 $d, r >= 1$，$s in bb(Z)^times$。Frobenius 矩阵 $A_(p^(d r))^s(t)$ 在 Teichmüller 提升 $t_0$ 处的迹，等于 $(-1)^m$ 乘以 $bb(F)_(p^(d r))$ 上 $(m+1)$ 维超 Kloosterman 和。
]
#proof[
把 Frobenius 算子按 Koszul 上同调的循环基展开，再用分裂函数在 Teichmüller 纤维上的取值展开迹；余项由压缩估计控制。
]

解析方面需要加权 $c_0$ Banach 空间上的核算子理论。核算子的第 $m$ 个 Fredholm 系数为 $(-1)^m$ 乘以所有 $m$ 阶主子式之和，所得的 $op("det")(1 - T u)$ 是 $p$-进整幂级数，并可由有限秩截断逼近。整幂级数在非零点 $z$ 处可被 $1 - z^(-1) X$ 整除，零点重数唯一，并在重标度下严格增加。

#theorem[Serre–Riesz 谱定理][
设 $u$ 为加权 $c_0$ Banach 空间上的核算子。若 $op("det")(1 - z u) = 0$ 且 $z != 0$，则 $z^(-1)$ 是 $u$ 的特征值。
]

代数方面使用 Picard–Vessiot 理论。设 $(L, D)$ 为特征零的微分域，常数域 $K$ 代数闭。Picard–Vessiot 代数由基本矩阵的元素 $Z_(i j) = sum_k Phi^(-1)_(i k) times.o_L Phi_(k j)$ 生成，它带有典范的交换 Hopf 代数结构，其 $K$-点群与微分 Galois 群典范同构。对被其分裂的微分模 $(M, nabla)$，解空间 $V(M) = op("ker")(nabla_E)$ 上有 Galois 作用，且微分于模与不变子空间一一对应。

#theorem[微分半单性的 Galois 判别][
设 $(M, nabla)$ 为被 Picard–Vessiot 域分裂的有限维微分模。则 $M$ 微分半单，当且仅当 $V(M)$ 上的微分 Galois 群表示半单。
]
#proof[
不变子空间与微分子模的对应把不变补空间翻译为微分直和分解；反向由表示的完全可约性得到。
]

作为其推论，半单微分模对直和、微分子模、张量积与对偶封闭。另一条代数线索是幂零 Jordan 块的 $frak("sl")_2$ 纯性，它与张量矩阵代数的乘法性、迹与转置恒等式一起控制了 Dwork 联络的残余。

最后，Borel–Dwork 判别法以 Hankel 行列式刻画幂级数的有理性：Hankel 行列式最终为零的序列对应有理幂级数。有限域模型给出 $bb(F)_(p^(d m))$ 的典范实现，以及 $2k$ 次矩的精确整性。

#theorem[Deligne 界][
设 $q$ 为素数幂，$n >= 1$。对每个 $a in bb(F)_q^times$，$n$ 维超 Kloosterman 和的绝对值被 $q^(n/2)$ 乘以一个只依赖于 $n$ 的常数控制；经典界为 $(n+1) q^(n/2)$。
]
#proof[
Dwork 联络的 Koszul 上同调由压缩同伦给出，其 Frobenius 矩阵的迹由迹公式等同于超 Kloosterman 和，$n = 1$ 的情形直接计算。联络的微分半单性来自幂零块的纯性与张量积的半单性，因而 Frobenius 作用是纯的；结合 Borel–Dwork 有理性与整幂级数零点重数的估计即得所述界。
]
