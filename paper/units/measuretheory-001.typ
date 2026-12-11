== 容量、信念函数与 Choquet 积分

设 $cal(A)$ 为布尔代数。函数 $f : cal(A) -> bb(R)$ 称为有限可加赋值，如果 $f(bot) = 0$，且对任意不交元 $a, b$ 有 $f(a or b) = f(a) + f(b)$。有限可加赋值满足模律
$ f(a or b) + f(a and b) = f(a) + f(b) $，
并且对任意非空有限族 $(A_i)_(i in I)$ 成立布尔容斥恒等式
$ f(or.big_(i in I) A_i) = sum_(emptyset != J subset.eq I) (-1)^(|J|+1) f(and.big_(j in J) A_j) . $
若还有 $f(top) = 1$ 且 $f$ 非负，则称 $f$ 为有限可加概率测度；它自动单调，并可由有限族两两不交时的可加性刻画。

#definition[Dempster–Shafer 信念函数][
设 $cal(A)$ 为布尔代数。函数 $f : cal(A) -> bb(R)$ 称为信念函数（或全单调的归一化容量），如果 $f(top) = 1$、$f(bot) = 0$、$f$ 非负，并且对任意正整数 $n$ 与任意 $A_1, dots, A_n in cal(A)$ 有
$ sum_(emptyset != J subset.eq lr(\{1, dots, n\})) (-1)^(|J|+1) f(and.big_(j in J) A_j) >= 0 . $
]

信念函数总是超模的，即 $f(a) + f(b) <= f(a or b) + f(a and b)$；特别地它在不交元上超可加，从而单调，信念取 $1$ 的元素对有限交封闭。信念函数有限可加，当且仅当对每个 $a$ 都有 $f(a) + f(a^c) = 1$，此时它恰好是有限可加概率测度。在至少含两个元素的集合 $W$ 上，把 $W$ 映为 $1$、把每个真子集映为 $0$ 的空信念函数是信念函数但不有限可加。

#theorem[Shafer 表示定理][
设 $W$ 为有限集。集函数 $b : cal(P)(W) -> bb(R)$ 是信念函数，当且仅当存在基本概率赋值 $m$，即满足 $m(emptyset) = 0$、$m >= 0$ 与 $sum_(B subset.eq W) m(B) = 1$ 的集函数，使得
$ b(X) = sum_(B subset.eq X) m(B) quad (X subset.eq W) . $
此时 $m$ 由 Möbius 反演唯一确定：
$ m(A) = sum_(B subset.eq A) (-1)^(|A without B|) b(B) . $
]

#proof[正向结论由布尔容斥恒等式给出全单调性；反向则对全单调不等式归纳，得到反演系数逐点非负。幂集格上的 Möbius 反演互为逆运算，故质量函数唯一。]

由此可知：$b$ 有限可加当且仅当质量全部集中在单点上，即 $sum_(x in W) b(\{x\}) = 1$；信念为 $1$ 的集合的全体之交（核）恰为所有焦元（$m(A) > 0$ 的集合）之并；若一族集合的真子集信念均为零，则它们的信念之和不超过 $1$。

再考虑一般子集族上的实值容量。设 $cal(S) subset.eq cal(P)(Omega)$，$nu : cal(P)(Omega) -> bb(R)$。若 $nu$ 在 $cal(S)$ 上非负且 $nu(emptyset) = 0$，则称其为 $cal(S)$ 上的容量；再要求保持包含关系即得单调容量。在单调容量中，对不交元成立 $nu(A union B) <= nu(A) + nu(B)$ 的称为次可加的，成立 $nu(A union B) + nu(A inter B) <= nu(A) + nu(B)$ 的称为次模的，反向不等式给出超模容量。还可进一步要求下连续、上连续与阶连续，并定义遗传零集与零可加性。取 $cal(S)$ 为可测集族，即得可测空间上的相应概念。

#proposition[单调次可加容量][
设 $nu$ 为可测空间上的单调次可加容量。则对任意可测集 $A, B$ 有 $nu(A union B) <= nu(A) + nu(B)$ 以及
$ abs(nu(A) - nu(B)) <= nu(A without B union B without A) . $
此外 $nu$ 零可加，并且上连续蕴含下连续。
]

#proof[把并集分解为不交并，并对对称差的两部分分别使用单调性与次可加性；零集情形由同两个性质直接得到。]

与容量相联系的还有共轭集函数 $overline(nu)(A) = nu(Omega) - nu(A^c)$：它在空集取零的集函数上是对合，把单调容量映为单调容量，把次模集函数映为超模集函数，并把上连续换成下连续。容量还可外延到任意子集，令
$ nu^*(S) = op("inf") lr(\{ nu(A) | A "可测且" S subset.eq A \}) $，
则它在可测集上与 $nu$ 一致，是全幂集上的单调容量；若 $nu$ 单调且次可加，外延仍次可加。有限测度的实值函数是单调、次模、阶连续且零可加的容量；凹畸变与平方根畸变 $A |-> sqrt(mu(A))$ 给出次模容量。

#definition[Choquet 积分][
设 $nu$ 为可测空间 $(Omega, cal(F))$ 上的集函数，$f$ 为有界可测函数。其 Choquet 积分定义为
$ integral^"C"_nu f = integral_0^infinity nu(lr(\{ x | t <= f(x) \})) dif t + integral_(-infinity)^0 (nu(lr(\{ x | t <= f(x) \})) - nu(Omega)) dif t . $
若 $a <= f <= b$，则它等于 $a nu(Omega) + integral_a^b nu(lr(\{ x | t <= f(x) \})) dif t$。
]

#theorem[次可加性与共单调可加性][
若 $nu$ 是次模容量，$f, g$ 是有界可测函数，则
$ integral^"C"_nu (f + g) <= integral^"C"_nu f + integral^"C"_nu g . $
若 $nu$ 只是单调容量，而 $f, g$ 共单调，则等号成立。
]

#proof[把积分写成水平集上的分层表示，并逐层使用次模不等式。共单调时两函数的水平集两两嵌套，分层求和可以直接重排。]

Choquet 积分对被积函数单调、可平移、对非负数齐次，常数函数 $c$ 的积分为 $c nu(Omega)$，并且关于上确界范数是 Lipschitz 的。当 $nu$ 取有限测度时，它与通常的积分一致。限制到可测子集 $S$ 上时，用 $A |-> nu(A inter S)$ 代替 $nu$ 即可，相应的性质与界逐条成立。

#example[单调集测度与离散积分][
在有限集合上，取值于非负实数、在空集上为零且单调的集函数称为单调集测度。设 $x_((1)) <= dots <= x_((n))$ 是 $x$ 的排序值，$U_k$ 是秩不小于 $k$ 的指标构成的上尾集。则生存函数 $t |-> mu(lr(\{ i | t < x_i \}))$ 是阶梯函数，而离散 Choquet 积分与 Shilkret 积分分别为
$ integral^"C"_mu x = sum_(k=1)^n x_((k)) (mu(U_k) - mu(U_(k+1))) , quad integral^"S"_mu x = max_k x_((k)) mu(U_k) , $
其中 $U_(n+1) = emptyset$。二者与排序置换的选取无关，并对被积函数单调。计数测度与二进测度 $E |-> sum_(i in E) 2^i$ 是典型的单调集测度，后者在整个幂集上严格单调。
]
