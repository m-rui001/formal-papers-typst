== 直觉主义命题逻辑的演算、语义与扩张

#definition[公式、演算与语义][
设 $P$ 为命题变元集合，公式由原子变元、$bot$、合取、析取和蕴涵生成，并规定 $not phi := phi -> bot$。直觉主义 Hilbert 演算记为 $Gamma tack.r_"IPC" phi$；经典演算 $Gamma tack.r_"CPC" phi$ 是在其中加入全部双重否定消去公理；二者均对代入封闭，并具有演绎定理和语法紧致性。

海廷代数 $H$ 上的赋值 $v:P -> H$ 递归解释各联结词，若理论 $Gamma$ 中每个公式均取值 $top$，则称 $v$ 是 $Gamma$ 的模型；按可证双蕴涵作商得直觉主义 Lindenbaum–Tarski 代数，经典演算的相应商为布尔代数。Kripke 模型由预序 $(W,<=)$ 与使每个 $V(p)$ 为上集的持久赋值组成，强迫关系递归定义，原子情形为 $w in V(p)$，而
$ w tack.r_V (phi -> psi) <=> forall u >= w, u tack.r_V phi => u tack.r_V psi. $
局部 Kripke 推论要求每个满足 $Gamma$ 的世界均强迫 $phi$。
]

#definition[负翻译、模态与中间逻辑][
三种负翻译记为 $phi^"GG"$、$phi^"Kol"$ 与 $phi^"Kur"$：Gödel–Gentzen 翻译双重否定原子，保留假命题、合取和蕴涵，并令
$ T_"GG"(phi or psi)=not(not T_"GG"(phi) and not T_"GG"(psi)); $
Kolmogorov 翻译在每个语法节点外加双重否定，Kuroda 翻译只加一层外层双重否定。

内代数是正规模态代数，其必然算子满足 $□a<=a$ 与 $□a<=□□a$，$□$-开元构成
$ cal(O)(A)=lr(\{a in A | □a=a\}). $
Gödel–McKinsey–Tarski 翻译 $T$ 令 $T(p)=□p$，对假命题、合取和析取同态翻译，并令 $T(phi -> psi)=□(T(phi) -> T(psi))$。

中间逻辑是包含直觉主义逻辑、并对肯定前件规则和一致代入封闭的公式集，其代数语义是海廷代数簇。DNA 逻辑对负代入封闭，其代数语义只允许把原子赋为满足 $a=not not a$ 的正则元，相应簇还要求对正则核扩张封闭。
]

#theorem[完备性与有限模型][
对任意理论 $Gamma$ 和公式 $phi$，直觉主义可导性等价于在所有海廷代数模型中成立，也等价于在所有预序或偏序 Kripke 模型中的局部推论；经典可导性等价于在布尔代数中的有效性。空语境下，这些条件还等价于在所有有限海廷代数、有限偏序、有限根偏序以及有限森林偏序中的有效性。
]

#theorem[负翻译、模态嵌入与中间逻辑对偶][
映射 $a mapsto not not a$ 是从海廷代数到其正则元布尔代数的满同态，Glivenko 定理断言
$ Gamma tack.r_"CPC" phi <=> Gamma tack.r_"IPC" not not phi; $
三种负翻译在直觉主义逻辑中彼此双蕴涵，在经典逻辑中均与原公式等价，其中 Gödel–Gentzen 与 Kolmogorov 翻译还具有忠实性。

内代数的开元构成海廷代数，其蕴涵为 $□(not a or b)$，每个海廷代数都可嵌入某个内代数的开元代数。翻译 $T$ 在内代数中的模态值是开元，并等于以 $p mapsto □v(p)$ 为赋值所得的直觉主义值；在预序框架上，模态满足关系与相应的直觉主义强迫关系一致。因此任意理论上的直觉主义推论等价于在所有内代数、预序或偏序上的模态推论，空语境下还可限于有限内代数和有限偏序。

中间逻辑格与海廷代数簇格之间存在由“逻辑所验证的代数”和“代数所验证的逻辑”给出的序对偶同构，DNA 逻辑格与 DNA 簇格同样序对偶；每个 DNA 簇由其正则、次直不可约成员生成。
]

#proof[
Lindenbaum–Tarski 商代数及其泛性质给出代数完备性，素滤子谱上的典范赋值和真值引理给出 Kripke 完备性，有限海廷反模型由 Diego–McKay 构造得到，展开为严格递增有限路径便得到有限森林反模型。双重否定正则化与三种翻译的结论由海廷代数恒等式和公式结构归纳得到；开元上的海廷运算及模态翻译的恒等式同样由结构归纳证明，McKinsey–Tarski 表示由素滤子谱上的复形代数给出。逻辑与簇之间的两个映射由代数完备性和 Birkhoff 可定义性互为逆映射，DNA 情形再对正则核扩张取闭包。
]

#corollary[分离与典型例子][
在中间逻辑格中有严格包含链
$ "IPC" subset "ND" subset "KP" subset.eq "ML" subset "CPC" subset top, $
其中 $"ND"$、$"KP"$ 与 $"ML"$ 分别是负析取逻辑、Kreisel–Putnam 逻辑和 Medvedev 逻辑，除 $"KP" subset.eq "ML"$ 外均为严格包含。Dummett 预线性律对应向上线性，弱排中律对应向上有向性，全部排中律对应关系的对称性。Aczel 锥拼接保持各分支上的强迫关系，并使 Harrop 公式（对合取以及以 Harrop 公式为后件的蕴涵封闭的最小公式类）的有效性传递到新根，因此 Harrop 理论具有析取性质。
]
