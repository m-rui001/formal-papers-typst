== 直觉模糊集、图像模糊集与弱 Kleene 逻辑

#definition[直觉模糊与图像模糊对象][
设 $U$ 为论域。直觉模糊集 $A$ 由隶属函数 $mu_A,nu_A:U->bb(R)$ 组成，满足
$ 0<=mu_A(u),quad 0<=nu_A(u),quad mu_A(u)+nu_A(u)<=1. $
其犹豫度为 $pi_A(u)=1-mu_A(u)-nu_A(u)$，补集交换两个函数；Atanassov 包含序定义为
$ A<=B arrow.l.r.double (forall u in U, mu_A(u)<=mu_B(u) and nu_B(u)<=nu_A(u)). $
直觉模糊值是
$ L^*=lr(\{ (mu,nu) in lr([0,1])^2 | mu+nu<=1 \}) $
中的元素，其得分与精度分别为
$ s(alpha)=mu_alpha-nu_alpha,quad h(alpha)=mu_alpha+nu_alpha. $
两个值的代数和、代数积依次具有坐标
$ lr((mu_alpha+mu_beta-mu_alpha mu_beta,nu_alpha nu_beta)),quad lr((mu_alpha mu_beta,nu_alpha+nu_beta-nu_alpha nu_beta)). $

图像模糊集 $Q$ 由正、中立、负隶属函数 $sigma_Q,tau_Q,gamma_Q$ 组成，三者非负且和不超过 $1$，其拒斥度为
$ rho_Q(u)=1-sigma_Q(u)-tau_Q(u)-gamma_Q(u). $
包含序要求正度、中立度不减而负度不增；二元并逐点取正度最大以及中立度、负度最小，二元交则反之。图像模糊数是相应的三元组，逐点取值给出图像模糊集与 $U->L^*$ 型函数之间的自然双射；补集交换正度与负度并保持中立度。Wu 评分定义为
$ S_W(alpha)=mu_alpha-nu_alpha,quad H_1(alpha)=mu_alpha+nu_alpha,quad H_2(alpha)=mu_alpha+eta_alpha+nu_alpha, $
Wu 序是三元组 $(S_W,H_1,H_2)$ 的字典序；分量偏序要求 $mu,eta$ 不减而 $nu$ 不增。$(r,s,t)$-截集定义为
$ Q_(r,s,t)=lr(\{ u in U | r<=sigma_Q(u) and s<=tau_Q(u) and gamma_Q(u)<=t \}). $
]

#theorem[模糊对象的结构][
在 Atanassov 序下，$op("AIFS")(U)$ 构成完备格，其最小元与最大元分别为 $(0,1)$ 与 $(1,0)$；并、交以及任意上、下确界均由坐标确界给出，补运算是对合且反向保序的。单位区间值函数 $f:U->lr([0,1])$ 通过 $f$ 与 $1-f$ 嵌入，其像恰好是犹豫度恒为零的集合；$L^*$ 本身也是完备格，且 $op("AIFS")(U)$ 与 $U->L^*$ 自然保序同构。得分在严格包含下严格递增，得分与精度共同决定一个值。$L^*$ 继承 $bb(R)^2$ 的子空间拓扑，因而是 Hausdorff 空间，各坐标、得分与精度均连续；代数和、代数积保持 $L^*$，分别以 $(0,1)$、$(1,0)$ 为单位元，并满足交换律及 De Morgan 对偶。

图像模糊集的并、交及非空族交保持三元和约束；截集随参数收紧而缩小，并与二元交及非空族交相容。直觉模糊集以零中立度嵌入图像模糊集，该嵌入保持补运算并把犹豫度映为拒斥度。Wu 序是有界线性序，$(0,0,1)$ 与 $(1,0,0)$ 分别为最小元和最大元，并细化分量偏序。
]

#proof[
格运算由坐标确界逐点给出，其余嵌入、对应与拓扑结论逐点验证或来自子空间拓扑，代数律由坐标计算得到；截集性质归结为逐点不等式，Wu 序的线性性来自三个评分对图像模糊数的决定性。
]

#definition[弱 Kleene 逻辑][
三值真值集为
$ K_3=lr(\{upright("t"),upright("u"),upright("f")\}), $
其中 $upright("u")$ 表示未定义。否定交换真、假并固定未定义元；弱 Kleene 合取与析取均以未定义元为吸收元，在经典真值上退化为布尔合取、析取。在四值空间 $bb(B)^2$ 中，以 $0,1$ 编码布尔值，并定义
$ op("neg")_4(a,b)=(1-a,b),quad op("and")_4((a,b),(a',b'))=(a a',b b'),quad op("or")_4((a,b),(a',b'))=(a+a'-a a',b b'). $
压缩映射为
$ kappa(a,b)=cases(upright("t") & "若" b=1 and a=1, upright("f") & "若" b=1 and a=0, upright("u") & "若" b=0). $

命题公式由原子变量及否定、合取、析取生成；赋值 $V$ 按结构递归给出真值 $op("val")_V(A)$，该值为真时记 $V models A$，语义推论 $Gamma models A$ 表示每个满足 $Gamma$ 的赋值也满足 $A$。对四值赋值，第一坐标按经典布尔运算递归，第二坐标在否定下不变，而合取、析取都取布尔合取。Petrukhin 自然演绎系统 $Gamma tack.r A$ 含假设、同时嫁接前提的结构切规则、爆炸原则、双重否定规则及各联结词的引入与消去规则，删去结构切规则即得无切系统。理论能推出每个公式则称为不一致，否则称为一致；极大一致集还要求对推导封闭，并满足
$ A or B in Delta => (A and B in Delta) or (A and not B in Delta) or (not A and B in Delta). $
公式集 $Delta$ 的典范赋值在原子 $p$ 属于 $Delta$ 而其否定不属于时取真，在相反情形取假，其余情形取未定义。
]

#theorem[弱 Kleene 逻辑的压缩与完备性][
压缩映射 $kappa$ 是从四值运算到弱 Kleene 运算的满同态；对任意四值赋值，公式的两个布尔坐标经 $kappa$ 压缩后，恰好等于该公式在逐点压缩所得三值赋值下的真值。特别地，常值未定义赋值使每个公式都取未定义值，故不存在由空前提语义推出的公式。该语义具有变量包含性：若 $Gamma$ 可满足且 $Gamma models A$，则 $A$ 中出现的每个变量都出现在 $Gamma$ 的某个公式中。结构切规则在无切系统中可容许，因而两种推导关系等价，推导具有语法紧致性；系统对三值语义可靠且强完备，即
$ Gamma tack.r A arrow.l.r.double Gamma models A. $
因此语义推论具有紧致性；当命题变量集非空时，理论一致当且仅当它可满足，并且三值赋值与极大一致集之间由取真集与取典范赋值给出双射。
]

#proof[
压缩同态与公式级恒等式由结构归纳得到，变量包含性通过改变未在前提中出现的变量赋值证明；结构切规则的可容许性对无切推导归纳证明，而有限推导只使用有限多个前提。对不可推导的结论应用 Zorn–Lindenbaum 扩张，再用极大一致集的典范赋值与真值引理，即得强完备性，其余结论随即成立。
]
