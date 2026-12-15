== 差分隐私与可复合隐私机制

差分隐私以相邻数据集之输出分布不可区分为核心。设 $tilde$ 为数据集空间 $D$ 上的相邻关系，输出均取值于可测空间 $Y$。

#definition[近似不可区分与差分隐私][
称实数 $a,b$ 为 $(alpha,beta)$-不可区分，若
$ a <= e^(alpha) b + beta, quad b <= e^(alpha) a + beta. $
若两个有限测度 $P,Q$ 在每个可测集 $E$ 上的质量均如此，则称二者 $(alpha,beta)$-不可区分。取值于 $Y$ 上有限测度的机制 $M$ 称为 $(epsilon,delta)$-差分隐私，若对任意 $x tilde x'$，$M(x)$ 与 $M(x')$ 为 $(epsilon,delta)$-不可区分；$delta=0$ 时称为纯差分隐私。若机制由带测度的随机种子驱动，则对其推前测度施加同一条件。
]

#theorem[闭包、复合与群隐私][
后处理、概率混合及同一输入上的独立乘积都保持差分隐私；若各机制参数为 $(epsilon_i,delta_i)$，则乘积参数为 $(sum_i epsilon_i,sum_i delta_i)$，自适应顺序复合亦按步累加。沿 $k$ 步相邻链，纯隐私参数乘 $k$；在样本空间上以汉明距离 $d_H$ 相连时，$(alpha,beta)$-隐私放宽为 $(d_H alpha, d_H e^(d_H alpha)beta)$。此外，单步纯 $epsilon$-隐私给出相对熵界 $D_("KL")(P,Q) <= epsilon$，并控制全变差及有限结果空间上的单点 $ell_1$ 差。
]

#definition[标准噪声机制][
设查询 $q:D -> Y -> RR$ 对相邻输入的敏感度为不超过 $Delta$，即 $abs(q(x,y)-q(x',y)) <= Delta$。在有限候选集 $Y$ 上，指数机制取
$ M_E(x,y) = frac(e^(epsilon q(x,y) \/ (2 Delta)), sum_(z in Y) e^(epsilon q(x,z) \/ (2 Delta))). $
在实数或欧氏空间上，拉普拉斯机制取位置 $q(x)$、尺度 $Delta/epsilon$ 的拉普拉斯律及其逐坐标乘积；高斯机制取均值 $q(x)$、协方差 $sigma^2 I$ 的各向同性正态律。
]

#theorem[标准机制的隐私保证][
若 $Delta>0$ 且 $epsilon>=0$，指数机制为 $epsilon$-纯差分隐私，并给次优候选集合以指数尾界。若 $Delta,epsilon>0$，敏感度为 $Delta$ 的标量或 $ell_1$ 向量查询在加入尺度 $Delta/epsilon$ 的拉普拉斯噪声后为 $epsilon$-纯差分隐私。对 $ell_2$ 敏感度不超过 $Delta$ 的查询，令 $nu=(Delta/sigma)^2$，并以 $Q$ 表示标准正态上尾，则当
$ delta_("BW")(epsilon,nu) = Q((epsilon - nu/2)/sqrt(nu)) - e^(epsilon) Q((epsilon + nu/2)/sqrt(nu)) <= delta $
时，各向同性高斯机制为 $(epsilon,delta)$-差分隐私。小预算 $0<epsilon<=1$ 下，标定 $sigma >= Delta sqrt(2 ln(1.25/delta))/epsilon$ 已足够；对同方差单变量高斯，以均值差的平方除以方差代替 $nu$ 后，该条件反向也成立。耦合论证把单步界推广到任意有限维实内积空间及多轮自适应查询。
]

#proof[
指数机制只需将相邻输入的权重比控制在 $e^(epsilon)$ 内；拉普拉斯密度比给出同界。高斯情形将事件质量比较化为半空间比较，由对数似然比的线性性及 Neyman--Pearson 最优性得到单尾松弛，取两个半空间中较小者即得上述松弛。
]

#theorem[高级复合与隐私放大][
以 $D_alpha$ 记 $alpha$ 阶 Rényi 散度。独立乘积的 Rényi 预算按阶相加；当 $alpha>1$ 时，矩转换给出 $epsilon <= gamma + frac(ln(1/delta), alpha -1)$。概率为 $gamma$ 的泊松子采样把纯参数 $epsilon$ 放大为 $ln(1+gamma(e^(epsilon)-1))$，并令松弛乘 $gamma$。利用隐私损失对数似然比的矩生成函数，可得 $k$ 步自适应复合的次线性界；三支最优有限乘积界在轮数充分大时严格优于线性界。纯差分隐私下隐私损失具有次高斯性，因而又得到尖锐的近似最大信息界。
]

#proof[
将每步条件分布之比的矩生成函数归纳相乘，纯参数经指数矩产生高斯型集中，再由 Markov 不等式把对数似然比尾部转化为事件界。乘积的 Rényi 散度由链式法则相加，矩转换来自变分表示。子采样则把每步混合比展开为 $(1-gamma)+gamma e^(epsilon)$，取对数得到放大参数。
]

局域模型把相邻性移到单个观测：若马尔可夫核 $W$ 满足 $W(x)(C) <= e^(epsilon) W(x')(C)$ 对所有输入及可测集 $C$ 成立，则称其为 $epsilon$-局域差分隐私；这等价于所有纤维两两纯 $epsilon$-不可区分。度量隐私则要求机制 $A$ 的输出在 $x,x'$ 间为 $(alpha d(x,x'),beta)$-不可区分。

#theorem[局域收缩与强数据处理][
常数核总是局域的，后处理保持局域性，且 $0$-局域隐私当且仅当所有纤维相同。二元随机响应以概率 $e^(epsilon)/(e^(epsilon)+1)$ 报告真值，恰在 $epsilon>=0$ 时满足 $epsilon$-局域隐私。令
$ c(epsilon) = min(4,e^(2 epsilon))(e^(epsilon)-1)^2. $
对任意 $epsilon$-局域私有核，输出的 Jeffreys 散度及 Kullback--Leibler 散度满足由 $c(epsilon)$ 控制的强数据处理收缩，输入的接近性也随之放大；该系数仅在 $epsilon=0$ 消失，小参数时呈二次量级。非平凡空间上的恒等核不满足任何有限参数局域隐私，说明上述条件不可省略。
]

同一框架还涵盖若干扩展：连通图上的着色隐私可沿最短路迭代上下界，并由边界命中集判定最优扩展；强凸目标扰动借助 Hessian 行列式比获得纯差分隐私；逐点最大泄漏等价于最坏猜测概率比；差分隐私 Fano 界则把邻接链与极小极大检验风险联系起来。
