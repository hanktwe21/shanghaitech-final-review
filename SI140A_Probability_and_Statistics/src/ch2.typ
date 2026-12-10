#import "template.typ": *

= 第 3 章 连续型随机变量：PDF、指数、正态、CLT 与 MGF（Continuous Random Variables）

#block(width: 100%, fill: bg-blue, stroke: (left: 3pt + accent), inset: (x: 10pt, y: 8pt), radius: 2pt)[
  #set text(size: 9.8pt)
  *本章一句话：*离散型的概率是一根根柱子，连续型的概率是"柱子细到极限之后的面积"——$Pr(X in A) = integral_A f_X (x) dif x$。
  这一章只干三件事：*把 PDF 与 CDF 互相翻译并真的把积分算出来*（3.2–3.4）；*背熟三个连续分布*（Uniform 3.4、Exponential 3.5、Normal 3.6）；
  *用 CLT 把"和的分布"近似成正态、用 MGF 把"独立的和"化成乘法*（3.7–3.8）。期末卷里连续型固定占 1–2 道 10 分题，
  2023 卷的 Q6、Q7 全是本章内容，而且都能在作业 9 里找到原型。
]

#v(-0.1em)
#tag[必考] PDF 与 CDF 互推、合法 PDF 求常数、$E[g(X)]$ 的积分、$E[X] = integral_0^oo S(x) dif x$

#tag[必考] 指数分布：无记忆性证明、$min$ 的分布、$P(X_i = min)$、hazard 反求 $E[X]$

#tag[必考] 正态标准化查表、CLT 求最小 $n$、MGF 求矩与"由 MGF 认分布"

#tag[常考] 连续性修正、一维变量替换、$U = F(X)$ 与逆变换法

*本章地图。* 先把"密度"这件事讲清楚：连续型的 $f_X (x)$ 不是概率，*面积才是概率*（3.2）；概率一旦是积分，期望也就是积分，
于是有了 LOTUS 和尾概率公式 $E[X] = integral_0^oo S(x) dif x$（3.3）；接着按"故事"记三个分布——
均匀（3.4）、指数（3.5，全章最常考）、正态（3.6）；然后用 CLT 回答"$n$ 个 iid 之和近似什么"（3.7），
用 MGF 回答"独立的和到底是什么分布"（3.8）；最后补一维变量替换与 $U = F(X)$（3.9），
再拿 2023 真题 Q6、Q7 和作业 9 的六道题把套路走熟（3.10–3.11）。

与前后章的关系：第 2 章的离散分布是"求和版"，本章是"积分版"，两张表逐行对应；
第 4 章联合分布的二重积分完全建立在 $integral f dif x$ 之上；第 5 章的条件期望里，$E[X | X+Y]$ 这类题要先会写本章的卷积；
第 7 章的置信区间则是 CLT 的直接应用。所以本章的积分手感，是后面四章的地基。

== 3.1 考什么、怎么考

连续型在期末卷上是"稳定输出"：2023 卷 Q6（10 分）考指数分布的无记忆性与最小值，Q7（10 分）考
$E[X | X+Y]$ 与 $E[X^2 | X+Y]$，两题都是作业 9 的原题变形；Q8（10 分）用 CLT/Hoeffding 造置信区间，
其中"正态分位数"这一步是本章内容。再往前看，三份期中卷里的连续型题（均匀、指数、PDF 求常数）几乎每年都出现。

#table(columns: (auto, auto, 1fr), inset: (x: 5pt, y: 3pt),
  [题号], [分值], [考什么 · 本章哪一节],
  [2023 Q6(a)], [5], [指数无记忆性 → $E[X_i | X_i > a] = a + 1\/lambda_i$（3.5.2、3.10）],
  [2023 Q6(b)], [5], [$P(X_1 = min(X_1, X_2, X_3))$：积分法 / 对称性（3.5.3、3.10）],
  [2023 Q7(a)(b)], [10], [$E[X | X+Y]$、$E[X^2 | X+Y]$：条件密度是均匀分布（3.5、3.10，主战场在第 5 章）],
  [2023 Q8], [10], [CLT 造置信区间（3.7 只用到正态分位数，完整解法在第 7 章）],
  [作业 9], [100], [P1–P6 覆盖本章全部考点，3.11 精讲其中三题，其余分散在各节],
)

*必须背下来的七条*（其余都可以现场推）：

+ $F(x) = integral_(-oo)^x f(t) dif t$，$f(x) = F'(x)$，$integral_(-oo)^oo f = 1$，$f >= 0$；
+ $E[g(X)] = integral_(-oo)^oo g(x) f(x) dif x$，特别地 $E[X] = integral x f(x) dif x$；
+ $E[X] = integral_0^oo S(x) dif x$（$X >= 0$ 时），$S(x) = 1 - F(x)$；
+ Expo：$f = lambda e^(-lambda x)$，$S = e^(-lambda x)$，$E[X] = 1\/lambda$，$op("Var")(X) = 1\/lambda^2$，无记忆；
+ $min(X_1, dots, X_n) tilde.op "Expo"(sum_i lambda_i)$，$P(X_i = min) = lambda_i \/ sum_j lambda_j$；
+ Normal：$Z = (X - mu)\/sigma$，$Phi(-z) = 1 - Phi(z)$，$P(|Z| <= 2) approx 0.954$；
+ CLT：$frac(S_n - n mu, sigma sqrt(n))$ 近似 $N(0,1)$；MGF：$M_X (t) = E[e^(t X)]$，$M_X^((k))(0) = E[X^k]$，$M_(X+Y) = M_X M_Y$。

#tip[*本章会用到的积分（建议抄在草稿纸角上）*：本章九成的积分只有四种形状——
  $integral x^n dif x = frac(x^(n + 1), n + 1)$；$integral e^(a x) dif x = frac(e^(a x), a)$；
  $integral x e^(a x) dif x = frac(e^(a x), a)(x - frac(1, a))$（分部一次）；
  $integral_0^oo x^n e^(-lambda x) dif x = frac(n!, lambda^(n + 1))$（Gamma 积分，$n$ 为非负整数）。
  遇到 $integral (a x + b)^n dif x$ 先换元 $u = a x + b$；遇到 $integral x e^(-lambda x) dif x$ 就分部，
  取 $u = x$、$dif v = e^(-lambda x) dif x$。*先认出形状，再动手，比硬积快十倍。*]

== 3.2 连续型随机变量与 PDF

=== 3.2.1 什么是连续型：CDF 可微

#term("连续型随机变量", "continuous random variable")的定义只有一句：*它的 CDF $F_X$ 是连续且（除有限个点外）可微的*。
允许有端点不可导（例如均匀分布在 $a, b$ 处），只要别的地方都光滑。

由此得到本章所有计算的源头——#term("概率密度函数", "probability density function, PDF")：

#fx[$f_X (x) = F_X'(x), quad F_X (x) = integral_(-oo)^x f_X (t) dif t$]

一句话理解：*$F$ 是"累积到 $x$ 为止的面积"，$f$ 是"这一点处面积的增长速度"*。所以"求 PDF"就是求导，
"求 CDF"就是积分，两者之间没有第三种运算。

把离散型与连续型并排放，差别一目了然（这张表建议直接背，考试时用来检查"我是不是把求和写成积分了"）：

#set text(size: 9pt)

#table(columns: (auto, 1fr, 1fr), inset: (x: 5pt, y: 2.5pt),
  [], [离散型], [连续型],
  [描述工具], [$p_X (x) = Pr(X = x)$], [$f_X (x) = F_X'(x)$],
  [求概率], [$Pr(X in A) = sum_(x in A) p_X (x)$], [$Pr(X in A) = integral_A f_X (x) dif x$],
  [单点概率], [$Pr(X = a)$ 可以大于 0], [$Pr(X = a) = 0$ 恒成立],
  [归一化], [$sum_x p_X (x) = 1$], [$integral_(-oo)^oo f_X (x) dif x = 1$],
  [期望], [$E[X] = sum_x x p_X (x)$], [$E[X] = integral x f_X (x) dif x$],
  [CDF 形状], [阶梯（有跳跃）], [连续曲线（无跳跃）],
)

#set text(size: 10.2pt)

#warn[连续型下 $Pr(X = a) = 0$ 对任何 $a$ 成立（积一个点，面积为零）。因此 $Pr(a < X < b) = Pr(a <= X <= b)$，
端点写不写等号都不影响答案。这条与离散型完全相反，考试里常拿它设陷阱："$Pr(X = 3)$ 是多少？"答案就是 0。]

顺带一个常考的推论：若 $X, Y$ 独立且都连续，则 $Pr(X = Y) = 0$。理由：$Pr(X = Y = a) = Pr(X = a) Pr(Y = a) = 0$，
再对不可数个 $a$ 积分仍然是 0。这条在"两个连续变量谁大"的题里直接决定答案是不是 $1\/2$。

=== 3.2.2 PDF 的四条性质（$f$ 可以大于 1）

合法 PDF 只有两条硬性要求，另外两条是用法：

+ *非负*：$f(x) >= 0$；
+ *积分为 1*：$integral_(-oo)^oo f(x) dif x = 1$；
+ 区间概率：$Pr(a < X < b) = integral_a^b f(x) dif x = F(b) - F(a)$；
+ 小区间近似：$Pr([x, x + omega]) approx f(x) dot omega$（$omega$ 很小时）。

第 3 条是连续型的"主公式"，几乎所有题的第一步都是把要求的事件写成一个积分。
第 4 条是"密度"这个名字的来源：*$f(x)$ 是单位长度的概率*，所以它当然可以超过 1。

#fig("pdf_shapes", [三种连续密度：均匀（矩形）、指数（从 $lambda$ 开始单调下降）、正态（钟形，$mu$ 处最高）。注意纵轴是"密度"不是"概率"，
  矩形高度 $1\/(b-a)$ 在 $b - a < 1$ 时大于 1，完全合法], w: 82%)

*密度大于 1 的例子（考场一句话就能说清）。* 设 $X tilde.op "Unif"(0, 1/2)$，则 $f(x) = 1\/(1/2) = 2$ 在 $(0, 1/2)$ 上。
$f = 2 > 1$，但 $Pr(X in (0, 1/2)) = integral_0^(1\/2) 2 dif x = 1$，没有任何矛盾。
对应地 $Pr(X = 0.3) = 0$：*某一点的概率是 0，但密度可以是 2*。

=== 3.2.3 两个方向的手把手演算

*(A) CDF → PDF：链式法则不要漏。* 莱斯分布（Rayleigh）的 CDF 是 $F(x) = 1 - e^(-x^2\/2)$，$x > 0$。求 $f$。

外层 $e^(u)$ 求导得 $e^(u)$，内层 $u = -x^2\/2$ 求导得 $-x$，两者相乘：

#fx[$f(x) = F'(x) = 0 - e^(-x^2\/2) dot (-x) = x e^(-x^2\/2), quad x > 0$]

*(B) PDF → CDF：分段积分，边界要"接上"。* 设

#fx[$f(x) = cases(x & 0 < x <= 1, 2 - x & 1 < x < 2, 0 & "otherwise")$]

先验算：$integral_0^1 x dif x + integral_1^2 (2 - x) dif x = 1/2 + 1/2 = 1$，合法。
再分段积分。$0 < x <= 1$ 时

#fx[$F(x) = integral_0^x t dif t = frac(x^2, 2)$]

$1 < x < 2$ 时，从 0 积到 1 再积到 $x$：

#fx[$F(x) = frac(1, 2) + integral_1^x (2 - t) dif t = frac(1, 2) + [2t - frac(t^2, 2)]_1^x = 1 - frac((2 - x)^2, 2)$]

检查接缝：$x -> 1^+$ 时 $1 - (1)^2\/2 = 1\/2$，与左边 $1^2\/2 = 1\/2$ 接上；$x -> 2^-$ 时 $1 - 0 = 1$，收敛到 1。
*分段 CDF 的分数全在这两个接缝上*，写完一定代端点验算。

于是完整写法：

#fx[$F(x) = cases(0 & x <= 0, x^2\/2 & 0 < x <= 1, 1 - (2 - x)^2\/2 & 1 < x < 2, 1 & x >= 2)$]

=== 3.2.4 怎么用：求常数 $c$ 的三步

不论 $f$ 长什么样，"含未知常数"的题都是同一个流程：

+ *写归一化方程*：$integral_(-oo)^oo f(x) dif x = 1$（分段就拆成几个积分相加）；
+ *算积分*：多项式就展开逐项积，指数就凑 $integral e^(-lambda x) dif x = 1\/lambda$；
+ *回代验算*：把 $c$ 代回去，检查 $f >= 0$ 且积分为 1。

#ex([带常数 $c$ 的 PDF（作业 9 P2 的分布）])[
  设 $X$ 的 PDF 为 $f(x) = c x$（$0 < x <= 1$）、$f(x) = c(2 - x)$（$1 < x < 2$）、其余为 0。
  (a) 求 $c$；(b) 写出 $F_X (x)$；(c) 求 $Pr(1/2 < X < 3/2)$。
  #cn[读题：这是一个"三角形"密度，峰在 $x = 1$、高 $c$。求 $c$ 就是算三角形面积 $= c dot 1 = 1$，
  所以 $c = 1$。这类题最快的验算是"面积 = 1"，比硬积更快，但答卷上仍要写出积分式。]
  #eng[
    (a) The total area under the PDF must be 1:
    $integral_0^1 c x dif x + integral_1^2 c(2 - x) dif x = c dot frac(1, 2) + c dot frac(1, 2) = c = 1$,
    so $c = 1$.
    (b) For $0 < x <= 1$, $F(x) = integral_0^x t dif t = x^2 \/ 2$. For $1 < x < 2$,
    $F(x) = 1\/2 + integral_1^x (2 - t) dif t = 1 - (2 - x)^2 \/ 2$. Hence
    $F(x) = cases(0 & x <= 0, x^2\/2 & 0 < x <= 1, 1 - (2 - x)^2\/2 & 1 < x < 2, 1 & x >= 2)$.
    (c) $Pr(1\/2 < X < 3\/2) = F(3\/2) - F(1\/2) = (1 - 1\/8) - 1\/8 = 3\/4$.
  ]
  #cn[三个易错点：① 第二段积分要从 $1$ 开始累加，别忘了前面的 $1/2$；② $F$ 在 $x = 2$ 之后必须写 1，
  很多人只写两段；③ 求区间概率一律用 $F(b) - F(a)$，不要重新积分（多一次出错机会）。]
]

=== 3.2.5 中位数与分位数：从密度读"典型值"

#term("中位数", "median")是把面积一分为二的点：$F(m) = 1/2$。更一般地，$p$-分位数 $q_p$ 满足 $F(q_p) = p$
（$F$ 严格递增时唯一）。考法只有一个：*先判断 $p$ 落在 $F$ 的哪一段，再在那一段上解方程*。

以 3.2.4 的三角形密度（$c = 1$）为例：$F(x) = x^2\/2$（$0 < x <= 1$），$F(x) = 1 - (2 - x)^2\/2$（$1 < x < 2$）。

- 中位数：$F(1) = 1/2$，所以 $m = 1$（密度关于 $x = 1$ 对称，不解方程也知道）。
- $0.9$-分位数：$p = 0.9 > 1/2$，落在第二段，解 $1 - (2 - q)^2\/2 = 0.9$，得 $(2 - q)^2 = 0.2$，
  即 $q = 2 - sqrt(0.2) approx 1.553$。

#tip[两个好用的事实：① 连续型的中位数永远满足 $F(m) = 1/2$，不用讨论端点；② 中位数是*最小化 $E|X - m|$* 的点
  （而均值 $mu$ 最小化的是 $E[(X - m)^2]$）。作业 9 P1(b) 算的 $E|X - 1|$ 其实就是"到中位数的平均距离"，
  所以那题答案 $3/8$ 有直观含义：平均每点离中位数 $0.375$，而支撑长只有 2。]

== 3.3 期望：LOTUS 与尾概率公式

=== 3.3.1 $E[X]$ 与 LOTUS

连续型的期望是把离散型的求和换成积分，*权重从 $p_X (x)$ 换成 $f_X (x) dif x$*：

#fx[$E[X] = integral_(-oo)^oo x f_X (x) dif x, quad E[g(X)] = integral_(-oo)^oo g(x) f_X (x) dif x$]

第二条叫 #term("无意识统计学家法则", "law of the unconscious statistician, LOTUS")，意思是：*算 $g(X)$ 的期望时，
不需要先求 $g(X)$ 的分布*，直接把 $g$ 塞进积分即可。这一条能省掉一整道变量替换题，考场上优先用它。

#tip[判断该用 LOTUS 还是先求分布：题目问 $E[g(X)]$、$op("Var")(g(X))$、$Pr(g(X) > a)$ 时，
前者用 LOTUS 直接积，后者才需要先求 $g(X)$ 的分布（3.9）。$E[|X - 1|]$ 这类带绝对值的，按零点拆成两段积分即可。]

=== 3.3.2 尾概率公式：$E[X] = integral_0^oo S(x) dif x$

对非负连续随机变量，设生存函数 $S(x) = 1 - F(x) = Pr(X > x)$，则

#fx[$E[X] = integral_0^oo S(x) dif x$]

*为什么成立（交换积分次序，一步就够）*：

#fx[$integral_0^oo S(x) dif x = integral_0^oo integral_x^oo f(t) dif t dif x = integral_0^oo integral_0^t f(t) dif x dif t = integral_0^oo t f(t) dif t = E[X]$]

内层 $integral_0^t dif x = t$，于是回到定义。几何上：*把"$X$ 的期望"看成曲线 $S$ 下方的面积*。

#kw[什么时候用：]题目给的分布只容易写出 $S(x) = Pr(X > x)$（指数、几何、最小值、$|X|$），或者要算 $E[X^2]$ 时，
尾概率公式往往比直接积 $x f(x)$ 快得多。$E[X^2] = integral_0^oo 2x S(x) dif x$ 是同一条公式的"二阶版"。

=== 3.3.3 分部积分演练：指数分布的 $E[X]$ 与 $E[X^2]$

设 $X tilde.op "Expo"(lambda)$，$f(x) = lambda e^(-lambda x)$（$x > 0$）。取 $u = x$、$dif v = lambda e^(-lambda x) dif x$，
则 $dif u = dif x$、$v = -e^(-lambda x)$：

#fx[$E[X] = integral_0^oo x lambda e^(-lambda x) dif x = [-x e^(-lambda x)]_0^oo + integral_0^oo e^(-lambda x) dif x = 0 + frac(1, lambda) = frac(1, lambda)$]

边界项为 0 是因为 $x e^(-lambda x) -> 0$（指数压过多项式）。同样的手法做两次，得二阶矩：

#fx[$E[X^2] = integral_0^oo x^2 lambda e^(-lambda x) dif x = [-x^2 e^(-lambda x)]_0^oo + integral_0^oo 2x e^(-lambda x) dif x = frac(2, lambda) dot frac(1, lambda) = frac(2, lambda^2)$]

最后一步把 $integral_0^oo x e^(-lambda x) dif x = 1\/lambda^2$（上一式除以 $lambda$）直接复用。
于是 $op("Var")(X) = 2\/lambda^2 - 1\/lambda^2 = 1\/lambda^2$：*指数分布的均值和标准差相等，都是 $1\/lambda$*。

#warn[分部积分的符号最容易错。记住模板：$integral u dif v = u v - integral v dif u$，其中 $v$ 是 $dif v$ 的原函数。
指数分布里 $dif v = lambda e^(-lambda x) dif x$ 的 $v$ 是 $-e^(-lambda x)$（*带负号*），漏掉这个负号，答案会差一个符号。]

=== 3.3.4 对称性：iid 连续变量的所有次序等可能

设 $X_1, dots, X_n$ iid 且连续（所以没有并列）。由对称性，*任何一种大小次序出现的概率都相同*：

#fx[$Pr(X_(a_1) < X_(a_2) < dots < X_(a_n)) = frac(1, n!)$]

其中 $(a_1, dots, a_n)$ 是 $1, dots, n$ 的任意排列。既然 $n!$ 种次序等可能，那么"$X_i$ 最小"这个事件包含 $(n-1)!$ 种次序：

#fx[$Pr(X_i = min(X_1, dots, X_n)) = frac((n-1)!, n!) = frac(1, n)$]

这条结论在 3.5.3 会被 $lambda_i$ 不同的情形推广成 $lambda_i \/ sum_j lambda_j$。*考场上遇到"谁先发生"，
先想这条，比积分数快十倍*。

=== 3.3.5 期望与方差的性质，以及一次算完三道题的 LOTUS

+ 线性：$E[a X + b] = a E[X] + b$，且 $E[X + Y] = E[X] + E[Y]$（*不需要独立*）；
+ 平移不变、缩放平方：$op("Var")(a X + b) = a^2 op("Var")(X)$；
+ 计算式：$op("Var")(X) = E[X^2] - (E[X])^2$。

第三条的推导只有两行：$op("Var")(X) = E[(X - mu)^2] = E[X^2 - 2 mu X + mu^2] = E[X^2] - 2 mu^2 + mu^2$。
第一条对连续型就是 $integral (a x + b) f(x) dif x = a integral x f(x) dif x + b integral f(x) dif x$——
*纯粹的积分线性性*，没有任何分布假设。

#ex([用 LOTUS 一次算完 $E[X]$、$E[X^2]$ 与方差])[
  设 $X$ 的密度为 $f(x) = frac(3, 4) x (2 - x)$（$0 < x < 2$）。求 $E[X]$、$E[X^2]$、$op("Var")(X)$。
  #cn[读题：把 $x$ 乘进括号展开成多项式，再逐项积，是最不容易错的做法。这个密度关于 $x = 1$ 对称，所以 $E[X] = 1$
  可以预先判断，用来验算。]
  #eng[
    $E[X] = integral_0^2 x dot frac(3, 4) x (2 - x) dif x = frac(3, 4) integral_0^2 (2 x^2 - x^3) dif x = frac(3, 4)[frac(2 x^3, 3) - frac(x^4, 4)]_0^2 = frac(3, 4)(frac(16, 3) - 4) = 1$.
    $E[X^2] = integral_0^2 x^2 dot frac(3, 4) x (2 - x) dif x = frac(3, 4) integral_0^2 (2 x^3 - x^4) dif x = frac(3, 4)[frac(x^4, 2) - frac(x^5, 5)]_0^2 = frac(3, 4)(8 - frac(32, 5)) = frac(6, 5)$.
    Hence $op("Var")(X) = frac(6, 5) - 1 = frac(1, 5)$.
  ]
  #cn[每题都做两个自检：① 对称时 $E[X]$ 应在支撑中点；② 方差必须为正、量级合理。这里标准差约 $0.45$、支撑长 2，
  完全合理。若算出负方差，一定是 $E[X^2]$ 的系数积错了。]
]

== 3.4 均匀分布 Uniform($a$, $b$)

=== 3.4.1 定义与数字特征

#term("均匀分布", "uniform distribution")：在 $(a, b)$ 上"每一点一样密"，密度是常数 $1\/(b - a)$。

#fx[$f(x) = cases(frac(1, b - a) & a < x < b, 0 & "otherwise"), quad F(x) = cases(0 & x <= a, frac(x - a, b - a) & a < x < b, 1 & x >= b)$]

均值与方差（积分手算，考试要能写出来）：

#fx[$E[X] = integral_a^b frac(x, b - a) dif x = frac(1, b - a) dot frac(b^2 - a^2, 2) = frac(a + b, 2)$]

#fx[$E[X^2] = integral_a^b frac(x^2, b - a) dif x = frac(b^3 - a^3, 3(b - a)) = frac(a^2 + a b + b^2, 3) arrow.r.double.long op("Var")(X) = frac((b - a)^2, 12)$]

（方差那一步：$frac(a^2 + a b + b^2, 3) - frac((a + b)^2, 4) = frac(a^2 - 2 a b + b^2, 12)$，通分即可。）
特别地 $U tilde.op "Unif"(0, 1)$ 时 $E[U] = 1/2$、$E[U^2] = 1/3$、$op("Var")(U) = 1/12$——这三个数在 CLT 与 MGF 题里反复出现。

*均匀分布的两个用途。* ① 它是"完全无知"的模型：只知道落在区间内、不知道偏向哪边；
② 它是*造分布的原材料*：$U tilde.op "Unif"(0,1)$ 经过 $F^(-1)$ 就能变成任意连续分布（3.9.3 的逆变换法）。

=== 3.4.2 例题：$n$ 个均匀变量的最小值

#ex([$n$ 个 Unif(0,1) 的最小值的期望与方差])[
  设 $X_1, dots, X_n$ iid $tilde.op "Unif"(0, 1)$，$Y = min(X_1, dots, X_n)$。求 $E[Y]$ 与 $op("Var")(Y)$。
  #cn[读题：直接对 $Y$ 的密度积分要先求 $f_Y$（$n(1-y)^(n-1)$），容易算错；用尾概率公式只要 $S_Y (y) = Pr(Y > y)$，
  而"最小值大于 $y$"等价于"每一个都大于 $y$"，由独立性直接乘起来。这就是 3.3.2 说的"$S$ 好写就用尾概率公式"。]
  #eng[
    For $0 < y < 1$, the event $\{Y > y\}$ is exactly the event that all $X_i > y$, so by independence
    $S_Y (y) = Pr(Y > y) = product_(i=1)^n Pr(X_i > y) = (1 - y)^n$.
    By the tail formula,
    $E[Y] = integral_0^1 (1 - y)^n dif y = integral_0^1 u^n dif u = frac(1, n + 1)$,
    where $u = 1 - y$, $dif u = -dif y$. For the second moment, $E[Y^2] = integral_0^1 2 y (1 - y)^n dif y$; with the same substitution $u = 1 - y$,
    $E[Y^2] = 2 integral_0^1 (1 - u) u^n dif u = 2(frac(1, n + 1) - frac(1, n + 2)) = frac(2, (n + 1)(n + 2))$.
    Therefore $op("Var")(Y) = frac(2, (n + 1)(n + 2)) - frac(1, (n + 1)^2) = frac(n, (n + 1)^2 (n + 2))$.
  ]
  #cn[直觉检查：$n$ 越大，最小值越靠近 0，$E[Y] = 1\/(n+1) -> 0$，符合。$n = 1$ 时退化为 $E[Y] = 1/2$、$op("Var") = 1/12$，
  与均匀分布一致——*任何一般公式都拿 $n = 1$ 验一遍*，这是最快的自检。]
]

=== 3.4.3 例题：等车时间，以及"均匀没有无记忆性"

#ex("Uniform 的区间概率与条件概率")[
  公交车每 10 分钟一班，你到站的时刻在 $[0, 10]$ 上均匀分布，等车时间 $X tilde.op "Unif"(0, 10)$（分钟）。
  (a) 求 $E[X]$、$op("Var")(X)$；(b) 求 $Pr(X > 7)$；(c) 已知已经等了 5 分钟（即 $X > 5$），
  求还要再等 7 分钟以上的概率，并与 (b) 比较。
  #cn[读题：(c) 是"无记忆性"的对照题。均匀分布的支撑有上界，等得越久说明车"快来了"，所以条件概率一定比无条件概率小。]
  #eng[
    (a) $E[X] = frac(0 + 10, 2) = 5$ minutes, $op("Var")(X) = frac((10 - 0)^2, 12) = frac(25, 3)$.
    (b) $Pr(X > 7) = integral_7^10 frac(1, 10) dif x = frac(3, 10) = 0.3$.
    (c) $Pr(X > 12 | X > 5) = frac(Pr(X > 12), Pr(X > 5)) = frac(0, 1\/2) = 0$, since $X <= 10$ always.
    This differs from $Pr(X > 7) = 0.3$, so the uniform distribution is *not* memoryless.
  ]
  #cn[若把 (c) 改成"再等 2 分钟以上"：$Pr(X > 7 | X > 5) = (0.3)\/(0.5) = 0.6$，而 $Pr(X > 2) = 0.8$，仍然不等。
  *只要支撑有界，就必然没有无记忆性*——等得越久，剩余时间越短。指数分布是唯一"等多久都一样"的连续分布（3.5.2）。]
]

== 3.5 指数分布 Exponential($lambda$)

=== 3.5.1 定义、CDF 与生存函数

#term("指数分布", "exponential distribution")建模"等待一个事件发生的时间"：等待公交、放射性衰变、下一次电话呼入。
参数 $lambda > 0$ 是*单位时间的发生率*（rate）。

#fx[$f(x) = cases(lambda e^(-lambda x) & x > 0, 0 & x <= 0), quad F(x) = 1 - e^(-lambda x), quad S(x) = e^(-lambda x) quad (x > 0)$]

验算归一化：$integral_0^oo lambda e^(-lambda x) dif x = [-e^(-lambda x)]_0^oo = 0 - (-1) = 1$。
均值与方差（3.3.3 已用分部积分算出）：$E[X] = 1\/lambda$，$op("Var")(X) = 1\/lambda^2$。

#warn[参数化陷阱：本课程用*率* $lambda$，$f = lambda e^(-lambda x)$，$E[X] = 1\/lambda$。
有些教材（和某些软件）用*尺度* $beta = 1\/lambda$ 写成 $f = e^(-x\/beta)\/beta$。考试只认 $lambda$，别混。
另外 $lambda$ 越大等待越短——"率高则等得短"，用这句话检查答案方向。]

=== 3.5.2 无记忆性：完整证明

#term("无记忆性", "memoryless property")：已经等了 $s$ 小时，再等 $t$ 小时的概率，和从零开始等 $t$ 小时一样：

#fx[$Pr(X > s + t | X > s) = Pr(X > t), quad s, t > 0$]

*完整证明（三步，考试照抄）*：

+ 条件概率定义：$Pr(X > s + t | X > s) = frac(Pr(X > s + t, X > s), Pr(X > s))$；
+ 事件包含：因为 $s + t > s$，$\{X > s + t\} subset \{X > s\}$，交集就是 $\{X > s + t\}$，所以分子 $= Pr(X > s + t)$；
+ 代入 $Pr(X > x) = e^(-lambda x)$：

#fx[$frac(Pr(X > s + t), Pr(X > s)) = frac(e^(-lambda (s + t)), e^(-lambda s)) = e^(-lambda t) = Pr(X > t)$]

*这一步的关键是指数律*：$e^(-lambda (s+t)) = e^(-lambda s) e^(-lambda t)$，指数相加变乘法。
任何别的分布都做不到这一点——这正是下面这条定理的内容。

#kw[唯一性（了解，但常考简答）：]若正连续随机变量 $X$ 满足无记忆性，则 $X$ 必服从指数分布。
证明思路：令 $S(x) = Pr(X > x)$，无记忆性给出 $S(s + t) = S(s) S(t)$；唯一满足这个函数方程的单调递减函数是
$S(x) = e^(-lambda x)$（取 $lambda = -ln S(1)$ 即可）。所以"无记忆"与"指数"是等价的。

#fig("geom_memoryless", [几何分布的无记忆性：条件 $X > 3$ 之后，剩下的分布形状与原来完全一样（只是整体右移）。
  指数分布是它的连续版本：$Pr(X > m + n | X > m) = Pr(X > n)$], w: 62%)

*直觉版本（答题时写一句就够）*：指数分布描述"完全随机、不老化"的等待——已经等了 3 小时，并不会让下一次更近，
也不会让它更远。所以"剩下的等待时间"与"已经过去的时间"独立同分布。

=== 3.5.3 最小值与"谁先发生"

*（1）最小值仍是指数。* 设 $X_1, dots, X_n$ 独立，$X_j tilde.op "Expo"(lambda_j)$，$L = min(X_1, dots, X_n)$。用生存函数：

#fx[$S_L (t) = Pr(L > t) = Pr(X_1 > t, dots, X_n > t) = product_(j=1)^n e^(-lambda_j t) = e^(-(sum_j lambda_j) t)$]

右边正是 $"Expo"(sum_j lambda_j)$ 的生存函数，所以

#fx[$L tilde.op "Expo"(lambda_1 + dots + lambda_n), quad E[L] = frac(1, lambda_1 + dots + lambda_n)$]

*（2）谁是最小值的概率。* 先把"$X_i$ 最小"按 $X_i$ 的取值 $t$ 切开（全概率公式的连续版）：
$X_i$ 落在 $t$ 附近的密度是 $f_i (t) dif t$，此时要所有其他 $X_j > t$，概率 $product_(j != i) S_j (t)$。相乘再对 $t$ 积分：

#fx[$Pr(X_i = min) = integral_0^oo f_i (t) product_(j != i) S_j (t) dif t = integral_0^oo lambda_i e^(-lambda_i t) e^(-(Lambda - lambda_i) t) dif t = lambda_i integral_0^oo e^(-Lambda t) dif t = frac(lambda_i, Lambda)$]

其中 $Lambda = sum_j lambda_j$。检验：各概率之和 $sum_i lambda_i \/ Lambda = 1$；若所有 $lambda$ 相等，得 $1\/n$，与 3.3.4 的对称性结论一致。

#tip[记忆法：把 $lambda_i$ 想成"第 $i$ 个闹钟的响铃速率"，谁是第一个响的，概率就按速率分配——
$lambda_i \/ Lambda$。这也解释了"竞赛"（race）模型：几个指数时钟赛跑，赢家按速率抽签，*而且赢家所用时间与赢家是谁独立*。]

=== 3.5.4 hazard rate：从失效率反求分布

#term("失效率", "failure rate / hazard rate")定义为单位时间内"活到 $t$ 的条件下立刻失效"的速率：

#fx[$r(t) = frac(f(t), 1 - F(t)) = frac(f(t), S(t)) = -frac(d, d t) ln S(t)$]

第二个等号来自 $f = F' = -S'$，第三个等号来自 $frac(-S', S) = -(ln S)'$。*对指数分布，$r(t) = lambda e^(-lambda t)\/e^(-lambda t) = lambda$，是常数*——
"不老化"的另一种说法。

反过来，已知 $r(t)$ 就能解出 $S$：把 $r = -(ln S)'$ 从 0 积到 $t$，

#fx[$ln S(t) = -integral_0^t r(u) dif u, quad S(t) = exp(-integral_0^t r(u) dif u), quad E[X] = integral_0^oo S(t) dif t$]

#ex([作业 9 P6：由 hazard 反求期望（$r(t) = 2t\/(1 + t^2)$）])[
  #hwtag(9) 设 $X$ 是正连续随机变量，PDF $f$、CDF $F$、失效率 $r(t) = 2t\/(1 + t^2)$（$t > 0$）。
  用失效率与生存函数的定义证明 $E[X] = pi\/2$。
  #cn[读题：题目只给 $r$，没给 $f$，所以唯一的路是 $r = -(ln S)'$ → 积分得 $ln S$ → 取指数得 $S$ → 用尾概率公式积 $S$。
  这条链路是"hazard 题"的唯一解法，背下来。]
  #eng[
    Let $S(t) = 1 - F(t)$. Since $r(t) = f(t)\/(1 - F(t)) = F'(t)\/(1 - F(t)) = -S'(t)\/S(t) = -(ln S(t))'$, we have
    $(ln S(t))' = -frac(2t, 1 + t^2)$.
    Integrating from $0$ to $t$ and using $S(0) = 1$ (so $ln S(0) = 0$),
    $ln S(t) = -integral_0^t frac(2u, 1 + u^2) dif u = -ln(1 + t^2)$,
    where the substitution $v = 1 + u^2$, $dif v = 2u dif u$ gives $integral frac(2u, 1 + u^2) dif u = ln(1 + u^2)$.
    Hence $S(t) = 1\/(1 + t^2)$. By the tail formula,
    $E[X] = integral_0^oo S(t) dif t = integral_0^oo frac(1, 1 + t^2) dif t = [arctan t]_0^oo = frac(pi, 2) - 0 = frac(pi, 2)$.
  ]
  #cn[两个细节决定分数：① 积分常数用 $S(0) = 1$ 定出来，不能凭空写；② $integral_0^oo frac(1, 1+t^2) dif t = pi\/2$ 必须写出
  $arctan$ 的原函数，不能只写答案。另外这道题的 $r(t)$ 递增（$t$ 大时 $r -> 2\/t$，实际是先增后减），说明"越老越容易坏"，与指数分布不同。]
]

=== 3.5.5 例题：竞赛模型（谁先坏，坏一台后还要等多久）

#ex("两个指数计时器赛跑")[
  两台服务器独立工作，故障时间 $X_1 tilde.op "Expo"(2)$、$X_2 tilde.op "Expo"(3)$（单位：小时）。
  (a) 求第一台故障发生在 1 小时内的概率；(b) 求"先坏的是 1 号"的概率；
  (c) 已知 1 号先坏，求此刻 2 号还能继续工作的平均剩余时间。
  #cn[读题：最小值 $L = min(X_1, X_2) tilde.op "Expo"(2 + 3)$（3.5.3）；"谁先坏"按速率分配，概率是 $2\/(2 + 3)$；
  (c) 是无记忆性——1 号坏掉的时刻不携带 2 号的任何信息，2 号的剩余寿命仍然是 $"Expo"(3)$。]
  #eng[
    (a) $L tilde.op "Expo"(5)$, so $Pr(L <= 1) = 1 - e^(-5) approx 0.993$.
    (b) $Pr(X_1 < X_2) = frac(lambda_1, lambda_1 + lambda_2) = frac(2, 5) = 0.4$.
    (c) By the memoryless property, given that server 1 fails first, the residual life of server 2 is still $"Expo"(3)$;
    its expectation is $1\/3$ hour $= 20$ minutes.
  ]
  #cn[(c) 的严格说法：$L$ 与"谁赢"独立，且输家的剩余寿命与 $L$ 独立。这是指数竞赛模型最强的结论，
  也是 Poisson 过程"无记忆"的根源；用它可以把大量需要二重积分的题换成一句话。]
]

*三个以上竞赛的链式结论*：$Pr(X_1 < X_2 < X_3) = frac(lambda_1, Lambda) dot frac(lambda_2, lambda_2 + lambda_3)$，
其中 $Lambda = lambda_1 + lambda_2 + lambda_3$。理由：1 号最先之后，剩下两台*重新开始*竞赛（无记忆性），
只是赛场缩小到 2、3 号。

=== 3.5.6 与几何分布、Poisson 过程的联系（了解）

*$omega$-steps 法*（老师课件最后几页）：把一个单位时间切成 $n$ 段，每段长 $omega = 1\/n$，每段开始时抛一次硬币，
成功概率 $lambda omega$。首次成功所需的段数 $Y tilde.op "FS"(lambda omega)$，实际等待时间 $hat(Y) = Y omega$，则

#fx[$Pr(hat(Y) > t) = Pr(Y > t\/omega) = (1 - lambda omega)^(t\/omega) -> e^(-lambda t) quad (omega -> 0)$]

极限用了 $ln(1 - lambda omega) approx -lambda omega$。所以*指数分布是几何分布的连续极限*：
把"每一步都可能成功"细化到无穷，就得到"随时都可能发生"。

*与 Poisson 过程的关系（一句话）*：若事件以率 $lambda$ 的 Poisson 过程到达，则两次到达之间的间隔 $tilde.op "Expo"(lambda)$，
且第 $k$ 次到达的时间 $tilde.op "Gamma"(k, lambda)$（第 4 章卷积）。这条在"排队/到达"类题里很好用。

== 3.6 正态分布 Normal($mu$, $sigma^2$)

=== 3.6.1 标准正态与 $Phi$

#term("标准正态分布", "standard normal distribution")：$Z tilde.op "N"(0, 1)$，密度与 CDF 分别记作 $phi$ 与 $Phi$：

#fx[$phi(z) = frac(1, sqrt(2 pi)) e^(-z^2\/2), quad Phi(z) = integral_(-oo)^z phi(t) dif t$]

$Phi$ 没有初等原函数，所以*考试永远查表或给数值*，你要做的是把任意正态化成 $Z$。

三条对称性（选择题与化简必用）：

+ $phi(z) = phi(-z)$（关于 0 对称）；
+ $Phi(-z) = 1 - Phi(z)$，等价地 $Pr(|Z| <= z) = 2 Phi(z) - 1$；
+ 若 $Z tilde.op "N"(0,1)$，则 $-Z tilde.op "N"(0,1)$。

常用数值：$Phi(1) = 0.8413$，$Phi(1.5) = 0.9332$，$Phi(1.96) = 0.975$，$Phi(2) = 0.9772$，$Phi(2.5) = 0.9938$，
$Phi(1.645) = 0.95$，$Phi(1.17) = 0.879$。

=== 3.6.2 标准化与线性变换

定义：若 $Z tilde.op "N"(0,1)$，则 $X = mu + sigma Z$ 服从 #term("正态分布", "normal distribution") $N(mu, sigma^2)$。于是

#fx[$f_X (x) = frac(1, sigma) phi(frac(x - mu, sigma)), quad F_X (x) = Phi(frac(x - mu, sigma)), quad frac(X - mu, sigma) tilde.op "N"(0, 1)$]

*标准化的三步用法*：① 把事件写成 $X$ 的不等式；② 三边同时减 $mu$、除以 $sigma$（$sigma > 0$ 不变号）；
③ 把 $frac(x - mu, sigma)$ 记成 $z$，查 $Phi$。线性变换的一般结论（MGF 也能证，见 3.8.3）：

#fx[$a + b X tilde.op "N"(a + b mu, b^2 sigma^2), quad b != 0$]

注意方差是 $b^2 sigma^2$：*乘以负数不改变方差，只改变均值*。

=== 3.6.3 矩的奇偶性：$E[Z^(2k+1)] = 0$

由对称性 $Z$ 与 $-Z$ 同分布，所以奇数阶矩全为 0（被对称性抵消）：

#fx[$E[Z^(2k+1)] = 0, quad E[Z^(2k)] = frac((2k)!, 2^k k!) = (2k - 1)!! = 1 dot 3 dot 5 dots (2k - 1)$]

推导（用 MGF，比积分快）：$M_Z (t) = e^(t^2\/2) = sum_(k=0)^oo frac((t^2\/2)^k, k!) = sum_(k=0)^oo frac(t^(2k), 2^k k!)$，
与 $M_Z (t) = sum_n frac(t^n E[Z^n], n!)$ 逐项比较，$t^(2k)$ 的系数给出 $E[Z^(2k)]\/(2k)! = 1\/(2^k k!)$，即上式。
特例：$E[Z^2] = 1$、$E[Z^4] = 3$、$E[Z^6] = 15$。对 $X tilde.op "N"(mu, sigma^2)$，把 $X - mu$ 当成 $sigma Z$：

#fx[$E[(X - mu)^(2k)] = sigma^(2k) (2k - 1)!!, quad E[(X - mu)^(2k+1)] = 0$]

#warn[$E[X^2] = mu^2 + sigma^2$ 而不是 $sigma^2$；$E[X^3] = mu^3 + 3 mu sigma^2$ 不是 0。
"奇偶性"说的是*中心矩* $E[(X - mu)^k]$，不是原点矩。题目写 $E[X^3]$ 时先展开 $(mu + sigma Z)^3$ 再逐项算。]

=== 3.6.4 68-95-99.7 与二元正态预告

#fx[$P(mu - sigma <= X <= mu + sigma) approx 0.6827, quad P(mu - 2 sigma <= X <= mu + 2 sigma) approx 0.9545, quad P(mu - 3 sigma <= X <= mu + 3 sigma) approx 0.9973$]

这三条是"口算量级"的工具：*正态变量几乎不会偏离均值 3 个标准差以上*。做 CLT 题时先用它估个数量级，
再查表算精确值，能立刻发现"$z$ 算反了"这类错误。

*二元正态预告（第 4 章展开）*：若 $X, Y$ 由独立标准正态经线性变换得到，则 $(X, Y)$ 联合正态，
其等高线是椭圆；此时"$rho = 0$"与"独立"等价（一般情形下不成立）。本章只需记住：*正态的和仍是正态*
（3.8.3 用 MGF 一行证完），这条是 CLT 之外正态最重要的封闭性。

=== 3.6.5 例题：查表与反解分位数

#ex("正态概率与分位数")[
  设 $X tilde.op "N"(60, 100)$（即 $mu = 60$、$sigma = 10$）。(a) 求 $Pr(50 < X < 75)$；(b) 求 $c$ 使 $Pr(X > c) = 0.05$。
  #cn[读题：$sigma^2 = 100$ 所以 $sigma = 10$，别拿 100 去除。求分位数时把 $0.05$ 转成 $Phi$ 的自变量，
  用 $Phi(1.645) = 0.95$ 这条常用值。]
  #eng[
    (a) Standardizing, $Z = (X - 60)\/10 tilde.op "N"(0, 1)$, so
    $Pr(50 < X < 75) = Pr(frac(50 - 60, 10) < Z < frac(75 - 60, 10)) = Pr(-1 < Z < 1.5) = Phi(1.5) - Phi(-1)$.
    Using $Phi(-1) = 1 - Phi(1)$, this equals $Phi(1.5) + Phi(1) - 1 = 0.9332 + 0.8413 - 1 = 0.7745$.
    (b) $Pr(X > c) = 1 - Phi((c - 60)\/10) = 0.05$, so $Phi((c - 60)\/10) = 0.95$ and $(c - 60)\/10 = 1.645$.
    Hence $c = 60 + 16.45 = 76.45$.
  ]
  #cn[检查方向：$c$ 应该大于均值 60（因为只留 5% 的右尾），$76.45 > 60$ 合理。
  若算出 $c < mu$，一定是 $1 - Phi$ 与 $Phi$ 用反了——*"右尾小 ⇒ 阈值在均值右边"*，用这句话自查。]
]

=== 3.6.6 例题：正态的线性组合

#ex("独立的线性组合仍是正态")[
  设 $X tilde.op "N"(1, 4)$、$Y tilde.op "N"(2, 9)$ 独立。(a) 求 $X + Y$ 与 $2X - 3Y$ 的分布；(b) 求 $Pr(X < Y)$。
  #cn[读题：正态的线性组合还是正态，均值按线性变、方差按系数平方相加（*只有独立时*才能直接相加）。
  $Pr(X < Y)$ 改写成 $Pr(X - Y < 0)$，把 $X - Y$ 当成一个新的正态变量。]
  #eng[
    (a) $X + Y tilde.op "N"(1 + 2, 4 + 9) = "N"(3, 13)$. For $2 X - 3 Y$: mean $= 2(1) - 3(2) = -4$,
    variance $= 2^2 (4) + (-3)^2 (9) = 16 + 81 = 97$, so $2 X - 3 Y tilde.op "N"(-4, 97)$.
    (b) $X - Y tilde.op "N"(1 - 2, 4 + 9) = "N"(-1, 13)$, hence
    $Pr(X < Y) = Pr(X - Y < 0) = Phi(frac(0 - (-1), sqrt(13))) = Phi(0.277) approx 0.61$.
  ]
  #cn[两个坑：① $2X - 3Y$ 的方差里 $-3$ 要平方，写成 $16 - 81$ 就错了；② 方差相加只在独立时成立，
  若给了相关系数 $rho$，则 $op("Var")(X - Y) = sigma_X^2 + sigma_Y^2 - 2 rho sigma_X sigma_Y$（第 4 章）。
  顺便记一个特例：若 $X, Y$ iid 连续，则 $Pr(X < Y) = 1\/2$，因为"谁大"完全对称——本题均值不同，所以是 $0.61$ 而非 $0.5$。]
]

=== 3.6.7 例题：条件期望 $E[Z | Z > c]$（一次换元就完）

#ex("标准正态的尾部条件期望")[
  设 $Z tilde.op "N"(0, 1)$。(a) 证明 $E[Z | Z > c] = frac(phi(c), 1 - Phi(c))$；(b) 取 $c = 1$ 算出数值。
  #cn[读题：条件期望 = "尾部一阶矩 ÷ 尾部概率"。分子 $integral_c^oo z phi(z) dif z$ 的窍门是 $z phi(z) = -phi'(z)$，
  于是积分直接等于 $phi(c)$，连分部都能省掉。]
  #eng[
    (a) Since $phi'(z) = -z phi(z)$, we get $integral_c^oo z phi(z) dif z = [-phi(z)]_c^oo = phi(c)$. Hence
    $E[Z | Z > c] = frac(integral_c^oo z phi(z) dif z, Pr(Z > c)) = frac(phi(c), 1 - Phi(c))$.
    (b) $phi(1) = 0.24197$ and $1 - Phi(1) = 0.15866$, so $E[Z | Z > 1] approx 1.525$.
  ]
  #cn[两个观察：① $1.525 > c = 1$ 是必然的，因为条件在"已经超过 1"的尾部，平均只会更大；
  ② 尾部越远，$frac(phi(c), 1 - Phi(c))$ 越接近 $c$，所以极端尾部"再多一点"的期望增量趋于 0。
  这题是"条件期望 + 换元"的模板，第 4 章的条件期望题同一套做法。]
]

== 3.7 中心极限定理 CLT

=== 3.7.1 陈述：三种等价写法

设 $X_1, X_2, dots$ iid，$E[X_i] = mu$、$op("Var")(X_i) = sigma^2 in (0, oo)$，$S_n = X_1 + dots + X_n$，$macron(X)_n = S_n \/ n$。则当 $n -> oo$，

#fx[$frac(macron(X)_n - mu, sigma \/ sqrt(n)) = frac(S_n - n mu, sigma sqrt(n)) arrow.r "N"(0, 1) quad "in distribution"$]

三种写法，考试按题目给的形式挑一个：

+ *样本均值版*：$macron(X)_n$ 近似 $N(mu, sigma^2\/n)$——注意方差除以 $n$；
+ *和版*：$S_n$ 近似 $N(n mu, n sigma^2)$——方差乘以 $n$；
+ *标准化版*：上式左边近似标准正态，用来查表。

#warn[CLT 只要求 *iid + 有限方差*，不要求 $X_i$ 本身正态；反过来，$n$ 小时近似可能很差（重尾分布尤其）。
考试里 $n >= 30$ 一般放心用；若题目给 $n = 80$、$n = 100$ 这类数，就是明示"用 CLT"。另外 $op("Var")$ 千万别记成 $sigma^2$——
样本均值的方差是 $sigma^2 \/ n$，这是 CLT 题最常见的失分点。]

=== 3.7.2 五步用法

+ *认 iid*：把题目里的量写成 $n$ 个 iid 之和（或均值），写出单个的 $mu$ 与 $sigma^2$；
+ *写事件*：把要求的概率写成 $macron(X)_n$ 或 $S_n$ 的不等式；
+ *标准化*：减均值、除标准差（均值的标准差是 $sigma \/ sqrt(n)$）；
+ *查表*：化成 $Phi(b) - Phi(a)$，用对称性 $Phi(-z) = 1 - Phi(z)$；
+ *回代*：把 $n$、$mu$、$sigma$ 的具体数代进去，注意"至少/至多"对应的不等号方向。

*求最小 $n$ 的套路*：题目给"概率至少 $1 - alpha$"，先把它写成 $P(|macron(X) - mu| < epsilon) >= 1 - alpha$，
再用 CLT 化成 $2 Phi(frac(epsilon sqrt(n), sigma)) - 1 >= 1 - alpha$，即 $frac(epsilon sqrt(n), sigma) >= z_(alpha\/2)$，
最后*解出 $n$ 并向上取整*（人数、次数必须是整数，"至少"所以取 ceiling）。

=== 3.7.3 连续性修正：De Moivre–Laplace

 $"Bin"(n, p)$ 是 $n$ 个 Bernoulli 之和，CLT 给出 $Y approx N(n p, n p (1 - p))$。但 $Y$ 只取整数，
把"$Y = k$"看成区间 $(k - 1/2, k + 1/2)$ 会更准——这就是 #term("连续性修正", "continuity correction")：

#fx[$Pr(Y = k) approx Phi(frac(k + 1\/2 - n p, sqrt(n p (1 - p)))) - Phi(frac(k - 1\/2 - n p, sqrt(n p (1 - p))))$]

#fx[$Pr(Y <= k) approx Phi(frac(k + 1\/2 - n p, sqrt(n p (1 - p)))), quad Pr(k <= Y <= l) approx Phi(frac(l + 1\/2 - n p, sqrt(n p (1 - p)))) - Phi(frac(k - 1\/2 - n p, sqrt(n p (1 - p))))$]

口诀：*离散变量往"外"扩半步*——$<= k$ 用 $k + 0.5$，$>= k$ 用 $k - 0.5$。

*数值感受（课件例子，$n = 36$、$p = 0.5$、求 $Pr(Y <= 21)$）*：精确值 $0.8785$；不做修正 $Phi(frac(21 - 18, 3)) = Phi(1) = 0.8413$（偏低 3.7 个百分点）；
做修正 $Phi(frac(21.5 - 18, 3)) = Phi(1.17) = 0.879$（几乎精确）。*所以只要 $Y$ 是整数型，就加半步。*

=== 3.7.4 例题：CLT 求最小 $n$（作业 9 P4）

#ex([作业 9 P4：$Y_i = U_i (1 - U_i)$ 的样本均值])[
  #hwtag(9) 设 $U_1, dots, U_n$ iid $tilde.op "Unif"(0,1)$，$Y_i = U_i (1 - U_i)$，$macron(Y) = frac(1, n) sum_i Y_i$。
  (a) 求 $E[Y_i]$ 与 $op("Var")(Y_i)$；(b) 用 CLT 求最小的正整数 $n$，使 $P(|macron(Y) - 1/6| < 1/60)$ 近似不小于 $2 Phi(2) - 1$。
  #cn[读题：(a) 是纯积分，$E[U^k] = 1\/(k+1)$ 逐个用；(b) 的关键是认出 $2 Phi(2) - 1 = P(|Z| < 2)$，
  于是要求"标准化的偏差小于 2"，解一个关于 $n$ 的不等式。]
  #eng[
    (a) Since $E[U_i^k] = integral_0^1 u^k dif u = 1\/(k + 1)$, we have $E[U_i] = 1\/2$, $E[U_i^2] = 1\/3$, $E[U_i^3] = 1\/4$, $E[U_i^4] = 1\/5$. Hence
    $E[Y_i] = E[U_i] - E[U_i^2] = 1\/2 - 1\/3 = 1\/6$,
    $E[Y_i^2] = E[U_i^2] - 2 E[U_i^3] + E[U_i^4] = 1\/3 - 1\/2 + 1\/5 = 1\/30$,
    and $op("Var")(Y_i) = 1\/30 - (1\/6)^2 = 1\/30 - 1\/36 = 1\/180$.
    (b) By the CLT, $macron(Y)$ is approximately $N(1\/6, 1\/(180 n))$. Since $2 Phi(2) - 1 = P(|Z| < 2)$, we need
    $P(|macron(Y) - 1\/6| < 1\/60) approx P(|Z| < frac(1\/60, sqrt(1\/(180 n)))) >= P(|Z| < 2)$,
    which holds if $frac(1\/60, sqrt(1\/(180 n))) >= 2$. Squaring both sides,
    $frac(180 n, 3600) >= 4$, i.e. $n >= 80$. The smallest such integer is $n = 80$.
  ]
  #cn[注意 $op("Var")(Y_i) = 1\/180$ 的算法：先算 $E[Y^2]$ 再减均值平方，中间 $E[U^3]$、$E[U^4]$ 一个都不能漏。
  (b) 的不等式方向：*分母越小、$z$ 越大、概率越大*，所以"要求的 $z$"与"$n$"同向，解出来是 $n >= 80$ 而不是 $n <= 80$。]
]

*再练一个纯 CLT 的"求 $n$"*：设 $X_i$ 的 $mu = 0$、$sigma = 1$，要使 $P(|macron(X)| < 0.1) >= 0.95$，需要
$frac(0.1 sqrt(n), 1) >= 1.96$，即 $sqrt(n) >= 19.6$，$n >= 384.16$，取 $n = 385$。
*注意最后一步永远向上取整*，写 384 就错了（$P$ 会略小于 0.95）。

*真题连接（2023 Q8）*：置信区间 $hat(p) plus.minus z_(delta\/2) sqrt(hat(p)(1 - hat(p))\/N)$ 就是把 CLT 反过来用：
$hat(p)$ 近似 $N(p, p(1-p)\/N)$，所以 $p$ 落在 $hat(p)$ 两侧 $z sqrt(hat(p)(1-hat(p))\/N)$ 内的概率约为 $1 - delta$。
$delta$ 越小、$N$ 越小，区间越宽——这是 Q8 要讨论的两句话，完整解法见第 7 章。

=== 3.7.5 例题：Poisson 与二项的正态近似（含连续性修正）

#ex("用 CLT 近似 Poisson 与 Binomial")[
  (a) 设 $Y tilde.op "Pois"(100)$，用 CLT 加连续性修正求 $Pr(Y <= 110)$。
  (b) 设 $Y tilde.op "Bin"(100, 0.4)$，求 $Pr(Y <= 45)$，并比较"修正"与"不修正"的差别。
  #cn[读题：$"Pois"(100)$ 看成 100 个 iid $"Pois"(1)$ 之和，于是 $mu = sigma^2 = 100$；$"Bin"(100, 0.4)$ 的 $mu = n p = 40$、
  $sigma^2 = n p (1 - p) = 24$。两题都是"整数变量 + 上界"，所以都要把 $110$、$45$ 换成 $110.5$、$45.5$。]
  #eng[
    (a) $Y$ is a sum of 100 iid $"Pois"(1)$ variables, so $Y approx N(100, 100)$. With the continuity correction,
    $Pr(Y <= 110) approx Phi(frac(110.5 - 100, 10)) = Phi(1.05) approx 0.853$.
    (b) $mu = 40$, $sigma^2 = 24$, $sigma = sqrt(24) approx 4.899$. With the correction,
    $Pr(Y <= 45) approx Phi(frac(45.5 - 40, 4.899)) = Phi(1.12) approx 0.869$; without it,
    $Phi(frac(5, 4.899)) = Phi(1.02) approx 0.846$.
  ]
  #cn[差别约 2 个百分点，正好是"半步"的量级。*只要变量是整数（人数、次数、个数），就加半步*；
  若题目已用比例、均值这类连续量表述，则不加。]
]

#phrase[Since $Y$ is a sum of $n$ iid random variables, the CLT gives $Y approx N(n mu, n sigma^2)$; applying the continuity correction, we replace $k$ by $k + 0.5$.][这是"离散变量用 CLT"的标准开场，两句话同时交代模型与修正。]

=== 3.7.6 例题：被加项不是正态也能用 CLT

#ex("100 个均匀变量之和")[
  设 $X_1, dots, X_100$ iid $"Unif"(0, 1)$，$S = sum_i X_i$。用 CLT 近似 $Pr(S > 55)$。
  #cn[读题：单个 $X_i$ 是均匀不是正态，但*和*的分布会被 CLT 拉成正态。先算单项的 $mu$ 与 $sigma^2$，
  再套 $S approx "N"(n mu, n sigma^2)$。这题的意义是让你相信：CLT 不要求被加项正态。]
  #eng[
    Each $X_i$ has $mu = 1\/2$ and $sigma^2 = 1\/12$, so $E[S] = 100 dot 1\/2 = 50$ and $op("Var")(S) = 100\/12 approx 8.333$, $sigma_S approx 2.887$.
    By the CLT, $S approx N(50, 8.333)$, hence
    $Pr(S > 55) approx 1 - Phi(frac(55 - 50, 2.887)) = 1 - Phi(1.73) approx 1 - 0.9582 = 0.042$.
  ]
  #cn[若用连续性修正（$S$ 连续，不加）；若题目问 $S >= 55$ 与 $S > 55$，连续变量下二者相同——
  凡是"连续被加项"，$>$ 与 $>=$ 不用区分；只有整数变量才需要。]
]

== 3.8 矩母函数 MGF

=== 3.8.1 定义与存在性

#term("矩母函数", "moment generating function, MGF")：

#fx[$M_X (t) = E[e^(t X)] = cases(sum_x e^(t x) p_X (x) & "discrete", integral_(-oo)^oo e^(t x) f_X (x) dif x & "continuous")$]

要求 $M_X (t)$ 在某个包含 0 的开区间 $(-a, a)$ 上有限，否则称 MGF 不存在（例如柯西分布）。
$t = 0$ 时永远有 $M_X (0) = E[1] = 1$，这是最快的验算。

#tip[名字的来历：把 $e^(t X)$ 展开成 $sum_k frac(t^k X^k, k!)$ 再取期望，$M_X (t) = sum_k frac(t^k E[X^k], k!)$——
$t^k$ 的系数就是第 $k$ 阶矩除以 $k!$。所以 MGF 是"把全部矩打包成一个函数"的容器。]

=== 3.8.2 求矩：$M_X^((k))(0) = E[X^k]$

在积分号下求导（$M$ 在 0 附近存在就允许）：

#fx[$M_X'(t) = frac(d, d t) E[e^(t X)] = E[X e^(t X)] arrow.r.double.long M_X'(0) = E[X], quad M_X''(0) = E[X^2]$]

一般地 $M_X^((k))(0) = E[X^k]$。*用法*：题目给了 $M_X$，求 $E[X]$ 就求一次导代 $t = 0$，求 $op("Var")$ 就求两次导：
$op("Var")(X) = M''(0) - (M'(0))^2$。若 $M$ 是 $e^([...])$ 形式，先取对数再求导更省事（见 3.8.6）。

=== 3.8.3 唯一性、和的 MGF、线性变换

*（1）唯一性。* 若两个随机变量在 0 的某个邻域内 MGF 相同，则它们同分布。*这是"由 MGF 认分布"的全部依据*：
算出 $M$，认出它是某分布的 MGF，就断言分布。

*（2）独立的和 = MGF 相乘。* 若 $X, Y$ 独立，

#fx[$M_(X + Y)(t) = E[e^(t(X + Y))] = E[e^(t X) e^(t Y)] = E[e^(t X)] E[e^(t Y)] = M_X (t) M_Y (t)$]

第二步用到独立性（$e^(t X)$ 与 $e^(t Y)$ 独立）。推广：独立变量之和的 MGF 是各自 MGF 之积。

*（3）线性变换。* $M_(a + b X)(t) = E[e^(t(a + b X))] = e^(a t) E[e^((b t) X)] = e^(a t) M_X (b t)$。

*（4）一个立等可取的推论。* 设 $X_i$ iid $N(mu, sigma^2)$，则 $M_(S_n)(t) = (e^(mu t + sigma^2 t^2\/2))^n = e^(n mu t + n sigma^2 t^2 \/ 2)$，
这正是 $N(n mu, n sigma^2)$ 的 MGF——*正态的和仍是正态*，一行证完。

=== 3.8.4 常见分布的 MGF 表

#set text(size: 9pt)

#table(columns: (auto, 1.05fr, 1.5fr, auto),
  [分布], [参数], [$M_X (t)$], [适用 $t$],
  [Bernoulli], [$p$], [$1 - p + p e^t$], [全部],
  [Binomial], [$n, p$], [$(1 - p + p e^t)^n$], [全部],
  [Geometric / FS], [$p$], [$frac(p e^t, 1 - (1 - p) e^t)$], [$t < -ln(1 - p)$],
  [Neg. Binomial], [$r, p$], [$(frac(p e^t, 1 - (1 - p) e^t))^r$], [同上],
  [Poisson], [$lambda$], [$e^(lambda (e^t - 1))$], [全部],
  [Uniform], [$a, b$], [$frac(e^(b t) - e^(a t), t (b - a))$], [$t != 0$],
  [Exponential], [$lambda$], [$frac(lambda, lambda - t)$], [$t < lambda$],
  [Normal], [$mu, sigma^2$], [$e^(mu t + sigma^2 t^2 \/ 2)$], [全部],
  [Gamma], [$n, lambda$], [$(frac(lambda, lambda - t))^n$], [$t < lambda$],
)

#set text(size: 10.2pt)

*三个必须会推的（考试可能要求"derive the MGF"）*：

+ *Binomial*：$X = sum_(i=1)^n B_i$，$B_i$ 独立 Bernoulli，$M_(B_i) = (1 - p) + p e^t$，相乘得 $(1 - p + p e^t)^n$；
+ *Exponential*：$integral_0^oo e^(t x) lambda e^(-lambda x) dif x = lambda integral_0^oo e^(-(lambda - t) x) dif x = frac(lambda, lambda - t)$（要求 $t < lambda$ 才收敛）；
+ *Uniform*：$integral_a^b frac(e^(t x), b - a) dif x = frac(e^(b t) - e^(a t), t (b - a))$，$t = 0$ 时用洛必达得 1。

=== 3.8.5 随机和：$S = X_1 + dots + X_N$

设 $N$ 是非负整数随机变量，$X_1, X_2, dots$ iid 且*与 $N$ 独立*，$S = sum_(i=1)^N X_i$（$N = 0$ 时 $S = 0$）。则

#fx[$M_S (t) = E[e^(t S)] = E[E[e^(t S) | N]] = E[(M_X (t))^N] = G_N (M_X (t))$]

最后一步用了 PGF 的定义 $G_N (s) = E[s^N]$（第 2 章）。*这是"随机和的 MGF = 计数变量的 PGF 复合单个变量的 MGF"*，
一句话记忆。特例：$N tilde.op "Pois"(lambda)$ 时 $G_N (s) = e^(lambda (s - 1))$，于是

#fx[$M_S (t) = e^(lambda (M_X (t) - 1)) quad "(compound Poisson)"$]

求矩也可以走这条路：$E[S] = M_S'(0) = E[N] E[X]$，$op("Var")(S) = E[N] op("Var")(X) + op("Var")(N) (E[X])^2$（第 5 章会正式推）。

#ex("作业 9 P5：随机和的 MGF 与矩")[
  #hwtag(9) 设 $B tilde.op "Bin"(2, p)$，$U_1, U_2, U_3$ iid $tilde.op "Unif"(0,1)$ 且与 $B$ 独立。令 $N = 1 + B$，$S = sum_(i=1)^N U_i$。
  (a) 求 $M_S (t)$（包括 $t = 0$）；(b) 用 $M_S$ 在 0 处的导数求 $E[S]$ 与 $op("Var")(S)$。
  #cn[读题：$N$ 只取 1、2、3，所以 $M_S = sum_(n=1)^3 Pr(N = n) (M_U (t))^n$，不需要无穷级数。
  $M_U (t) = (e^t - 1)\/t$，在 $t = 0$ 处是 $0\/0$，要用极限 $M_U (0) = 1$、$M_U'(0) = E[U] = 1\/2$。]
  #eng[
    (a) $M_U (t) = integral_0^1 e^(t u) dif u = (e^t - 1)\/t$ for $t != 0$, and $M_U (0) = 1$. Since $N = 1 + B$,
    $Pr(N = 1) = (1 - p)^2$, $Pr(N = 2) = 2p(1 - p)$, $Pr(N = 3) = p^2$. By the random-sum formula,
    $M_S (t) = (1 - p)^2 g(t) + 2p(1 - p) g(t)^2 + p^2 g(t)^3$, where $g(t) = (e^t - 1)\/t$ and $M_S (0) = 1$.
    (b) Write $g(t) = 1 + t\/2 + t^2\/6 + O(t^3)$, so $g(0) = 1$ and $g'(0) = 1\/2$. Differentiating,
    $M_S'(0) = g'(0)[(1 - p)^2 + 4p(1 - p) + 3p^2] = frac(1, 2)(1 + 2p) = frac(1, 2) + p$.
    Similarly $M_S''(0) = frac(1, 3)(1 - p)^2 + frac(7, 6) dot 2p(1 - p) + frac(5, 2) p^2 = frac(2 + 10p + 3p^2, 6)$,
    hence $op("Var")(S) = M_S''(0) - (M_S'(0))^2 = frac(1 + 8p - 6p^2, 12)$.
  ]
  #cn[验算：用随机和公式 $E[S] = E[N] E[U] = (1 + 2p)\/2 = 1\/2 + p$，与 (b) 一致；
  $op("Var")(S) = (1 + 2p)(1\/12) + 2p(1 - p)(1\/4) = (1 + 8p - 6p^2)\/12$，也一致。*两条路都走一遍，等于自带检查*。
  另外 $p = 0$ 时 $S = U_1$，$E[S] = 1/2$、$op("Var") = 1/12$，公式退化为均匀分布，正确。]
]

=== 3.8.6 例题：由 MGF 认分布

#ex("MGF 定分布（三种常见形状）")[
  下列 $M(t)$ 分别是哪个分布？并求 $E[X]$ 与 $op("Var")(X)$。
  (a) $M(t) = (frac(1, 2) + frac(1, 2) e^t)^4$；(b) $M(t) = e^(3 t + 2 t^2)$；(c) $M(t) = frac(2, 2 - t)$。
  #cn[读题：把 $M$ 往 3.8.4 的表上"对形状"。(a) 是 $(q + p e^t)^n$ 形状；(b) 是 $e^(mu t + sigma^2 t^2\/2)$ 形状，注意
  $sigma^2\/2 = 2$ 所以 $sigma^2 = 4$；(c) 是 $frac(lambda, lambda - t)$ 形状，$lambda = 2$。]
  #eng[
    (a) This is the MGF of $"Bin"(n, p)$ with $n = 4$, $p = 1\/2$. Hence $E[X] = n p = 2$ and $op("Var")(X) = n p (1 - p) = 1$.
    (b) This is the MGF of $N(mu, sigma^2)$ with $mu = 3$ and $sigma^2\/2 = 2$, i.e. $sigma^2 = 4$. Hence $E[X] = 3$, $op("Var")(X) = 4$.
    (c) This is the MGF of $"Expo"(lambda)$ with $lambda = 2$. Hence $E[X] = 1\/2$ and $op("Var")(X) = 1\/4$.
  ]
  #cn[(b) 是最容易错的一题：看到 $e^(3t + 2t^2)$ 就写 $N(3, 2)$ 是错的，$2$ 是 $sigma^2\/2$，真正的方差是 4。
  记法：*$t^2$ 前面的系数 $= sigma^2\/2$*。验算技巧：$M'(0)$ 应等于均值，$M''(0) - (M'(0))^2$ 应等于方差，
  对 (b) 算一下 $M'(0) = 3$、$M''(0) = 9 + 4 = 13$，方差 $13 - 9 = 4$，自洽。]
]

=== 3.8.7 例题：用 MGF 证明"和的分布"

#ex("MGF 三连：Poisson、Gamma、Binomial")[
  用 MGF 证明并写出参数：
  (a) $X tilde.op "Pois"(lambda_1)$、$Y tilde.op "Pois"(lambda_2)$ 独立 $arrow.r.double.long X + Y tilde.op "Pois"(lambda_1 + lambda_2)$；
  (b) $X_1, dots, X_n$ iid $"Expo"(lambda)$ $arrow.r.double.long sum_i X_i tilde.op "Gamma"(n, lambda)$；
  (c) $X tilde.op "Bin"(n, p)$、$Y tilde.op "Bin"(m, p)$ 独立 $arrow.r.double.long X + Y tilde.op "Bin"(n + m, p)$。
  #cn[读题：三题都是同一套动作——写出各自的 $M$、相乘、认出结果是什么分布的 $M$。要背的三个母函数：
  $e^(lambda (e^t - 1))$、$(frac(lambda, lambda - t))^n$、$(q + p e^t)^n$。]
  #eng[
    (a) $M_(X + Y)(t) = e^(lambda_1 (e^t - 1)) dot e^(lambda_2 (e^t - 1)) = e^((lambda_1 + lambda_2)(e^t - 1))$, the MGF of $"Pois"(lambda_1 + lambda_2)$.
    (b) $M_(sum X_i)(t) = (frac(lambda, lambda - t))^n$, the MGF of $"Gamma"(n, lambda)$.
    (c) $M_(X + Y)(t) = (q + p e^t)^n dot (q + p e^t)^m = (q + p e^t)^(n + m)$, the MGF of $"Bin"(n + m, p)$.
  ]
  #cn[唯一性定理是这三题的许可证：*算出 $M$ 等于某分布的母函数，就能直接说"因此服从该分布"*，不需要再算 PDF。
  这也解释了为什么 MGF 被叫作"分布的指纹"。]
]

*用 MGF 求二项的均值与方差（比逐个求和快得多）*：$M(t) = (q + p e^t)^n$，则
$M'(t) = n p e^t (q + p e^t)^(n - 1)$，$M'(0) = n p$；
$M''(t) = n p e^t (q + p e^t)^(n - 1) + n (n - 1) p^2 e^(2 t) (q + p e^t)^(n - 2)$，$M''(0) = n p + n (n - 1) p^2$。
于是 $op("Var")(X) = n p + n (n - 1) p^2 - n^2 p^2 = n p (1 - p)$。
*"求导 → 代 $t = 0$ → $E[X^2] - (E[X])^2$"这套三步，是 MGF 求矩的标准流程。*

#phrase[Since the MGF of $X + Y$ is the product of the MGFs of $X$ and $Y$ and matches the MGF of ..., the uniqueness theorem implies that $X + Y$ has that distribution.][MGF 题的收尾句：把"相乘 + 认形状 + 唯一性"一次说全。]

=== 3.8.8 特征函数：一句话

#term("特征函数", "characteristic function")：$phi_X (t) = E[e^(i t X)]$，$i = sqrt(-1)$。它*对任何分布都存在*（因为 $|e^(i t X)| = 1$），
且 $phi_X^((k))(0) = i^k E[X^k]$、独立和的特征函数也相乘、也唯一决定分布。MGF 可能不存在（重尾），特征函数永远存在，
所以理论证明里用它；计算题里 MGF 更好用（没有复数）。考试只需知道这三个平行结论。

== 3.9 一维变量替换与 $U = F(X)$

=== 3.9.1 单调变换：公式与推导

设 $Y = g(X)$，$g$ 严格单调、可微，反函数 $x = g^(-1)(y)$，则

#fx[$f_Y (y) = f_X (g^(-1)(y)) dot |frac(d, d y) g^(-1)(y)|$]

*推导（从 CDF 出发，$g$ 递增时）*：$F_Y (y) = Pr(g(X) <= y) = Pr(X <= g^(-1)(y)) = F_X (g^(-1)(y))$，
两边对 $y$ 求导，链式法则给出 $f_Y (y) = f_X (g^(-1)(y)) dot frac(d, d y) g^(-1)(y)$。$g$ 递减时不等式反向、多一个负号，
取绝对值统一。*考场上如果记不住公式，就现场写 CDF*——这也是唯一不会错的方法。

#ex([$Y = -ln X$：从均匀造出指数])[
  设 $X tilde.op "Unif"(0, 1)$，$Y = -ln X$。求 $f_Y$ 并指出分布。
  #cn[读题：$g(x) = -ln x$ 在 $(0,1)$ 上严格递减，$g^(-1)(y) = e^(-y)$。递减函数要取绝对值，否则会得到负密度。]
  #eng[
    For $y > 0$, $F_Y (y) = Pr(-ln X <= y) = Pr(X >= e^(-y)) = 1 - e^(-y)$, and $F_Y (y) = 0$ for $y <= 0$.
    Differentiating, $f_Y (y) = e^(-y)$ for $y > 0$, so $Y tilde.op "Expo"(1)$.
  ]
  #cn[这条结果就是"逆变换法"的最简例子：均匀变量过一个 $F^(-1)$ 就变成想要的分布。
  顺带记住对偶结论：若 $X tilde.op "Expo"(lambda)$，则 $e^(-lambda X) tilde.op "Unif"(0,1)$（作业 9 P3 的关键一步）。]
]

=== 3.9.2 非单调变换：$Y = X^2$ 要"两个根相加"

$g$ 不单调时，一个 $y$ 可能对应多个 $x$，*每个根都要算，然后相加*。以 $X tilde.op "N"(0,1)$、$Y = X^2$ 为例，用 CDF 法最稳：

#fx[$F_Y (y) = Pr(X^2 <= y) = Pr(-sqrt(y) <= X <= sqrt(y)) = Phi(sqrt(y)) - Phi(-sqrt(y)) = 2 Phi(sqrt(y)) - 1, quad y > 0$]

求导（链式法则，$frac(d, d y) sqrt(y) = frac(1, 2 sqrt(y))$）：

#fx[$f_Y (y) = 2 phi(sqrt(y)) dot frac(1, 2 sqrt(y)) = frac(1, sqrt(2 pi y)) e^(-y\/2), quad y > 0$]

这是自由度 1 的卡方分布 $chi^2_1$。*注意 $y <= 0$ 时 $f_Y = 0$*，因为平方非负——支撑一定要写对。

=== 3.9.3 $U = F(X)$ 与逆变换法

#term("均匀分布的普适性", "universality of the uniform")：设 $F$ 连续且严格递增，

+ 若 $U tilde.op "Unif"(0, 1)$，则 $X = F^(-1)(U)$ 的 CDF 恰好是 $F$；
+ 若 $X$ 的 CDF 是 $F$，则 $F(X) tilde.op "Unif"(0, 1)$。

*第二条的证明（三行）*：对 $u in (0, 1)$，

#fx[$Pr(F(X) <= u) = Pr(X <= F^(-1)(u)) = F(F^(-1)(u)) = u$]

而 $[0,1]$ 上 CDF 等于 $u$ 的分布只有 $"Unif"(0,1)$。*第一条*同理：$Pr(F^(-1)(U) <= x) = Pr(U <= F(x)) = F(x)$。

*怎么用（逆变换采样，作业 9 P2）*：题目给 $F$，求 $F^(-1)$ 的分段表达式——就是逐段解 $u = F(x)$ 把 $x$ 表示成 $u$ 的函数。
$F$ 有几段，$F^(-1)$ 就有几段，*分界点用 $F$ 的取值算*（例如 $F(1) = 1/2$ 对应 $u = 1/2$）。

#ex("作业 9 P2：分段 CDF 的逆变换")[
  #hwtag(9) 设 $F(x) = 0$（$x <= 0$）、$x^2\/2$（$0 < x <= 1$）、$1 - (2 - x)^2\/2$（$1 < x < 2$）、$1$（$x >= 2$）。
  (a) 设 $U tilde.op "Unif"(0,1)$，用逆变换法把 $X = F^(-1)(U)$ 写成 $U$ 的函数；
  (b) 求 $Pr(1\/2 < X < 3\/2)$，并用生存函数求 $E[X]$。
  #cn[读题：先算分界值 $F(1) = 1/2$，所以 $u <= 1/2$ 用第一段、$u > 1/2$ 用第二段。
  (b) 的 $E[X]$ 用 $integral_0^oo S$，因为 $S$ 在两段上都是简单多项式。]
  #eng[
    (a) For $0 < x <= 1$, set $u = x^2\/2$, giving $x = sqrt(2u)$; this covers $0 < u <= 1\/2$. For $1 < x < 2$,
    $u = 1 - (2 - x)^2\/2$, so $(2 - x)^2 = 2(1 - u)$ and $x = 2 - sqrt(2(1 - u))$; this covers $1\/2 < u < 1$. Hence
    $X = F^(-1)(U) = cases(sqrt(2U) & 0 < U <= 1\/2, 2 - sqrt(2(1 - U)) & 1\/2 < U < 1)$.
    (b) $Pr(1\/2 < X < 3\/2) = F(3\/2) - F(1\/2) = (1 - 1\/8) - 1\/8 = 3\/4$.
    Since $S(x) = 1 - F(x)$,
    $E[X] = integral_0^2 S(x) dif x = integral_0^1 (1 - x^2\/2) dif x + integral_1^2 frac((2 - x)^2, 2) dif x$.
    The first integral is $[x - x^3\/6]_0^1 = 5\/6$; in the second, substitute $v = 2 - x$ to get $integral_0^1 v^2\/2 dif v = 1\/6$.
    Hence $E[X] = 5\/6 + 1\/6 = 1$.
  ]
  #cn[两处易错：① 第二段的平方根前是减号（$x$ 在 $(1,2)$ 上，$2 - x$ 为正，开方取正根）；
  ② $E[X]$ 不必用 $integral x f(x)$，用 $integral S$ 少一次分部积分。*分段函数的积分，先画数轴标出分界点再动笔*。]
]

=== 3.9.4 例题：非单调变换与线性变换

#ex([$Y = X^2$（$X$ 均匀）与 $W = 2X + 3$])[
  设 $X tilde.op "Unif"(-1, 1)$。(a) 求 $Y = X^2$ 的 PDF；(b) 设 $W = 2X + 3$，求 $f_W$。
  #cn[读题：(a) 非单调，一个 $y$ 对应两个 $x = plus.minus sqrt(y)$，用 CDF 法最稳；
  (b) 单调线性，直接套公式 $f_W (w) = f_X((w - 3)\/2) dot 1\/2$。]
  #eng[
    (a) For $0 < y < 1$, $F_Y (y) = Pr(-sqrt(y) <= X <= sqrt(y)) = frac(2 sqrt(y), 2) = sqrt(y)$, so $f_Y (y) = frac(1, 2 sqrt(y))$ for $0 < y < 1$ (and $0$ elsewhere).
    (b) $W$ takes values in $(1, 5)$; with $x = (w - 3)\/2$, $f_W (w) = f_X(frac(w - 3, 2)) dot frac(1, 2) = frac(1, 4)$ for $1 < w < 5$, i.e. $W tilde.op "Unif"(1, 5)$.
  ]
  #cn[(a) 的答案 $frac(1, 2 sqrt(y))$ 在 $y -> 0^+$ 时趋于无穷，但 $integral_0^1 frac(1, 2 sqrt(y)) dif y = [sqrt(y)]_0^1 = 1$——
  *密度可以无界，只要可积*，别看到无穷就以为算错。(b) 说明"均匀的线性变换仍均匀"，与"正态的线性变换仍正态"是同一类封闭性。]
]

== 3.10 2023 期末真题精讲（Q6、Q7）

=== 3.10.1 Q6：指数分布的最小值与条件期望

#ex("2023 期末 Q6（10 分）：三个独立指数变量")[
  设 $X_1 tilde.op "Expo"(lambda_1)$、$X_2 tilde.op "Expo"(lambda_2)$、$X_3 tilde.op "Expo"(lambda_3)$ 相互独立。
  (a) (5 分) 用 $lambda_1, lambda_2, lambda_3$ 表示 $E[X_1 + X_2 + X_3 | X_1 > 1, X_2 > 2, X_3 > 3]$；
  (b) (5 分) 求 $P(X_1 = min(X_1, X_2, X_3))$。
  #cn[读题：(a) 的条件是三个*独立*的"已经等了多久"，无记忆性让每个条件期望变成"门槛 + 剩余等待"，
  而剩余等待与门槛无关、仍是 $1\/lambda_i$。线性性把三项拆开即可，*不需要*求条件联合分布。
  (b) 直接用 3.5.3 的竞赛公式，或积分一遍。]
  #eng[
    (a) By the memoryless property, for $a > 0$,
    $E[X_i | X_i > a] = a + E[X_i - a | X_i - a > 0] = a + frac(1, lambda_i)$.
    Since the three variables are independent, conditioning on the three events does not change the conditional distribution of each
    remaining variable, and by linearity of conditional expectation,
    $E[X_1 + X_2 + X_3 | X_1 > 1, X_2 > 2, X_3 > 3] = (1 + frac(1, lambda_1)) + (2 + frac(1, lambda_2)) + (3 + frac(1, lambda_3)) = 6 + frac(1, lambda_1) + frac(1, lambda_2) + frac(1, lambda_3)$.
    (b) Conditioning on the value of $X_1$,
    $P(X_1 = min) = integral_0^oo f_(X_1)(t) P(X_2 > t) P(X_3 > t) dif t = integral_0^oo lambda_1 e^(-lambda_1 t) e^(-lambda_2 t) e^(-lambda_3 t) dif t$
    $= lambda_1 integral_0^oo e^(-(lambda_1 + lambda_2 + lambda_3) t) dif t = frac(lambda_1, lambda_1 + lambda_2 + lambda_3)$.
  ]
  #cn[(a) 的答案里那个 $6 = 1 + 2 + 3$ 是"已经等过的时间"，三项 $1\/lambda_i$ 是"还要再等的时间"，物理意义一目了然。
  (b) 若三个 $lambda$ 相等，答案退化为 $1/3$，与对称性一致——*写完用特例验算*。
  另一个快速写法：$min$ 的分布是 $"Expo"(lambda_1 + lambda_2 + lambda_3)$，且"赢家是谁"按 $lambda_i$ 分配，故概率为 $lambda_1 \/ sum lambda$。]
]

=== 3.10.2 Q7：$E[X | X + Y]$ 与 $E[X^2 | X + Y]$

#ex("2023 期末 Q7（10 分）：两个 iid 指数变量的条件期望")[
  设 $X tilde.op "Expo"(lambda)$、$Y tilde.op "Expo"(lambda)$ 且独立。(a) 求 $E[X | X + Y]$；(b) 求 $E[X^2 | X + Y]$。
  #cn[读题：这题的主战场是第 5 章，但它的入口是本章的两个积分：$X + Y$ 的密度（卷积）与条件密度。
  最快的做法是"对称性"：$X$ 与 $Y$ 在给定 $X + Y = s$ 后完全对称，所以条件期望只能是 $s\/2$。
  (b) 需要条件分布的具体形状（均匀），用条件密度算。]
  #eng[
    (a) Given $X + Y = s$, the variables $X$ and $Y$ play symmetric roles, so $E[X | X + Y = s] = E[Y | X + Y = s]$.
    Since $E[X + Y | X + Y = s] = s$, we get $2 E[X | X + Y = s] = s$, hence $E[X | X + Y] = (X + Y)\/2$.
    (b) For $0 < x < s$, the conditional density is
    $f_(X | X + Y)(x | s) = frac(f_X (x) f_Y (s - x), f_(X + Y)(s)) = frac(lambda e^(-lambda x) lambda e^(-lambda (s - x)), lambda^2 s e^(-lambda s)) = frac(1, s)$,
    where $f_(X + Y)(s) = lambda^2 s e^(-lambda s)$ is the $"Gamma"(2, lambda)$ density. Thus $X | (X + Y = s) tilde.op "Unif"(0, s)$, and
    $E[X^2 | X + Y = s] = integral_0^s x^2 dot frac(1, s) dif x = frac(s^2, 3)$, i.e. $E[X^2 | X + Y] = frac((X + Y)^2, 3)$.
  ]
  #cn[(a) 只用了"对称 + 条件期望取已知"，一行拿 5 分，考场上优先写这个。
  (b) 的关键是认出 $f_(X+Y)(s) = lambda^2 s e^(-lambda s)$：两个 iid 指数的和是 $"Gamma"(2, lambda)$（第 4 章卷积），
  若记不住就现场积 $integral_0^s lambda e^(-lambda x) lambda e^(-lambda (s - x)) dif x = lambda^2 e^(-lambda s) integral_0^s dif x = lambda^2 s e^(-lambda s)$——
  *被积函数里 $x$ 全消掉了，所以积分就是乘 $s$*，这是指数卷积最好算的地方。]
]

== 3.11 作业 9 原题精讲

=== 3.11.1 P1：$f = c x (2 - x)$ 的常数、CDF、条件概率与绝对值的期望

#ex("作业 9 P1（15 分）：三角形密度")[
  #hwtag(9) 设连续随机变量 $X$ 的 PDF 为 $f_X (x) = c x (2 - x)$（$0 < x < 2$），其余为 0，$c > 0$。
  (a) 求 $c$ 与 $F_X (x)$；(b) 求 $P(X >= 3/2 | X >= 1)$ 与 $E[|X - 1|]$。
  #cn[读题：(a) 展开 $x(2-x) = 2x - x^2$ 逐项积；(b) 条件概率用 $P(A|B) = frac(1 - F(a), 1 - F(b))$（注意都是"大于"），
  绝对值的期望按 $x = 1$ 拆两段。这个密度关于 $x = 1$ 对称，第二段可以"抄"第一段。]
  #eng[
    (a) Normalizing,
    $integral_0^2 c x (2 - x) dif x = c integral_0^2 (2x - x^2) dif x = c [x^2 - x^3\/3]_0^2 = c(4 - 8\/3) = frac(4c, 3) = 1$,
    so $c = 3\/4$. For $0 <= x <= 2$,
    $F_X (x) = integral_0^x frac(3, 4) t (2 - t) dif t = frac(3, 4)(x^2 - x^3\/3) = frac(x^2 (3 - x), 4)$;
    $F_X (x) = 0$ for $x < 0$ and $F_X (x) = 1$ for $x >= 2$.
    (b) $P(X >= 1) = 1 - F_X (1) = 1 - 1\/2 = 1\/2$ and $P(X >= 3\/2) = 1 - F_X (3\/2) = 1 - 27\/32 = 5\/32$, so
    $P(X >= 3\/2 | X >= 1) = frac(5\/32, 1\/2) = frac(5, 16)$.
    For the expectation, split at $x = 1$:
    $E[|X - 1|] = integral_0^1 (1 - x) frac(3, 4) x (2 - x) dif x + integral_1^2 (x - 1) frac(3, 4) x (2 - x) dif x$.
    In the first integral, $(1 - x) x (2 - x) = 2x - 3x^2 + x^3$, so its value is $frac(3, 4)[x^2 - x^3 + x^4\/4]_0^1 = frac(3, 4) dot frac(1, 4) = frac(3, 16)$.
    The density is symmetric about $x = 1$, so the second integral equals the first, giving $E[|X - 1|] = 3\/16 + 3\/16 = 3\/8$.
  ]
  #cn[两个高频错误：① 条件概率写成 $frac(F(3/2), F(1))$——分子分母都要用 $1 - F$，因为条件是"$>=$"；
  ② $E[|X - 1|]$ 直接算 $E[X] - 1 = 0$——绝对值不能拆，必须先分段。*"$E[|X - a|]$ 一律在 $a$ 处断开*。]
]

=== 3.11.2 P3：$A = \{U < e^(-lambda X)\}$ 的条件分布

#ex("作业 9 P3（15 分）：指数与均匀的混合事件")[
  #hwtag(9) 设 $X tilde.op "Expo"(lambda)$、$U tilde.op "Unif"(0,1)$ 且独立。令 $A = \{U < e^(-lambda X)\}$。
  求 $P(X <= t | A)$（对一切实数 $t$），并指出 $X | A$ 的分布。
  #cn[读题：$A$ 里同时有 $X$ 和 $U$，用全概率公式对 $X$ 条件化：给定 $X = x$，$P(U < e^(-lambda x)) = e^(-lambda x)$。
  于是 $P(A)$ 是一个指数积分，$P(X <= t, A)$ 是同一个积分截到 $t$。]
  #eng[
    For $x >= 0$, $f_X (x) = lambda e^(-lambda x)$ and, conditionally on $X = x$, $P(U < e^(-lambda x)) = e^(-lambda x)$ because $e^(-lambda x) in (0, 1]$. Hence
    $P(A) = integral_0^oo e^(-lambda x) lambda e^(-lambda x) dif x = lambda integral_0^oo e^(-2 lambda x) dif x = frac(lambda, 2 lambda) = frac(1, 2)$.
    Similarly, for $t >= 0$,
    $P(X <= t, A) = integral_0^t e^(-lambda x) lambda e^(-lambda x) dif x = lambda integral_0^t e^(-2 lambda x) dif x = frac(1 - e^(-2 lambda t), 2)$.
    Therefore $P(X <= t | A) = frac(1 - e^(-2 lambda t), 2) \/ frac(1, 2) = 1 - e^(-2 lambda t)$ for $t >= 0$, and $0$ for $t < 0$.
    This is the CDF of $"Expo"(2 lambda)$, so $X | A tilde.op "Expo"(2 lambda)$.
  ]
  #cn[为什么是 $2 lambda$？因为 $A = \{U < e^(-lambda X)\}$ 等价于 $\{-ln U \/ lambda > X\}$，而 $-ln U tilde.op "Expo"(1)$，
  故 $A = \{X < E'\}$，其中 $E' tilde.op "Expo"(lambda)$ 独立。给定 $A$，$X$ 是两者中较小的那个，由 3.5.3，
  $min(X, E') tilde.op "Expo"(2 lambda)$。*这个"两个计时器赛跑"的解释比积分更好记*，也解释了因子 2 从哪来。]
]

=== 3.11.3 P6：hazard 反求期望

见 3.5.4 的完整解答（$r(t) = 2t\/(1 + t^2) arrow.r.double.long S(t) = 1\/(1 + t^2) arrow.r.double.long E[X] = pi\/2$）。
这里补一句答题格式：题目要求"prove"，所以必须写出 $r = -S'\/S$ 的推导、积分常数由 $S(0) = 1$ 确定、最后用 $integral_0^oo S$ 收尾，
三步缺一不可；只写答案 $pi\/2$ 不给分。

== 3.12 本章易错点

#warn[*PDF 不是概率。*$f(x)$ 可以大于 1，$Pr(X = x) = 0$。只有积分 $integral_A f$ 才是概率。]
#warn[*分段 CDF 必须写全四段*（$x <= a$、中间、$x >= b$），并且代端点验算接缝：$F(a^-) = F(a^+)$、$F(b) = 1$。]
#warn[*期望的积分区间是支撑*，不是 $(-oo, oo)$ 硬积。$f = 0$ 的地方直接扔掉，能省一半计算量。]
#warn[*$op("Var")(X) = E[X^2] - (E[X])^2$，别写成 $E[X^2] - E[X]$*；指数分布 $E[X^2] = 2\/lambda^2$、方差 $1\/lambda^2$，两个数不要混。]
#warn[*正态标准化的分母是 $sigma$ 不是 $sigma^2$。*题目给 $"N"(60, 100)$ 时 $sigma = 10$；$t^2$ 系数是 $sigma^2\/2$ 不是 $sigma^2$。]
#warn[*CLT 里样本均值的方差是 $sigma^2 \/ n$*；求 $n$ 时最后一步向上取整，别写小数。]
#warn[*无记忆性只对指数（连续）与几何（离散）成立*；正态、均匀都没有。看到"已经等了 3 小时"的条件，先确认分布是不是指数。]
#warn[*变量替换时$|dif g^(-1)\/dif y|$ 的绝对值不能丢*；非单调变换（如 $Y = X^2$）要把每个根的概率相加，且写清 $y$ 的支撑。]

== 3.13 本章自测清单

#chk[能不看书写出连续型的定义（CDF 可微）、$f = F'$、$F = integral f$，并解释为什么 $Pr(X = a) = 0$。]
#chk[能对 $f = c x (2 - x)$ 求出 $c = 3/4$ 并写出四段 CDF，代端点验算。]
#chk[能用分部积分算出 $"Expo"(lambda)$ 的 $E[X]$ 与 $E[X^2]$，符号不错。]
#chk[能默写尾概率公式并解释"交换积分次序"那一步。]
#chk[能完整证明指数分布的无记忆性（三步），并说出唯一性定理。]
#chk[能推出 $min(X_1, dots, X_n) tilde.op "Expo"(sum lambda_i)$ 与 $P(X_i = min) = lambda_i \/ sum lambda_j$。]
#chk[能从 $r(t) = 2t\/(1 + t^2)$ 解出 $S(t) = 1\/(1 + t^2)$ 并算出 $E[X] = pi\/2$。]
#chk[能把 $"N"(60, 100)$ 的区间概率化成 $Phi$ 并查表，也能反解分位数。]
#chk[能写出 CLT 的三种形式，并用它解出"最小 $n$"（如 $n >= 80$）。]
#chk[能由 $M(t) = e^(3t + 2t^2)$ 认出 $N(3, 4)$，并说出为什么方差是 4 不是 2。]
#chk[能写出随机和公式 $M_S = G_N (M_X)$，并用它算 $"Bin"(2,p)$ + 均匀的 $E[S]$、$op("Var")(S)$。]
#chk[能用 $U = F(X)$ 求分段 CDF 的逆变换，并说明为什么 $F(X) tilde.op "Unif"(0,1)$。]

== 3.14 考场英文句式模板

解答用英文写时，下面六句覆盖本章全部题型——*抄句式、只换数字*。

#phrase[Let $X$ denote ... with PDF $f_X (x) = ...$ for ... and $0$ otherwise.][开场定义变量与密度，一定要写清支撑区间。]
#phrase[Since $integral_(-oo)^oo f_X (x) dif x = 1$, we obtain $c = ...$.][用归一化求常数。]
#phrase[By the memoryless property, $Pr(X > s + t | X > s) = Pr(X > t)$.][无记忆性一句话。]
#phrase[Since $L = min(X_1, dots, X_n) tilde.op "Expo"(sum_i lambda_i)$, ...][最小值分布的结论句。]
#phrase[Standardizing, $Z = (X - mu)\/sigma tilde.op "N"(0, 1)$, so $Pr(X <= x) = Phi((x - mu)\/sigma)$.][正态查表。]
#phrase[By the CLT, $(sum_i X_i - n mu)\/(sigma sqrt(n)) arrow.r.double.long "N"(0, 1)$, hence ...][CLT 的收尾句。]

*本章英文术语表（背这一列就够应付英文题）*

#table(columns: (auto, 1.9fr, 1.4fr), inset: (x: 5pt, y: 1.4pt),
  [中文], [English], [一句话解释],
  [连续型随机变量], [continuous random variable], [CDF 连续且（除有限点）可微],
  [概率密度函数], [probability density function (PDF)], [$f = F'$，积分为概率，本身可以大于 1],
  [支撑], [support], [$f(x) > 0$ 的那些 $x$],
  [生存函数], [survival function], [$S(x) = 1 - F(x) = Pr(X > x)$],
  [尾概率公式], [tail formula], [$E[X] = integral_0^oo S(x) dif x$],
  [均匀分布], [uniform distribution], [区间上密度为常数 $1\/(b-a)$],
  [指数分布], [exponential distribution], [等待时间，$S = e^(-lambda x)$],
  [无记忆性], [memoryless property], [$Pr(X > s+t | X > s) = Pr(X > t)$],
  [失效率], [hazard / failure rate], [$r(t) = f(t)\/S(t) = -(ln S)'$],
  [正态分布], [normal distribution], [钟形，$mu$ 定位置、$sigma$ 定胖瘦],
  [标准化], [standardization], [$Z = (X - mu)\/sigma$],
  [中心极限定理], [central limit theorem (CLT)], [iid 和的标准化趋于 $N(0,1)$],
  [连续性修正], [continuity correction], [离散变量取 $k plus.minus 0.5$ 再查表],
  [矩母函数], [moment generating function (MGF)], [$M(t) = E[e^(t X)]$，$M^((k))(0) = E[X^k]$],
  [特征函数], [characteristic function], [$phi(t) = E[e^(i t X)]$，永远存在],
  [逆变换法], [inverse transform], [$X = F^(-1)(U)$，$U tilde.op "Unif"(0,1)$],
)

#v(-0.2em)
#text(size: 8.5pt, fill: gray)[来源：Lecture L5（Continuous Random Variables，p1–p101）、Homework 9（P1–P6）、2023 期末真题 Q6 / Q7 / Q8。]
