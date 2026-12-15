#import "template.typ": *

= 第 1 章 期末情报、知识地图与数学工具箱

#block(width: 100%, fill: bg-blue, radius: 4pt, inset: 12pt, stroke: 0.8pt + rgb("#BBD4EA"))[
  *本章一句话*：先把"考什么、每题值多少分、我该在哪一章花时间"钉死，再补三样初中就该会、
  但大学考试天天用的计算工具（Γ 函数、指数型积分、二重积分定限）。这一章不教你新概率，
  只教你*怎么分配注意力*。
]

#v(0.4em)
#text(size: 9.6pt)[#tag[必考] 整章都要看　#tag[常考] 九道题的分值分布　#tag[了解] 1.5 节的数学工具箱]

== 1.1 这场考试长什么样

根据 2023 Spring 期末卷（本册第 9 章逐题精解）与老师三次期中卷的一贯风格，期末卷的形状是高度稳定的：

#table(
  columns: (auto, 1fr),
  stroke: 0.5pt + rgb("#D5DEE7"),
  inset: 6pt,
  table.header([*项目*], [*情况*]),
  [时间], [180 分钟（比期中多 80 分钟，说明题量大、计算量大）],
  [题量], [9 道大题，总分 100；单题 5–20 分],
  [语言], [全英文。题干英文，你的解答也用英文写（第 11 章给了句型模板）],
  [形式], [纸质闭卷。卷末附一页 *Bayes 公式 / 全概率公式* 的图表，别指望它给分布表],
  [计算器], [按学校规定；即使能带，也只用来算 $e^(-3)$、$Phi(1.96)$ 这类数],
)

#warn[
  *公式表只给两样东西*：Bayes 和 LOTP。也就是说，*常见分布的 PDF/PMF、均值、方差、MGF 全都要背*。
  这是本课程和别的统计课最大的不同——老师认为"查表"这件事应该发生在你脑子里。
]

== 1.2 九道题分别会从哪来

把 2023 卷拆开，再对照大纲的 10 个主题，期末卷的骨架几乎可以提前写出来：

#table(
  columns: (auto, 1.5fr, auto, 1fr),
  stroke: 0.5pt + rgb("#D5DEE7"),
  inset: 5.5pt,
  table.header([*题号*], [*考什么*], [*对应章*], [*2023 卷同款*]),
  [Q1], [概念简答：贝叶斯 vs 频率派、共轭先验], [第 7 章], [Q1（5 分）],
  [Q2], [二维连续：联合 PDF 求常数、条件概率], [第 4 章], [Q2（10 分）],
  [Q3], [二维离散：边缘、独立、条件期望、条件方差], [第 4、5 章], [Q3（15 分）],
  [Q4], [二元正态：构造、相关系数、条件分布], [第 4、5 章], [Q4（20 分）],
  [Q5], [贝叶斯后验 + MAP + MMSE], [第 5、7 章], [Q5（10 分）],
  [Q6], [指数分布：无记忆、最小值、条件期望], [第 3、5 章], [Q6（10 分）],
  [Q7], [条件期望：$E[X|X+Y]$ 型], [第 5 章], [Q7（10 分）],
  [Q8], [置信区间（Hoeffding / CLT）], [第 7 章], [Q8（10 分）],
  [Q9], [不等式与尾界], [第 6 章], [Q9（10 分）],
)

#tip[
  2026 秋新讲了两块内容，老师很可能在期末加题、或者把上面的某题替换掉：
  *统计推断*（MLE、后验、置信区间——第 7 章）与 *马尔可夫链*（转移矩阵、平稳分布——第 8 章）。
  马尔可夫链在 2023 卷里没有，但大纲里明确列了，*不能赌它不考*。
]

#tip[
  *2026 年 12 月更新*：新增作业 11、12。它们全部落在第 4–6 章（联合/卷积条件 PMF、条件期望与首步分析、不等式与蒙特卡洛），
  没有新的统计推断或马尔可夫链作业；这两块仍按大纲预测，分别是第 7、8 章。第 4–6 章已按新作业补充例题与公式（见各章作业精讲）。
]

== 1.3 三条主线：整门课的骨架

这门课看起来有 10 个主题，其实只有三条主线。把每条主线走通，题目就都能归位：

#grid(columns: (1fr, 1fr, 1fr), column-gutter: 10pt,
  block(fill: bg-warm, radius: 3pt, inset: 8pt, stroke: 0.6pt + rgb("#E8C9A0"))[
    *主线 A：一个变量*
    #linebreak()
    PMF/PDF → CDF → 期望/方差 → 常见分布 → 变换。
    #linebreak()
    #text(size: 9pt, fill: gray)[关键词：积分、配方、标准化、MGF]
  ],
  block(fill: bg-blue, radius: 3pt, inset: 8pt, stroke: 0.6pt + rgb("#BBD4EA"))[
    *主线 B：两个变量*
    #linebreak()
    联合 → 边缘 → 条件 → 独立 → 协方差 → 变换/卷积。
    #linebreak()
    #text(size: 9pt, fill: gray)[关键词：二重积分、定限、雅可比、配方]
  ],
  block(fill: bg-green, radius: 3pt, inset: 8pt, stroke: 0.6pt + rgb("#B9DCC7"))[
    *主线 C：信息与推断*
    #linebreak()
    条件期望 → 不等式 → 大数定律 → 统计推断 → 马尔可夫链。
    #linebreak()
    #text(size: 9pt, fill: gray)[关键词：Adam/Eve 律、界、似然、$pi = pi P$]
  ],
)

*依赖关系*：A 不会，B 一定崩（B 的每个积分都是一维积分的升级版）；B 不会，C 里"条件期望"就无从谈起；
但 C 里的"不等式/大数定律"可以独立速成，性价比最高。所以如果时间只够走一条路：
*A（第 2–3 章）→ B（第 4 章）→ C 的条件期望（第 5 章）→ 不等式（第 6 章）→ 统计/马尔可夫（第 7、8 章）*。

== 1.4 及格线：只背这 12 条

如果你现在只想"稳过"，下面 12 条是整门课的地基。每条都能在对应章找到完整推导，这里先列出来让你知道*优先级*。

#grid(columns: (1fr, 1fr), column-gutter: 14pt, row-gutter: 6pt,
  [1. $E[g(X)] = integral g(x) f(x) dif x$（LOTUS，连续版）], [7. $E[E[X|Y]] = E[X]$（Adam 律）],
  [2. $F_X (x) = integral_(-infinity)^x f(t) dif t$，且 $f = F'$], [8. $"Var"(X) = E["Var"(X|Y)] + "Var"(E[X|Y])$（Eve 律）],
  [3. $"Var"(X) = E[X^2] - (E[X])^2$], [9. $E[g(Y)X|Y] = g(Y) E[X|Y]$（取已知）],
  [4. 指数分布无记忆：$Pr(X > s+t | X > s) = Pr(X > t)$], [10. Markov / Chebyshev / Hoeffding 三个界],
  [5. 正态标准化：$Z = (X-mu)\/sigma tilde N(0,1)$], [11. MLE：先写似然，再取 log，再求导],
  [6. 联合独立 $<=>$ $f_(X,Y) (x,y) = f_X (x) f_Y (y)$], [12. 平稳分布：解 $pi = pi P$，$sum pi_i = 1$],
)

== 1.5 数学工具箱（考试真正卡住你的地方）

概率题不会做，八成不是概率不会，是下面这些积分/求和算不动。这一节请当成"考前翻一眼"的清单。

=== 1.5.1 Γ 函数：所有"$x^(alpha-1) e^(-x)$"型积分的总开关

#fx[$Gamma (alpha) = integral_0^infinity x^(alpha-1) e^(-x) dif x, quad alpha > 0$]

三条性质走天下：

- $Gamma (n) = (n-1)!$（$n$ 为正整数）：所以 $integral_0^infinity x^n e^(-x) dif x = n!$。
- $Gamma (1\/2) = sqrt(pi)$：遇到 $integral_0^infinity x^(-1\/2) e^(-x) dif x$ 不要慌，就是 $sqrt(pi)$。
- 递推：$Gamma (alpha+1) = alpha Gamma (alpha)$。

#kw[考试用法]：Gamma 分布 $"Gamma"(alpha, lambda)$ 的密度是 $f(x) = lambda^alpha x^(alpha-1) e^(-lambda x) \/ Gamma (alpha)$，
它的归一化积分就是上面这条。看到 $"Gamma"$ 分布的题，先写出 $E[X] = alpha\/lambda$、$"Var"(X) = alpha\/lambda^2$，再动笔。

=== 1.5.2 指数型积分：指数分布题的 90% 计算量

对整数 $k >= 0$、$lambda > 0$：

#fx[$integral_0^infinity x^k e^(-lambda x) dif x = (k!) / (lambda^(k+1)), quad "特别地" integral_0^infinity x e^(-lambda x) dif x = 1/lambda^2, quad integral_0^infinity x^2 e^(-lambda x) dif x = 2/lambda^3$]

*推导套路*（分部积分，考场上写这一行就够）：

$integral_0^infinity x e^(-lambda x) dif x = [-x e^(-lambda x)\/lambda]_0^infinity + (1\/lambda) integral_0^infinity e^(-lambda x) dif x = 0 + 1\/lambda^2$。

#tip[口诀]"每分部一次，分母多一个 $lambda$，分子多乘一个 $k$"。所以 $integral x^3 e^(-lambda x) = 6\/lambda^4$，不用真算。

=== 1.5.3 高斯积分：正态分布的一切都从它来

#fx[$integral_(-infinity)^infinity e^(-x^2\/2) dif x = sqrt(2 pi), quad integral_(-infinity)^infinity x^2 e^(-x^2\/2) dif x = sqrt(2 pi)$]

第二个式子就是 $E[Z^2] = 1$（标准正态二阶矩）。更一般地，$integral_(-infinity)^infinity e^(-(x-mu)^2 \/ (2 sigma^2)) dif x = sigma sqrt(2 pi)$。

*配方*是正态题的第一动作：$x^2 - 2 b x = (x-b)^2 - b^2$。凡是积分里出现 $"exp"(-"二次式")$，先配方，
把二次式写成 $-((x-b)^2)\/(2c) + "常数"$，再用高斯积分。

=== 1.5.4 二重积分：先画图，再定限

联合分布题的失分点几乎全在"上下限写错"。固定动作：

+ *画区域*（用 $x$ 轴、$y$ 轴，标出边界线，例如 $y = x$、$y = 1-x$）；
+ *选切法*：竖切（先 $y$ 后 $x$）或横切（先 $x$ 后 $y$），选"切下去只有一种表达式"的那个方向；
+ *写限*：例如区域 $0 < y < x < 1$，竖切为 $integral_0^1 dif x integral_0^x dif y$，横切为 $integral_0^1 dif y integral_y^1 dif x$；
+ *代密度、算*。区域是三角形时，先算面积/常数，再算概率，能省一半时间。

#warn[换序不是随便换]：$integral_0^1 dif x integral_0^x dif y$ 与 $integral_0^1 dif y integral_0^1 dif x$ 差了一个"区域"。
换序的唯一依据是*画出同一个区域*，不是把两个积分号调个头。

=== 1.5.5 求和与级数：离散分布题的加速器

#fx[$sum_(k=0)^infinity r^k = 1/(1-r) (|r|<1), quad sum_(k=1)^infinity k r^(k-1) = 1/(1-r)^2, quad sum_(k=1)^infinity k r^k = r/(1-r)^2$]

配合"求导技巧"：$sum k r^k = r dot dif/(dif r) sum r^k = r\/(1-r)^2$。几何分布、负二项、Poisson 的期望方差都是这么来的。

二项式定理：$(a+b)^n = sum_(k=0)^n binom(n,k) a^k b^(n-k)$。二项分布归一化 $sum binom(n,k) p^k (1-p)^(n-k) = 1$ 就是令 $a=p, b=1-p$。

Beta 积分（贝叶斯共轭会用到）：$integral_0^1 x^(a-1) (1-x)^(b-1) dif x = (Gamma (a) Gamma (b)) / (Gamma (a+b))$。

=== 1.5.6 标准正态表怎么用

$Phi (z) = Pr(Z <= z)$，只背三个数：$Phi (1) = 0.841$、$Phi (1.96) = 0.975$、$Phi (2) = 0.977$。
对称性：$Phi (-z) = 1 - Phi (z)$；$Pr(|Z| <= z) = 2 Phi (z) - 1$。
考试若不给表，答案写成 $Phi (...)$ 的形式即可，不要硬算成小数。

== 1.6 怎么用这本册子

#table(
  columns: (auto, 1fr),
  stroke: 0.5pt + rgb("#D5DEE7"),
  inset: 6pt,
  table.header([*你的情况*], [*直接看*]),
  [完全没底，只剩两三天], [第 1 章 → 第 5 章（条件期望）→ 第 9 章真题 → 第 11 章公式卡],
  [积分算不动], [第 1.5 节 → 第 3 章（连续型）→ 第 4 章前两节（二重积分）],
  [分布记不住], [第 2 章分布大表 → 第 3 章分布表 → 第 11 章总表，三张表对着背],
  [联合/卷积/雅可比发怵], [第 4 章 4.4–4.6 节，配合 2023 Q2/Q3/Q4],
  [条件期望听不懂], [第 5 章 5.1–5.4 节，先只学"取已知/丢独立/线性"三条],
  [统计推断没上过课], [第 7 章，只抓 MLE、共轭后验、置信区间三样],
  [马尔可夫链没上过课], [第 8 章，只抓转移矩阵、平稳分布、吸收时间三样],
)


== 1.7 十个主题，一人一句话

#table(
  columns: (auto, 1.5fr, 1.3fr, auto),
  stroke: 0.5pt + rgb("#D5DEE7"),
  inset: 5pt,
  table.header([*主题*], [*一句话核心*], [*最常见的问法*], [*章*]),
  [计数], [数得清，就不要积], [有多少种？概率是多少？], [2],
  [条件概率], [信息会改变分母], [Bayes、两步实验、条件独立], [2],
  [随机变量], [PMF 装分布，CDF 装累积], [求常数、求 $P(X<=x)$], [2],
  [期望方差], [线性性不需要独立], [指示变量、随机和], [2、5],
  [连续型], [一切化成积分，指数与正态必考], [求 $c$、条件概率、CLT 求 $n$], [3],
  [联合分布], [先画区域，再定限], [边缘、独立、协方差、卷积], [4],
  [条件期望], [给定信息后，重新算平均], [$E[X|X+Y]$、MMSE、模式匹配], [5],
  [不等式], [没有分布、只有矩，就上界], [求样本量、尾概率], [6],
  [统计推断], [从数据反推参数], [MLE、后验、置信区间], [7],
  [马尔可夫链], [下一步只看现在], [平稳分布、吸收时间], [8],
)

== 1.8 考场上最后五条纪律

+ *先写“Let $X$ be ...”*。定义变量白送分，不定义直接扣分。
+ *公式先写条件*。“By LOTP, conditioning on $Y$” 比只写一个积分号更能拿过程分。
+ *数值答案带范围*。概率不在 $[0,1]$、方差为负，立刻回头检查。
+ *一题不超过 20 分钟*。期末卷 9 题 180 分钟，卡住就是亏。
+ *留 10 分钟验算*：归一化、对称性、极限情形（$n -> infinity$、$lambda -> 0$）三招最有效。

#tip[
  *配套视频*：每一章该看 B 站哪一段，整理在“视频挂点表”里（宋浩为主，标注“看到第几讲”）。
  先看视频再读讲义，比直接读讲义快一倍。
]

== 1.9 符号与约定（公式读不懂时回来查这张表）

整套资料只用下面这些符号，和课件、Bluestein 教材（*Blitzstein & Hwang*）一致。看到不认识的符号，先回这张表。

#table(columns: (1.5fr, 2.6fr), inset: (x: 5pt, y: 3.5pt),
  stroke: 0.4pt,
  [*符号*], [*含义*],
  [$Pr(A)$], [事件 $A$ 的概率；$A^c$ 是补集，$A inter B$、$A union B$ 是交与并],
  [$I_A$ 或 $I(A)$], [指示变量：$A$ 发生取 1、不发生取 0，所以 $E[I_A] = Pr(A)$],
  [$Omega$], [样本空间（所有可能结果的集合）],
  [$X tilde F$ 或 $X tilde "Bin"(n,p)$], ["$X$ 服从分布 $F$"；波浪号读作"服从"，不是"近似等于"（近似用 $approx$）],
  [$p_X (x)$ / $f_X (x)$], [离散型的 PMF / 连续型的 PDF；大写 $X$ 是随机变量，小写 $x$ 是具体取值],
  [$F_X (x)$], [CDF，$F_X (x) = Pr(X <= x)$；任何随机变量都有 CDF],
  [$S(x)$], [生存函数 $S(x) = Pr(X > x) = 1 - F(x)$；非负随机变量用 $E[X] = integral_0^infinity S(x) dif x$ 最省力],
  [$E[X]$, $op("Var")(X)$], [期望、方差；std 记作 $sigma$，$sigma = sqrt(op("Var")(X))$],
  [$"Cov"(X,Y)$, $"Corr"(X,Y)$], [协方差、相关系数；后者无量纲，落在 $[-1,1]$],
  [$"iid"$], [独立同分布（independent and identically distributed），期末卷每道题几乎都会出现],
  [$X perp Y$], [$X$ 与 $Y$ 独立（本资料用 $f_(X,Y) = f_X f_Y$ 或 $Pr(X inter Y) = Pr X Pr Y$ 写）],
  [$M_X (t)$, $G_X (s)$], [矩母函数 $E[e^(t X)]$、概率母函数 $E[s^X]$；只对离散型用 $G$],
  [$Phi$, $phi$], [标准正态的 CDF 与 PDF；$Phi(z)$ 查表得，$phi(z)$ 只在密度题里写],
  [$hat(theta)$], [参数 $theta$ 的估计量（statistic），"hat"读作"估计".],

)

#text(size: 8.5pt, fill: gray)[来源：Lecture L0（课程大纲 p24）、2023 Spring 期末真题、Homework 1–12]
