#import "template.typ": *

= 第 10 章 模拟期末卷 B（100 分，180 分钟）

#block(width: 100%, fill: bg-blue, radius: 4pt, inset: 12pt, stroke: 0.8pt + rgb("#BBD4EA"))[
  *本章一句话*：这是一张按 2023 卷的比例、难度和问法仿写的卷子。*先掐表 180 分钟做完，再看第 10.2 节的详解*。
  分数分布与真卷一致：概念 1 题、联合分布 3 题、条件期望 2 题、推断 1 题、不等式 1 题、马尔可夫链 1 题。
]

#v(0.3em)
#tip[
  *时间分配建议*：Q1–Q3 用 45 分钟，Q4–Q6 用 55 分钟，Q7–Q9 用 60 分钟，留 20 分钟检查。
  卡住超过 8 分钟的题先跳过——期末卷的后半段往往是"会做但算不完"，不是"不会"。
]

== 10.1 试卷

#block(fill: bg-warm, radius: 3pt, inset: 10pt, stroke: 0.6pt + rgb("#E8C9A0"))[
  *Problem 1 (8 points).* Answer briefly.
  #linebreak()
  (a) Give an example of two random variables that are uncorrelated but not independent, and explain why.
  #linebreak()
  (b) A 95% confidence interval for $p$ is reported as $[0.41, 0.49]$. Explain carefully what "95%" refers to,
  and state one thing that this interval does *not* mean.
]

#block(fill: bg-warm, radius: 3pt, inset: 10pt, stroke: 0.6pt + rgb("#E8C9A0"))[
  *Problem 2 (10 points).* Let $(X,Y)$ have joint PDF $f(x,y) = c(x+y)$ for $0 < y < x < 1$, and $0$ otherwise.
  #linebreak()
  (a) Find $c$. #h(1em) (b) Find $Pr(X+Y < 1)$. #h(1em) (c) Find the marginal PDF $f_X (x)$.
]

#block(fill: bg-warm, radius: 3pt, inset: 10pt, stroke: 0.6pt + rgb("#E8C9A0"))[
  *Problem 3 (12 points).* Items arrive according to a Poisson process with rate $lambda$. Each item is
  independently of type 1, 2, 3 with probabilities $p_1, p_2, p_3$ ($p_1 + p_2 + p_3 = 1$). Let $N_i$ be the number
  of type-$i$ items.
  #linebreak()
  (a) Find the joint PMF of $(N_1, N_2)$. #h(0.6em)
  (b) Are $N_1$ and $N_2$ independent? Find $"Cov"(N_1, N_2)$.
  #linebreak()
  (c) Find $Pr(N_1 = 1 | N_1 + N_2 = 3)$.
]

#block(fill: bg-warm, radius: 3pt, inset: 10pt, stroke: 0.6pt + rgb("#E8C9A0"))[
  *Problem 4 (15 points).* Let $(X,Y)$ be bivariate normal with $E[X] = E[Y] = 0$, $"Var"(X) = "Var"(Y) = 1$,
  and $"Corr"(X,Y) = rho$, where $|rho| < 1$.
  #linebreak()
  (a) Find $Pr(X > Y)$. #h(0.6em) (b) Find $E[X | Y = 1]$ and $"Var"(X | Y = 1)$.
  #linebreak()
  (c) Show that $X+Y$ and $X-Y$ are independent.
]

#block(fill: bg-warm, radius: 3pt, inset: 10pt, stroke: 0.6pt + rgb("#E8C9A0"))[
  *Problem 5 (12 points).* Let $X, Y$ be iid $"Unif"(0,1)$ and $S = X + Y$.
  #linebreak()
  (a) Find $E[X | S = s]$. #h(0.6em) (b) Find the conditional PDF $f_(X|S)(x|s)$ for $0 < s < 2$ (both cases).
]

#block(fill: bg-warm, radius: 3pt, inset: 10pt, stroke: 0.6pt + rgb("#E8C9A0"))[
  *Problem 6 (10 points).* Let $X, Y$ be iid $"Expo"(lambda)$.
  #linebreak()
  (a) Find $Pr(X < 2Y)$. #h(0.6em) (b) Find $E[max(X,Y)]$. #h(0.6em) (c) Find $Pr(X = min{X,Y})$.
]

#block(fill: bg-warm, radius: 3pt, inset: 10pt, stroke: 0.6pt + rgb("#E8C9A0"))[
  *Problem 7 (10 points).* Let $X_1, dots, X_n$ be iid $"Unif"(0, theta)$, $theta > 0$.
  #linebreak()
  (a) Find the MLE of $theta$. #h(0.6em) (b) Is it unbiased? Justify.
  #linebreak()
  (c) Now let $X tilde "Bern"(p)$ with prior $p tilde "Beta"(a,b)$. Find the posterior, the posterior mean, and the MAP.
]

#block(fill: bg-warm, radius: 3pt, inset: 10pt, stroke: 0.6pt + rgb("#E8C9A0"))[
  *Problem 8 (10 points).* To estimate $p = Pr("heads")$ of a biased coin, we toss it $n$ times.
  #linebreak()
  (a) Using Chebyshev's inequality, how large must $n$ be so that $Pr(|hat(p) - p| < 0.02) >= 0.95$?
  #linebreak()
  (b) Answer the same question using Hoeffding's inequality, and compare.
]

#block(fill: bg-warm, radius: 3pt, inset: 10pt, stroke: 0.6pt + rgb("#E8C9A0"))[
  *Problem 9 (13 points).* A Markov chain on states ${1,2,3}$ has transition matrix
  $ P = mat(0.6, 0.4, 0; 0.3, 0.5, 0.2; 0, 0.4, 0.6). $
  #linebreak()
  (a) Find the stationary distribution $pi$. #h(0.6em) (b) Find the expected return time to state 1.
  #linebreak()
  (c) Starting from state 3, find the expected number of steps to reach state 1.
]

== 10.2 详解与评分点

=== 10.2.1 Problem 1

#eng[
  (a) Let $X tilde N(0,1)$ and $Y = X^2$. Then $"Cov"(X,Y) = E[X^3] - E[X]E[X^2] = 0$, so they are uncorrelated,
  but they are not independent: knowing $|X|$ tells us $Y$, and $Pr(Y <= 1 | X = 2) = 0 != Pr(Y <= 1)$.

  (b) "95%" refers to the *procedure*: if we repeated the experiment many times, about 95% of the intervals
  constructed this way would contain the true $p$. It does *not* mean that $Pr(0.41 <= p <= 0.49) = 0.95$;
  in the frequentist framework $p$ is a fixed constant, so it is either in the interval or not.
]

#cn[评分点：(a) 例子 2 分、算协方差 2 分、"不独立"的论证 1 分；(b) 覆盖率的解释 2 分、否定句 1 分。]

=== 10.2.2 Problem 2

#eng[
  (a) $1 = c integral_0^1 integral_0^x (x+y) dif y dif x = c integral_0^1 (x^2 + x^2/2) dif x = c dot 3/2 dot 1/3 = c/2$, so $c = 2$.

  (b) Split the region at $x = 1/2$. For $x <= 1/2$ the constraint $y < 1-x$ is automatic ($x < 1-x$), and for
  $x > 1/2$ we need $y < 1-x$:
  $ Pr(X+Y<1) = integral_0^(1/2) integral_0^x 2(x+y) dif y dif x + integral_(1/2)^1 integral_0^(1-x) 2(x+y) dif y dif x. $
  The first term is $integral_0^(1/2) 3x^2 dif x = 1/8$. The second is
  $integral_(1/2)^1 (1-x^2) dif x = 2/3 - 11/24 = 5/24$. Hence $Pr(X+Y<1) = 1/8 + 5/24 = 1/3$.

  (c) For $0 < x < 1$: $f_X (x) = integral_0^x 2(x+y) dif y = 2x^2 + x^2 = 3x^2$, and $f_X (x) = 0$ otherwise.
]

#cn[评分点：(a) 3 分；(b) 正确拆区间 4 分、两个积分各 1.5 分；(c) 3 分。*最常见错误*：把 (b) 的积分上限一律写成 $x$。]

=== 10.2.3 Problem 3

#eng[
  (a) Condition on the total number $N = n$, then sum over $n$:
  $ p(i,j) = sum_(n>=i+j) e^(-lambda) lambda^n/n! dot (n!)/(i! j! (n-i-j)!) p_1^i p_2^j p_3^(n-i-j)
            = e^(-lambda(p_1+p_2)) ((lambda p_1)^i)/(i!) ((lambda p_2)^j)/(j!) $.
  So $N_1$ and $N_2$ are independent $"Pois"(lambda p_1)$ and $"Pois"(lambda p_2)$.

  (b) Since the joint PMF factorizes, they are independent, hence $"Cov"(N_1,N_2) = 0$.

  (c) Given $N_1 + N_2 = 3$, the types are iid with conditional probability $q = p_1/(p_1+p_2)$ of being type 1, so
  $ Pr(N_1 = 1 | N_1+N_2=3) = binom(3,1) q (1-q)^2 = 3 (p_1/(p_1+p_2)) (p_2/(p_1+p_2))^2. $
]

#cn[评分点：(a) 双重求和 6 分；(b) 2 分；(c) 认出条件二项 4 分。]

=== 10.2.4 Problem 4

#eng[
  (a) $X - Y$ is normal with mean 0 and variance $1 + 1 - 2 rho = 2(1-rho)$, so
  $Pr(X > Y) = Pr((X-Y) > 0) = 1/2$ (a symmetric distribution about 0).

  (b) $E[X|Y=1] = mu_X + rho sigma_X/sigma_Y (1 - mu_Y) = rho$, and $"Var"(X|Y=1) = 1 - rho^2$.

  (c) Both are linear combinations of the jointly normal $(X,Y)$, so $(X+Y, X-Y)$ is jointly normal. Moreover
  $ "Cov"(X+Y, X-Y) = "Var"(X) - "Cov"(X,Y) + "Cov"(Y,X) - "Var"(Y) = 1 - rho + rho - 1 = 0. $
  For jointly normal variables, zero covariance implies independence, so $X+Y$ and $X-Y$ are independent.
]

#cn[评分点：(a) 4 分（写出 $X-Y$ 的分布）；(b) 5 分；(c) 6 分（"联合正态 + 协方差为 0"两句缺一不可）。]

=== 10.2.5 Problem 5

#eng[
  (a) By symmetry, $E[X|S=s] = E[Y|S=s]$, and $E[X+Y|S=s] = s$, so $E[X|S=s] = s/2$.

  (b) For $0 < s < 2$, the joint density is 1 on the unit square and $f_S (s) = s$ for $0 < s <= 1$,
  $f_S (s) = 2 - s$ for $1 < s < 2$. Hence
  $ f_(X|S)(x|s) = cases(1/s & "if" 0 < x < s " and " 0 < s <= 1,
                             1/(2-s) & "if" s-1 < x < 1 " and " 1 < s < 2) $.
  That is, given $S = s$, $X$ is uniform on the overlap of $(0,1)$ with $(s-1, s)$.
]

#cn[评分点：(a) 4 分；(b) 两个分支各 3 分、$f_S$ 写对各 1 分。*易错*：$s > 1$ 时把区间写成 $(0, s)$，超出 $(0,1)$ 的部分密度为 0。]

=== 10.2.6 Problem 6

#eng[
  (a) Condition on $Y$: $Pr(X < 2Y | Y = y) = 1 - e^(-2 lambda y)$, so
  $ Pr(X<2Y) = integral_0^infinity lambda e^(-lambda y)(1 - e^(-2 lambda y)) dif y = 1 - 1/3 = 2/3. $

  (b) $E[max(X,Y)] = E[X] + E[Y] - E[min(X,Y)] = 1/lambda + 1/lambda - 1/(2 lambda) = 3/(2 lambda)$,
  since $min(X,Y) tilde "Expo"(2 lambda)$.

  (c) By symmetry $Pr(X = min{X,Y}) = 1/2$ (ties have probability 0).
]

#cn[评分点：(a) 4 分；(b) 4 分；(c) 2 分。]

=== 10.2.7 Problem 7

#eng[
  (a) The likelihood is $theta^(-n)$ if all $x_i <= theta$, and 0 otherwise. It is decreasing in $theta$ on
  $theta >= max_i x_i$, so the MLE is $hat(theta) = max_i X_i = X_((n))$.

  (b) $Pr(X_((n)) <= t) = (t/theta)^n$ for $0 <= t <= theta$, so
  $E[X_((n))] = integral_0^theta Pr(X_((n)) > t) dif t = integral_0^theta (1 - (t/theta)^n) dif t = theta dot n/(n+1) != theta$.
  Hence it is *biased*; $(n+1)/n X_((n))$ is unbiased.

  (c) With prior $"Beta"(a,b)$ and one observation $x in {0,1}$,
  $ p(p|x) prop p^(a+x-1) (1-p)^(b+1-x-1), $ so $p | x tilde "Beta"(a+x, b+1-x)$.
  The posterior mean is $(a+x)/(a+b+1)$. The MAP is the mode of $"Beta"(a+x, b+1-x)$:
  $(a+x-1)/(a+b-1)$ if $a+x > 1$ and $b+1-x > 1$; otherwise it is at the boundary (0 or 1).
]

#cn[评分点：(a) 3 分（必须指出"似然在 $theta >= max x_i$ 上递减"）；(b) 3 分；(c) 4 分（后验 2 分、均值 1 分、MAP 1 分）。]

=== 10.2.8 Problem 8

#eng[
  (a) $"Var"(hat(p)) = p(1-p)/n <= 1/(4n)$. By Chebyshev, $Pr(|hat(p)-p| >= 0.02) <= (1/(4n))/(0.02)^2 = 1/(0.0016 n)$.
  Requiring this to be at most $0.05$ gives $n >= 1/(0.0016 dot 0.05) = 12500$.

  (b) By Hoeffding, $Pr(|hat(p)-p| >= 0.02) <= 2 e^(-2 n (0.02)^2) = 2 e^(-0.0008 n)$. Setting this equal to $0.05$,
  $ n >= ln(40)\/(0.0008) approx 3.689\/0.0008 approx 4611.3, quad "so" n = 4612 . $
  Hoeffding needs about 2.7 times fewer samples than Chebyshev, because it exploits the boundedness (and hence the
  exponential tail) of the Bernoulli variables rather than only the variance.
]

#cn[评分点：(a) 5 分（$1/(4n)$ 的界 2 分、解出 $n$ 3 分）；(b) 5 分（系数 2 与解 $n$ 各 2 分、比较 1 分）。]

=== 10.2.9 Problem 9

#eng[
  (a) Solve $pi = pi P$ with $sum pi_i = 1$:
  $ pi_1 = 0.6 pi_1 + 0.3 pi_2, quad pi_2 = 0.4 pi_1 + 0.5 pi_2 + 0.4 pi_3, quad pi_3 = 0.2 pi_2 + 0.6 pi_3. $
  The first equation gives $pi_2 = 4/3 pi_1$; the third gives $pi_3 = pi_2/2 = 2/3 pi_1$. Normalizing,
  $pi = (1/3, 4/9, 2/9)$.

  (b) For an irreducible positive-recurrent chain, the expected return time to state $i$ is $1/pi_i$, so
  $1/pi_1 = 3$ steps.

  (c) Let $h_i$ be the expected time to reach state 1 from $i$, with $h_1 = 0$. First-step analysis:
  $ h_2 = 1 + 0.3 h_1 + 0.5 h_2 + 0.2 h_3, quad h_3 = 1 + 0.4 h_2 + 0.6 h_3. $
  From the second, $0.4 h_3 = 1 + 0.4 h_2$, so $h_3 = 2.5 + h_2$. Substituting into the first,
  $0.5 h_2 = 1 + 0.2(2.5 + h_2) = 1.5 + 0.2 h_2$, hence $h_2 = 5$ and $h_3 = 7.5$.
]

#cn[评分点：(a) 6 分；(b) 3 分；(c) 4 分（列对方程 2 分、解出 2 分）。*易错*：$h_i$ 的方程右边别忘写"+1"。]

#text(size: 8.5pt, fill: gray)[来源：仿 2023 Spring 期末卷结构自编；对应章节见每题标题旁标注]
