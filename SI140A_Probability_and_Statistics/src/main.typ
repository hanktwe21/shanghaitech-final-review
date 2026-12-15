// ==========================================================
//  SI140A 概率论与数理统计 · 期末复习资料（主文件）
//  编译：typst compile --root .. main.typ ../概率论与数理统计_期末复习资料.pdf
// ==========================================================
#import "template.typ": *
#show: style

#align(center)[
  #v(1.6cm)
  #text(size: 10.5pt, fill: gray)[ShanghaiTech University · SI 140A Probability and Statistics for EECS]
  #v(0.5cm)
  #text(size: 26pt, weight: "bold", fill: accent-d)[概率论与数理统计]
  #v(0.35cm)
  #text(size: 25pt, weight: "bold", fill: accent)[期 末 复 习 资 料]
  #v(0.6cm)
  #block(width: 78%, fill: bg-blue, radius: 3pt, inset: 12pt)[
    #align(center)[
      #text(size: 11pt)[连续型 · 联合分布 · 条件期望 · 统计推断 · 马尔可夫链]
      #linebreak()
      #text(size: 9.5pt, fill: gray)[中文讲透思路，英文写出考场答案]
    ]
  ]
  #v(0.9cm)
  #line(length: 55%, stroke: 1.2pt + accent)
  #v(0.9cm)
]

#align(center)[
  #block(width: 84%, fill: bg-warm, radius: 4pt, inset: 16pt, stroke: 0.8pt + rgb("#E8C9A0"))[
    #set text(size: 9.6pt)
    #grid(columns: (5.6em, 1fr), column-gutter: 9pt, row-gutter: 7pt,
      [*考试语言*], [全英文试卷；解答也必须用英文写（本资料用中文讲"为什么"，用绿色框给英文标准答案）],
      [*考试形式*], [纸质闭卷，180 分钟，9 道题，总分 100；卷末附 Bayes / LOTP 公式表（以 2023 期末卷为准）],
      [*考查范围*], [全学期 10 个主题：计数、条件概率、随机变量、期望、连续型、联合分布、蒙特卡洛、条件期望、统计推断、马尔可夫链],
      [*命题规律*], [约 70% 来自作业原题及变形；本资料每节都标注"对应哪次作业 / 哪道真题"],
      [*本册用法*], [第 1 章看全局 → 第 2–8 章按薄弱程度选读 → 第 9 章限时做 2023 真题 → 第 10 章模拟卷 → 公式纸带进考场],
    )
  ]
]

#v(1.3cm)
#align(center)[
  #text(size: 9pt, fill: gray)[
    编写依据：Lecture L1–L8、Homework 1–12、2023 Spring 期末真题、Blitzstein & Hwang《Introduction to Probability》\ 
    整理日期：2026 年 12 月（12 月 15 日按作业 11、12 更新）
  ]
]

#pagebreak()
#outline(title: [目　录], depth: 2, indent: 1.2em)

// ---------- 正文 ----------
#include "ch0.typ"
#include "ch1.typ"
#include "ch2.typ"
#include "ch3.typ"
#include "ch4.typ"
#include "ch5.typ"
#include "ch6.typ"
#include "ch7.typ"
#include "ch8.typ"
#include "ch9.typ"
#include "ch10.typ"
#include "appendix_video.typ"
