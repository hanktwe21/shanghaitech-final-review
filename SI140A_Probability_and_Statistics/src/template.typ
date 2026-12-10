// ==========================================================
//  SI140A 概率论与数理统计 · 期末复习资料 统一样式模板
//  用法：main.typ 中 #import "template.typ": * 然后 #show: style
//  各章文件开头也 #import "template.typ": * 以使用宏
// ==========================================================
#let accent = rgb("#1F6FB2")
#let accent-d = rgb("#14476F")
#let accent-r = rgb("#C0392B")
#let accent-g = rgb("#1E7B4D")
#let bg-blue = rgb("#EDF4FB")
#let bg-warm = rgb("#FFF7EC")
#let bg-red = rgb("#FDEFEC")
#let bg-green = rgb("#EDF8F1")
#let gray = rgb("#666666")

#let style(body) = {
  set heading(numbering: none)
  set page(
    paper: "a4",
    margin: (x: 1.85cm, y: 1.85cm),
    header: context {
      let p = counter(page).get().first()
      if p > 1 {
        set text(size: 8.5pt, fill: rgb("#8C8C8C"))
        grid(columns: (1fr, auto), align: (left, right),
          [SI140A 概率论与数理统计 · 期末复习资料],
          [第 #p 页])
      }
    },
    footer: none,
  )
  set text(
    font: ("Helvetica Neue", "Hiragino Sans GB", "Heiti SC", "Arial Unicode MS"),
    size: 10.2pt,
    lang: "zh",
    region: "cn",
    fill: rgb("#1B1B1B"),
  )
  set par(justify: true, leading: 0.76em, spacing: 1.0em)
  set list(indent: 1.1em, marker: [•], spacing: 0.55em)
  set enum(indent: 1.1em, spacing: 0.55em)
  set table(inset: (x: 5pt, y: 4pt), stroke: 0.5pt + rgb("#C7D0D9"))
  show heading.where(level: 1): it => {
    pagebreak(weak: true)
    block(width: 100%, above: 0pt, below: 14pt, fill: accent, inset: (x: 12pt, y: 9pt), radius: 3pt)[
      #set text(fill: white, size: 17pt, weight: "bold")
      #it.body
    ]
  }
  show heading.where(level: 2): it => block(above: 15pt, below: 7pt)[
    #set text(fill: accent-d, size: 13pt, weight: "bold")
    #block(stroke: (left: 3.5pt + accent), inset: (left: 8pt, y: 1pt))[#it.body]
  ]
  show heading.where(level: 3): it => block(above: 10pt, below: 4pt)[
    #set text(fill: accent-d, size: 11pt, weight: "bold")
    #it.body
  ]
  body
}

// ===== 常用宏 =====
#let kw(body) = text(fill: accent-d, weight: "bold")[#body]
#let fx(body) = align(center, block(
  width: 100%, fill: bg-blue, inset: (x: 8pt, y: 7pt),
  radius: 2.5pt, above: 7pt, below: 7pt,
  align(center, body)))
#let tip(body) = block(
  width: 100%, fill: bg-green, stroke: (left: 3pt + accent-g),
  inset: (left: 9pt, right: 8pt, top: 6pt, bottom: 6pt), radius: 2pt,
  above: 9pt, below: 9pt, breakable: true,
)[#text(weight: "bold", fill: accent-g, size: 9.5pt)[小贴士 ] #body]
#let warn(body) = block(
  width: 100%, fill: bg-red, stroke: (left: 3pt + accent-r),
  inset: (left: 9pt, right: 8pt, top: 6pt, bottom: 6pt), radius: 2pt,
  above: 9pt, below: 9pt, breakable: true,
)[#text(weight: "bold", fill: accent-r, size: 9.5pt)[易错点 ] #body]
#let ex(title, body) = block(
  width: 100%, fill: bg-warm, stroke: (left: 3pt + rgb("#D68910")),
  inset: (left: 9pt, right: 8pt, top: 7pt, bottom: 7pt), radius: 2pt,
  above: 10pt, below: 10pt, breakable: true,
)[#text(weight: "bold", fill: accent-d, size: 9.8pt)[例题 · #title] #parbreak() #body]
#let ans(body) = block(
  width: 100%, fill: rgb("#F4F6F8"), inset: (x: 8pt, y: 6pt), radius: 2pt,
  above: 5pt, below: 8pt, breakable: true,
)[#text(weight: "bold", size: 9.5pt)[答 ] #body]
#let fig(name, caption, w: 58%) = figure(
  image("fig/" + name + ".svg", width: w), caption: caption, gap: 6pt)
#let figw(name, caption, w: 72%) = figure(
  image("fig/" + name + ".svg", width: w), caption: caption, gap: 6pt)
#let chk(body) = block(spacing: 0.42em, grid(
  columns: (1.15em, 1fr), column-gutter: 0.4em, align: (left + top, left + top),
  text(fill: accent, weight: "bold", size: 11pt)[☐], body,
))

#let tag(body) = box(fill: rgb("#E8EEF4"), inset: (x: 4pt, y: 1pt), radius: 2pt,
  text(size: 9pt, fill: accent-d)[#body])

// ---------- 概率论专用宏 ----------
// 中英术语：中文加粗 + 括号内英文（小一号灰字）
#let term(cn, en) = [#strong[#cn]#text(size: 9pt, fill: gray)[（#en）]]

// 英文标准解答框（考试就这么写）
#let eng(title: "Solution", body) = block(
  width: 100%,
  fill: rgb("#F4FAF6"),
  stroke: (left: 2.5pt + accent-g),
  inset: (x: 10pt, y: 7pt),
  radius: (right: 2pt),
  breakable: true,
)[
  #text(size: 9pt, weight: "bold", fill: accent-g)[#title] #h(0.4em)
  #text(size: 9.2pt, style: "italic")[#body]
]

// 中文旁注（读题提示、易错点）
#let cn(body) = block(
  width: 100%,
  fill: rgb("#F7F9FB"),
  stroke: (left: 2pt + rgb("#B9C4CE")),
  inset: (x: 9pt, y: 5pt),
  radius: (right: 2pt),
 )[#text(size: 9.2pt, fill: rgb("#333333"))[#body]]

// 英文句型/考试用语
#let phrase(en, cn2) = block(
  width: 100%,
  fill: rgb("#FFF9EE"),
  stroke: (left: 2.5pt + rgb("#D9A441")),
  inset: (x: 10pt, y: 5pt),
  radius: (right: 2pt),
)[
  #text(size: 9.6pt, style: "italic")[#en]
  #v(-0.1em)
  #text(size: 8.8pt, fill: gray)[#cn2]
]

// 作业原题标记
#let hwtag(n) = box(fill: rgb("#FDECEC"), inset: (x: 4pt, y: 1pt), radius: 2pt,
  text(size: 8.6pt, weight: "bold", fill: rgb("#B03A2E"))[作业 #n])
