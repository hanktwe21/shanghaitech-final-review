// 单章预览：typst compile --input ch=ch2 preview.typ ch2.pdf
#import "template.typ": *
#show: style
#let ch = sys.inputs.at("ch", default: "ch0")
#include ch + ".typ"
