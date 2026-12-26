# 阅读笔记 / Reading notes

一篇论文一个文件，用它的引用键命名（与 `site/partials/90_script.html` 里 `SRC` 的键一致），
例如 `teshima2022.md`。

One file per paper, named by its citation key as used in the `SRC` object in
`site/partials/90_script.html`, for example `teshima2022.md`.

建议的结构 / Suggested structure:

```markdown
# <key> — <短标题 / short title>

DOI:
读到什么程度 / Read to what depth: pdf | pmc | abs
PDF: references/papers/<file>   （若有 / if any）

## 这篇对本课题有什么用 / Why it matters here

## 可引用的具体内容 / Specific points worth citing
- 页码或小节 → 结论 / page or section → claim

## 可借用的方法 / Methods to reuse

## 不适用或存疑的地方 / What does not transfer, and doubts
```
