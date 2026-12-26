# 茯苓杀线虫挥发物的基因挖掘 / Fuling nematicidal VOC gene mining

> 工作名称，待定 · Working title, to be decided
> 状态：前期商讨，尚未收到基因组数据 · Status: scoping, genome data not yet received

寻找茯苓（*Wolfiporia hoelen*）合成杀松材线虫挥发物的基因。

Finding the genes by which Fuling (*Wolfiporia hoelen*) makes the volatiles that
kill the pinewood nematode (*Bursaphelenchus xylophilus*).

## 网站 / The site

双语单页，四个视图：总览、研究计划、学习手册、文献。
A bilingual single page with four views: overview, research plan, handbook, references.

- 本地打开 / Open locally: `docs/index.html`
- GitHub Pages: Settings → Pages → Branch: *main*, folder: `/docs`

构建 / Build:

```bash
python3 tools/build_site.py
```

只用标准库，无需安装任何依赖。改动 `site/partials/` 后必须重新构建。
Standard library only, no dependencies. Rebuild after any change to `site/partials/`.

## 目录 / Layout

| 路径 Path | 内容 Contents |
|---|---|
| `site/partials/` | 页面源文件，按文件名顺序拼接 · page source, concatenated in file-name order |
| `site/mols.py` | 分子结构式生成 · skeletal formula generator |
| `tools/build_site.py` | 构建脚本 · build script |
| `docs/` | 构建产物，请勿手改 · build output, do not edit by hand |
| `references/papers/` | 文献 PDF（不入库）· paper PDFs (gitignored) |
| `references/notes/` | 阅读笔记 · reading notes |
| `code/` | 分析代码 · analysis code |
| `data/`, `results/` | 数据与结果（不入库）· data and results (gitignored) |

## 双语写法 / Writing bilingual text

页面里每个可见字符串写成 `{{中文||English}}`，构建时拆成两个 `<span>`，由 CSS 按
`<html data-lang>` 显示其中之一。JS 字符串和 `data-*` 属性里用 `'zh||en'`，运行时由
`T()` 拆分。

Each visible string is written `{{中文||English}}` and split at build time into two
spans; CSS shows one according to `<html data-lang>`. In JS strings and `data-*`
attributes write `'zh||en'`; `T()` splits them at runtime.

## 引用与证据 / Citations and evidence

所有文献信息集中在 `site/partials/90_script.html` 的 `SRC` 对象里，文献表和待下载
清单都由它生成。页面上每条事实性陈述都带一个出处按钮，点开显示完整引用、依据原文的
哪一页、以及阅读深度。

All citation data lives in the `SRC` object in `site/partials/90_script.html`; the
references table and the "still needed" list are generated from it. Every factual
claim on the page carries a source button giving the full citation, the page or
section it rests on, and how deeply that source was read.

阅读深度 / Reading depth:

- **已读原文 / Read in full** — 对照过 `references/papers/` 里的 PDF
- **已读相关段落 / Relevant passages read** — 读了 PubMed Central 全文中的相关方法和结果
- **仅读摘要 / Abstract only** — 细节和数字正式引用前须核对全文

## 参与方 / People

分工为初步设想，待协商。 Roles below are proposals, to be agreed.

- 谭著明博士团队（Dr. Zhu-Ming Tan's research group），湖南省林业科学院 — 菌株、培养、挥发物测定、杀线虫生测、基因组测序
- 李赛男博士 — 2026 年论文第一作者
- Kevin — 计算分析（以个人身份参与，使用个人时间与设备）

分工、署名和数据公开时间见研究计划中的「分工」与「数据、代码与署名」两节。

## 许可 / Licence

文字与代码尚未选定许可证。页面中引用的四篇模板论文原图依 CC BY 4.0 使用，逐张标注
出处。文献 PDF 不随库分发。

No licence chosen yet for the text and code. Figures from the four template papers
are used under CC BY 4.0 with per-figure attribution. Paper PDFs are not
redistributed.
