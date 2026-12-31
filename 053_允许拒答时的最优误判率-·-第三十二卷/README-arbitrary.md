# 每个块的长度怎样影响查询次数 · 第二十七卷

2026 年 12 月 30 日 UTC。RuoyuLiu，本地研究稿，未对外发布。尚待独立同行复核、文献优先权调查及作者贡献确认。无真机测试。

[43 页中文稿](arbitrary.pdf) · [离线交互页](arbitrary.html) · [适用条件和文献](capacity-arbitrary-literature.md)

## 从两种分法看起

一个标记，大块长 196603200，另有 98301600 个地址分成 48167786 个小块。两种分法的小块数、单点数以及最短、最长块长均相同。[第 1 章](capacity-arbitrary-instance.md)用三列矩阵与末轮投影分别证明，最坏情形下，两者的精确最少查询次数为 7787 和 7788。只查小侧，或者必须给出小侧具体地址，两者都要 7788 次。实例依据试探选取，不能视为随机抽样。

## 主要推导

- [第 2 章](capacity-arbitrary-lower.md)和[第 3 章](capacity-arbitrary-upper.md)先给出长块区间的首项及有限判据。矩阵可行性引理的极分解证明在第 3 章第 4 节。
- [第 4 章](capacity-arbitrary-weighted.md)和[第 5 章](capacity-arbitrary-joint.md)给出任意形状下按地址占比加权的临界值，包含不精化误差也能独立检查的基础证明。
- [第 6 章](capacity-arbitrary-refine.md)和[第 7 章](capacity-arbitrary-direct.md)将缩放量 SΔ 的绝对误差改进为 O(1/√S)。外部大块至少占一半，余下可任意分拆，或在没有大块时允许全空。每步一次标准位查询，输出须保证正确。有限临界带内仍有未决情形。
- [第 8 章](capacity-arbitrary-count.md)给出两种访问条件下临界值的完整极限区域，及两项条件都起作用的档位比例。固定极限点时最高为 1/4，按所有大小统计比例趋于零。每次只省一次查询。[交互页](arbitrary.html)展示极限公式，未提供有限参数认证。

## 离线复核

完整解压，使用 Python 3.11 或更新版本、python-flint 0.9.0 和 Node.js 18 或更新版本，保留断言。可加 --flint-dir 指向包含 flint 模块的目录，--quick 只运行本卷四项数学检验。推荐直接运行本卷统一入口。

~~~text
python -B verify.py
~~~

入口核验 SHA-256 清单，运行本卷五项及前三卷的 21 项检查。验证指定不等式、恒等式和各页面交互，不能代替对一般证明的审阅。第 7 章式 (11) 第一行在推导中曾写错正负号，已更正并有反例测试。页面由 Node 测试，未在浏览器目视验收。重排 TeX 时可将本机中文常规和粗体字体分别对应 localcn.ttc 和 localbd.ttc，包中不附字体。

[第二十六卷](README-access.md) · [第二十五卷](README-groups.md) · [第二十四卷](README-unequal.md)
