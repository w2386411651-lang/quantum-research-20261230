# 第三十八卷 · 两次查询能检验哪些代数门表

[中文研究稿](rotation.pdf) · [独立英文稿](gateclasses.pdf) · [交互示例](rotation.html) · [额外分母的精确证书](capacity-rotation-norm.md)

2026 年 12 月 30 日 UTC。RuoyuLiu，仅供本地复核，尚未独立同行评审或真机验证。

## 主张及范围

- [主定理](capacity-rotation-general.md)比较基础四门和有限个固定代数酉门的扩充。若任何关系的精确查询数发生变化，就有全布尔立方上的关系，扩充门表只需两次，基础门表至少三次。关系可以有多个合法标签。
- [四种预算](capacity-rotation-stages.md)允许有理仿射概率条件，区分零次、一次、两次与永不分离。表中数字计未知输入的查询次数。没有对任务表长给出多项式界。
- [旋转例](capacity-rotation-two.md)含三个 96 位构造。[单变量判定](capacity-rotation-check.md)可以从余弦平方的本原不可约多项式给出最早预算。例如运行下列命令可得到两次。

~~~text
python -B verify_rotation_stages.py --poly 13 -10 1 --interval 0 1/4
~~~

- [先例对照](capacity-rotation-literature.md)记录已知模拟、精确门综合和查询下界与本稿的关系。没有优先权声明。

## 离线复核

完整解压，使用 Python 3.11 或更新版本、python-flint 0.9.0 和 Node.js 18 或更新版本。保留断言，运行下列命令。

~~~text
python -B verify.py
~~~

入口先核对 SHA-256 清单，再运行含前卷依赖的 95 项检查。可用 --flint-dir 指定含 flint 模块的目录，--quick 仅做本卷 4 项数学检查。程序检验指定数值、矩阵和交互，通用证明仍需独立审阅。交互页通过 Node 模拟页面元素测试，未在浏览器目视验收。TeX 文件使用本地中文常规和粗体字体 localcn.ttc 及 localbd.ttc，包内不附字体。

[前卷说明](README-witness.md)
