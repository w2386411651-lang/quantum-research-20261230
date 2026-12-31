# 四档最早分离预算的离线演示

2026 年 12 月 30 日 UTC。RuoyuLiu，接续[分阶段定理](capacity-rotation-stages.md)、[单门算术判定](capacity-rotation-check.md)和[两次查询的关系构造](capacity-rotation-two.md)，仅作本地研究。

1. 用可切换的精确案例呈现零次、一次、两次和所有预算等价四种结果。逐项解释奇分母、共轭范围和整性，并明确区分未知输入的查询预算、额外旋转门调用次数及两类任务的不同结论。
2. 默认展示正切为 \(1+\sqrt3\) 的 96 位实例，可以比较另一个共轭根。采用可读的数轴与精确公式，说明示意图不参与分类，给出输入、标签和路径的计数。
3. 新增单文件 rotation.html 和核验程序 verify_rotation_html.py，检查数据、算术、无网络依赖和交互路径。使用 Python 标准库、已保存的本地算术判定器及可选的 Node.js，支持 --require-node。其他材料只读，不外发。
