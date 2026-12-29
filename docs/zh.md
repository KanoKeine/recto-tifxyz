# Recto 古卷三维表面缺口修补

[中英对照图册](https://github.com/KanoKeine/recto-tifxyz/releases/download/v0.1.0/Recto-Report.html) · [复现实验](../benchmark/README.md) · [许可与引用](../DATA.md)

这个工具接收已经标出纸张表面的 TIFXYZ 网格。它寻找四周封闭的小缺口，根据附近坐标给出候选点。真实缺口有可能是破损、故意遮挡或跨层错误。请结合原始 CT 和相邻表面判断，不能只看曲面是否平滑。

## 先运行合成示例

在解压目录用 Python 3.11 或更高版本执行。推荐新建虚拟环境。每次要换一个不存在的输出目录。

```sh
python -m pip install -r requirements.txt
python -m unittest discover -s tests
python src/example.py run/practice.tifxyz
python src/recto.py run/practice.tifxyz run/check
```

第一次检查只写入候选表、分类掩码和记录。打开 `run/check/review.json`，按编号选择需要查看的位置。练习数据里，编号 2 的缺口有 18 个点，可以单独导出。

```sh
python src/recto.py run/practice.tifxyz run/selected --export-review-mesh --from-review run/check/review.json --only 2
```

`run/selected/proposal.tifxyz` 是新的独立网格。源文件、面积上限或候选坐标变化后需要重新核对。没有任何通过筛查的区域时不写新网格。使用时保留 `mask.tif`，不要把原数据覆盖掉。

仅考虑三个通道均为负一的点。与边界相连、邻接保护掩码、面积超过上限、缺少两圈完整支撑、出现过度弯折或估计误差过大时保留空白。原有掩码为零的坐标始终排除。按八邻接划分缺口。输入和输出坐标是体积体素，没有换算为毫米。

## 能说明什么

三卷留出测试有 192 个模拟缺口、10,368 个隐藏点。所有缺口的平均误差约 0.907 个体素，最接近的各向同性对照约 0.943。PHerc0841 单卷上三次径向基函数更好。按筛查规则留下 106 处供查看，平均误差约 0.389 个体素，最大单点误差仍有 5.64 个体素。

真实数据中的 73 处封闭缺口只提出 6 处、共 65 点。CT 剖面有不一致的地方。没有人工确认真实缺口是否正确，也没有提交主办方。数据和图册按来源条款用于非商业研究，原始扫描不在程序包内。
