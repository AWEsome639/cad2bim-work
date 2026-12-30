# cad2bim-work

<p align="center">
  <a href="https://awesome639.github.io/repos.html"><img src="https://img.shields.io/badge/Repo%20map-13%20public-3D6BFF?style=flat-square" alt="Repo map"></a>
  <a href="https://awesome639.github.io/"><img src="https://img.shields.io/badge/Site-awesome639.github.io-12D6C4?style=flat-square" alt="Site"></a>
  <a href="https://github.com/AWEsome639"><img src="https://img.shields.io/badge/Profile-AWEsome639-2C5BFF?style=flat-square" alt="Profile"></a>
</p>

<p align="center">
  <img src="https://aka.doubaocdn.com/s/2IbPEfJKUu" width="100%" alt="拆成几层悬浮的建筑细线平面，其中一层窗洞透出绿光">
</p>

实验性的 CAD → BIM 管线：把 DXF 图纸转换成 IFC4 建筑模型，并附带一个
基于语义占用点云的评分脚本。当前是研究/竞赛工作区，不是稳定发布的工具，
接口和启发式参数都可能随任务调整。

## 两条转换路线

1. **图层语义路线（推荐，v6）** — `dxf2ifc_layer.py`
   按 DXF 图层名识别构件：`COLS`→柱、`WALL`→墙、含「梁」或 `BEAM`→梁、
   含「门窗」→门窗洞，其它图层忽略。图纸图层命名规范时，这条路线最准。
2. **渲染提取路线（无图层语义时的回退，v3/v12）** — `bim_v3.py` / `bim_v12.py`
   用 ezdxf 的 drawing addon 把图纸渲染成线段，再按平面区域筛选；
   v12 进一步按线段长度/角度启发式分类（长直→梁、很短→柱、其余→墙）。
   这是几何猜测，精度明显低于图层路线。

两条路线最终都调用 `ifc_writer.py` 写出 IFC4
（`IFCPROJECT/SITE/BUILDING/STOREY` 及构件几何齐全），
它也可以独立使用：喂一个 JSON 几何描述即可生成 IFC。

## 文件清单

| 文件 | 说明 |
| --- | --- |
| `dxf2ifc_layer.py` | v6：按图层语义从 DXF 生成构件 |
| `ifc_writer.py` | IFC4 写出器（库 + 命令行），无第三方依赖 |
| `bim_v3.py` | v3：渲染提取线段 → 区域筛选 → 4 层墙体 IFC |
| `bim_v12.py` | v12：渲染提取 + 长度/角度启发式分类 |
| `score.py` | 评分器：八类语义（梁/板/柱/墙/门/窗/楼梯/栏杆）占用点云的对称覆盖 F1，无实例匹配 |
| `fairness.py` | 几何等价/开洞归一化工具，`score.py` 的依赖（依赖 numpy、scipy） |
| `tests/` | 冒烟测试：`test_ifc_writer.py`（IFC 结构）、`test_fairness.py`（fairness 接线与合成行为） |
| `structure.dxf` | 随仓的输入图纸（约 7.7 MB） |
| `clouds.npz` | 随仓的参考占用点云数据（约 11.8 MB），供评分对照 |

## 安装与用法

```bash
pip install -r requirements.txt

# 图层语义路线：建筑图 + 结构图 → IFC（--unit 把图纸单位换算到毫米，如图纸是米则 1000）
python3 dxf2ifc_layer.py arch.dxf struct.dxf out.ifc [--origin X Y] [--unit 0.001] [--storey 3000]

# IFC 写出器独立使用（JSON 描述见 ifc_writer.py 头部 docstring）
python3 ifc_writer.py out.ifc [spec.json]

# 渲染提取路线：指定平面区域 x0 x1 y0 y1
python3 bim_v12.py drawing.dxf out.ifc x0 x1 y0 y1

# 评分：提交模型 vs 参考点云，结果写到 --out 目录（reward.json / score_details.json）
python3 score.py --submission model.ifc --reference clouds.npz --out out/
```

## 测试

```bash
python3 tests/test_ifc_writer.py   # IFC4 结构冒烟测试（仅标准库）
python3 tests/test_fairness.py     # fairness 接线与合成行为（需 numpy、scipy）
```

## 已知局限（现状，如实记录）

- 评分还缺 `apertures` 数据：本仓没有 apertures 文件，评分主路径会因缺数据
  报错（带说明的 `FileNotFoundError`）。不拿 task002 的数据冒充；
  等能用参考 IFC 跑 `score.py --prepare-apertures` 生成后再补，
  跟踪见 issue #2。评分时还会查找可选的 `grid-origin.json`、
  `guard-zones.json` 等文件，不存在则按默认处理。
- v3/v12 的楼层高度写死为 `[0, 3900, 7200, 10500]` mm，
  构件数上限分别为 6000 / 8000，换建筑需要改代码。
- 图层路线依赖特定的图层命名约定（见上），命名不同的图纸需要先改映射。
- 仓库里的数据文件（`.dxf` / `.npz`，合计约 19 MB）直接存放在 Git 中，
  克隆体积较大；后续若数据继续增长，考虑迁移到 Git LFS 或 Release 附件。

## 想做什么，不想做什么

| 想 | 不想 |
| --- | --- |
| 将一张真实图纸走完 DXF → 构件 → IFC4 的全程，每一步可复算 | 做成通用 CAD 转换器；图层一改就得改代码这件事，如实承认 |
| 用八类语义占用点云给结果打分，让两条路线能放在一张表上比 | 用实例匹配凑分数；评分只看几何覆盖，不看构件命名 |
| 将撞过的墙写在 issue 里（缺 apertures 就是 #2） | 拿别的任务的数据冒充本仓数据 |

谁更准不看文档，看 `score.py` 的输出。

## 许可证

MIT — 见 [LICENSE](LICENSE)。
