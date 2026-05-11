# MBGC-MS：均值漂移引导的多视图锚点二分图聚类方法

本仓库为论文 **《均值漂移引导的多视图锚点二分图聚类方法》** 的 MATLAB 实现代码。方法英文名称为 **Multi-view Bipartite Graph Clustering with Mean-Shift (MBGC-MS)**。

MBGC-MS 面向多视图聚类任务，首先利用 Mean-Shift 将锚点自适应更新到局部密度峰附近，构造密度感知的稀疏样本-锚点二分图；随后将各视图二分图分解为共享的一致性图和视图特有的互补性图；最后通过增广拉普拉斯矩阵和谱迹约束，将图学习与聚类划分统一到一个一步优化框架中。


## 主要特点

- **均值漂移锚点更新**：利用 Mean-Shift 使锚点靠近局部密度峰，增强对非球形簇和密度不均数据的刻画能力。
- **密度感知二分图构建**：结合局部带宽估计和近邻锚点筛选，构造稀疏样本-锚点关系图。
- **一致性-互补性分解**：用一致性图刻画多视图共享结构，用互补性图保留视图特有判别信息。
- **低秩与稀疏正则化**：对一致性图施加核范数约束，对互补性图施加 L1 稀疏约束。
- **一步聚类框架**：在图学习过程中直接引入拉普拉斯谱约束，避免“先学图、再聚类”的两阶段割裂。

## 文件结构

```text
.
|-- main.m                         # 运行示例入口
|-- FastmultiCLR_MS.m              # MBGC-MS 主优化过程
|-- mean_shift_anchor.m            # 基于 Mean-Shift 的锚点生成
|-- MeanShiftCluster.m             # Mean-Shift 聚类过程
|-- mean_shift_single_point.m      # 单点 Mean-Shift 迭代更新
|-- compute_density.m              # 候选锚点密度估计
|-- compute_local_bandwidth.m      # 局部带宽估计
|-- update_consensus_graph.m       # 基于 SVT 的一致性图更新
|-- soft_threshold.m               # 软阈值算子
`-- compute_objective.m            # 目标函数值计算
```

## 环境依赖

推荐运行环境：

- MATLAB R2022b 或以上版本；
- Windows / Linux / macOS 均可运行，论文实验环境为 Windows 11 64 位；
- 建议安装 Statistics and Machine Learning Toolbox，因为代码使用了 `kmeans`、`knnsearch`、`tsne` 等函数。

此外，代码还依赖若干多视图聚类中常用的公共辅助函数。请将这些函数放入当前目录或 `fun/` 文件夹中，并保证 MATLAB 能够搜索到：

```text
L2_distance_1.m
SimplexQP_acc.m
coclustering_bipartite_fast1.m
Clustering8Measure.m
bestMap.m
```

如果使用非 Mean-Shift 锚点模式，还需要：

```text
graphgen_anchor.m
```

说明：本仓库当前主要提供 MBGC-MS 的核心实现。

## 数据格式

每个数据集保存为 `.mat` 文件，文件中至少包含：

```matlab
X   % 多视图数据，cell 格式，X{v} 表示第 v 个视图的特征矩阵
Y   % 真实标签，n x 1 向量，仅用于评价聚类结果
```

示例：

```matlab
load('data/Caltech101-7.mat');
num_views = length(X);
c = length(unique(Y));
```

建议的数据目录结构如下：

```text
data/
|-- Handwritten.mat
|-- BBC-sport.mat
|-- MSRC_v1.mat
|-- Caltech101-7.mat
`-- Toy_Density_NonSpherical.mat
```

如果公开仓库中不方便直接提供数据集，请在 `data/README.md` 中说明数据来源、文件名以及变量格式。

## 运行方法

1. 将代码下载或克隆到本地。

2. 将数据集 `.mat` 文件放入 `data/` 目录。

3. 打开 MATLAB，并进入本代码目录。

4. 根据需要修改 `main.m` 中的数据集名称：

```matlab
ds = {'Toy_Density_NonSpherical'};
```

如果运行公开数据集，可改为：

```matlab
ds = {'Caltech101-7'};
```

5. 运行主程序：

```matlab
main
```

程序会输出聚类结果，例如：

```text
Dataset:Caltech101-7    ACC:0.xxxx    NMI:0.xxxx    Purity:0.xxxx    Fscore:0.xxxx    Time:xx.xxxx
```

## 参数配置

主要参数位于 `main.m` 中：

```matlab
lambda1 = 0.01;
lambda2 = 0.01;
mean_shift_bandwidth = 0.3;
anchor_update_interval = 5;
anchor_rate = 0.5;
```

参数含义如下：

| 参数 | 示例取值 | 含义 |
| --- | ---: | --- |
| `lambda1` | `0.01` | 互补图稀疏性正则化参数 |
| `lambda2` | `0.01` | 一致性图低秩正则化参数 |
| `mean_shift_bandwidth` | `0.3` | Mean-Shift 带宽参数 |
| `anchor_update_interval` | `5` | 迭代过程中更新锚点的间隔 |
| `anchor_rate` | `0.5` | 锚点比例，锚点数为 `fix(n * anchor_rate)` |
| `opt1.IterMax` | `50` | 最终二分图协聚类内部最大迭代次数 |
| `opt1.style` | `5` | 锚点选择方式，`5` 表示使用 Mean-Shift 锚点 |
| `opt1.vis_iters` | `[1,25,50]` | 可视化迭代轮次，设为 `[]` 可关闭 t-SNE 可视化 |

若需要修改近邻锚点个数，可在 `main.m` 中加入：

```matlab
opt1.k = 10;
```

其中 `k` 表示每个样本在构建二分图时保留的最近锚点数量。若不设置，程序默认使用 `k = 10`。

## 函数调用说明

核心算法函数为：

```matlab
[P, alpha, label, C, R, convergence_curve] = FastmultiCLR_MS(X, Y, c, anchor_rate, opt1, 50, 0);
```

输入参数：

| 参数 | 说明 |
| --- | --- |
| `X` | 多视图数据，`X{v}` 为第 `v` 个视图特征矩阵 |
| `Y` | 真实标签，用于评价和可视化 |
| `c` | 聚类类别数 |
| `anchor_rate` | 锚点比例 |
| `opt1` | 参数结构体 |
| `50` | 最大迭代次数 |
| `0` | 输入为原始特征矩阵；若输入已是图矩阵，可设为 `1` |

输出结果：

| 输出 | 说明 |
| --- | --- |
| `P` | 学习得到的联合样本-锚点二分图 |
| `alpha` | 视图权重 |
| `label` | 聚类标签 |
| `C` | 一致性图 |
| `R` | 各视图互补性图 |
| `convergence_curve` | 目标函数收敛曲线 |

## 方法流程

1. 对每个视图特征进行归一化处理。
2. 在每个视图中利用 Mean-Shift 生成密度感知锚点。
3. 根据样本到锚点的距离估计局部带宽，并保留最近的 `k` 个锚点连接，构建稀疏二分图。
4. 初始化一致性图 `C`、互补性图 `R`、联合图 `P` 和视图权重 `alpha`。
5. 交替更新联合图、互补性图、一致性图和视图权重。
6. 每隔若干轮迭代重新更新锚点并重构单视图二分图。
7. 基于最终联合图进行二分图协聚类，得到样本聚类标签。

## 论文实验结果

论文中在 4 个公开多视图数据集上进行了实验：

| 数据集 | 样本数 | 视图数 | 类别数 |
| --- | ---: | ---: | ---: |
| Handwritten | 2000 | 6 | 10 |
| BBC-sport | 544 | 2 | 5 |
| MSRC_v1 | 210 | 5 | 7 |
| Caltech101-7 | 1474 | 6 | 7 |

MBGC-MS 在论文中的结果如下：

| 数据集 | ACC | NMI | F-score |
| --- | ---: | ---: | ---: |
| Handwritten | 0.962 | 0.949 | 0.923 |
| BBC-sport | 0.971 | 0.825 | 0.933 |
| MSRC_v1 | 0.966 | 0.899 | 0.931 |
| Caltech101-7 | 0.711 | 0.521 | 0.484 |

由于 Mean-Shift 锚点选择中的随机子采样、聚类初始化以及不同公共函数实现可能存在差异，实际运行结果可能与论文数值有小幅波动。建议重复运行多次并报告平均结果。


## 引用

如果使用本代码，请引用：

```bibtex
@article{zhang2026mbgcms,
  title   = {均值漂移引导的多视图锚点二分图聚类方法},
  author  = {Zhang, Zhiwei and Chen, Xiaohong and Zhu, Yulian},
  journal = {Computer Engineering and Applications},
  year    = {2026},
  doi     = {10.19678/j.issn.1000-3428.0260360}
}
```



代码仅用于学术研究与论文复现。
