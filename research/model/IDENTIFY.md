# 参数辨识 01 · 自然对流剖面

**结论**　在同一实验的两个新高度，温度和垂直速度误差同时降低。靠近顶部时，峰值预测和温度误差恶化。保留候选系数，暂不替换全局默认值。

## 数据与分组

沿用 [Betts 与 Bokhari 实验边界](CAVITY.md) 和[近壁输运表达式](WALL.md)。只以 y/H=0.50 的 51 个温度、28 个垂直速度读数选参。此前用过的 0.40 和 0.90 单列复查。新增 0.30 和 0.70 两条剖面用于空间留出，共 98 个温度和 56 个速度读数。来自同一实验、同一温差，不构成跨实验验证。读数按原表采样，包含横坐标为整数的位置。各表位置不同，不能按行配对。

- [mt_z0_30_lo.dat](https://develop.openfoam.com/Development/OpenFOAM-plus/-/blob/a3706be52d1e049ec3de81ca7e7764e5570dbef9/tutorials/heatTransfer/buoyantSimpleFoam/buoyantCavity/validation/exptData/mt_z0_30_lo.dat)
- [mt_z0_70_lo.dat](https://develop.openfoam.com/Development/OpenFOAM-plus/-/blob/5a127183c8fe53192afe94e9f671a3356a02468e/tutorials/heatTransfer/buoyantSimpleFoam/buoyantCavity/validation/exptData/mt_z0_70_lo.dat)
- [mv_z0_30_lo.dat](https://develop.openfoam.com/Development/OpenFOAM-plus/-/blob/91aba2db2ecba575d4241198a75ff3ee983ee421/tutorials/heatTransfer/buoyantSimpleFoam/buoyantCavity/validation/exptData/mv_z0_30_lo.dat)
- [mv_z0_70_lo.dat](https://develop.openfoam.com/Development/OpenFOAM-plus/-/blob/9f5d5dc79dfd13586c32844b9126ae9ac3b24a6d/tutorials/heatTransfer/buoyantSimpleFoam/buoyantCavity/validation/exptData/mv_z0_70_lo.dat)

## 选择与检验

在 20 × 121 × 3 网格、0.01 s 步长下，固定热扩散率 2.1e−5 m²/s，交叉组合四档有效动量扩散率与三档混合长度上限。先固定等权归一化损失 T_MAE/19.6 + V_MAE/0.14。分母为中心实验温差和实测峰值，非允许误差。速度误差按有符号数值计算。拟合程序不读取新剖面。取 40–60 s 平均，按实测位置插值。

[候选排名](fit.csv)首位为 7e−5 m²/s、4 mm。分六段依次去掉中心剖面的一段重选，四次仍选原组合，去掉任一近壁段均转为 1e−4 m²/s、4 mm。上限落在搜索边缘，不能据此唯一确定真实物性。

[原网格](validation.csv)上两个新高度逐点合并，温度 MAE 从 1.6489 降至 1.2276 K，速度 MAE 从 0.07796 降至 0.01889 m/s。[加密复算](refined.csv)只将横向网格数增至 32 并把时间步减半，两个高度的两个指标改善方向均不变。不能据此声称全空间收敛。

中心温度 MAE 由 1.063 升至 1.149 K。90% 高度实测峰值 0.180 m/s，候选结果 0.105 m/s，较基线 0.222 m/s 离实测更远。该位置温度 MAE 从 0.518 升至 0.643 K。对端部回流和其他温差没有充分的迁移证据。新剖面后续不得再称作未见数据。

## 复现

在临时目录，将 research/model 加入 PYTHONPATH，按顺序运行 python -m identify、python -m validate_fit、python -m refine_fit。脚本生成中间场及三份 CSV。python -m unittest check_identify 核查仓库结果。
