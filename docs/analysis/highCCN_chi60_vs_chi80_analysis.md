# highCCN 下 χ=60% 与 χ=80% 冻结曲线接近的原因分析

分析日期：2026-07-20

## 问题

对比两份图（`--display_param BackType --A_ratio 0.1` 第一页 highCCN 列，即第五列底部冰数浓度面板）：

- `output/base1/CCN_INP_competition_base1_display_BackType_A_ratio_0.1.pdf`
- `output/base1_varBack/CCN_INP_competition_base1_varBack_display_BackType_A_ratio_0.1_n_repeat_2.pdf`

第二份是在 IceGrowth 分支提交 `66326334 "Update immersion freezing core"` 之后重新运行的结果。问题：为什么第二份图里 highCCN 的 χ=60% 和 χ=80% 两条曲线贴得很近，而第一份图里它们分得较开？

## 结论（TLDR）

**这个差异主要不是 "Update immersion freezing core" 这次代码修改造成的，而是 χ 初始化（`set_chi.py`）单次随机抽样的噪声。**

- 新代码在**同等初始条件**下只把冻结数系统性抬高 ≲10%（均匀抬升，不改变 χ 之间的相对形状）。
- χ 分配对每个 case 只用**时间种子随机生成一次**，并且被 20 个 ensemble 成员共享；不同抽样之间的差异可达 20–35%。
- `base1_varBack` 的 repeat2 这次抽样，恰好让名义 "χ=60%" case 拿到的**可冻结有效表面积比它自己的名义 "χ=80%" case 还高**，所以两条曲线贴在一起。
- 名义 "χ=80%" 与 "χ=60%" 实际实现的全局 χ 相差很小（见下），加上 highCCN 在该 χ 区间物理响应本就趋平，差异极易被抽样噪声抹平甚至反转。

## 证据链

### 1. 两次运行的真实代码差异比提交 diff 显示的小

`base1` 是 2026-06-27 用 merge 前的旧代码跑的。核对 `git show e7a4f696^:src/ice_nucleation.F90`：当时 1% 质量水阈值（`imf_water_threshold`）已被注释掉，实际生效的是 `immersion_freezing_water_criteria`（水体积 ≥ 70 × 干体积，`alpha_cw = 70`）——与新代码 spec 里的 `immersion_freezing_water_to_dry_volume_ratio_threshold 70` **完全等效**。

从 `base1` 输出数据直接验证：所有冻结粒子在冻结前的 `V_water / V_dry` 最小值为 756（χ=0 时为 8068），即**旧运行同样只冻结已活化液滴，水判据前后一致**。

真正的物理改动只剩 `src/ice_nucleation.F90` 里的 ABIFM 有效面积公式：

- **旧**：`immersed_area = π · d_dry² · (Fe2O3 体积分数)`
- **新**：`species_area = (36π · V_Fe2O3²)^(1/3)`，即不可溶核的等效球表面积；且 NaCl 现在标记为 `is_soluble = 1`，不再计入核体积。

两个 case 目录的其余输入文件（背景分布 `aero_back_dist.dat`、廓线 `temp.dat`/`pressure.dat`/`height.dat`、初始分布 `aero_init_dist.dat`、初始成分 `aero_init_comp_INP_1/2.dat`）逐一 diff，**完全相同**；`n_ensemble` 均为 20，`n_part` 均为 3000。

### 2. 跨代码、同类抽样的结果几乎一致；同代码、不同抽样的差异巨大

highCCN 最终冰数浓度（20 成员均值 ± std，单位 m⁻³）：

| χ 目标 | base1 r1（旧代码） | varBack r1（新代码） | varBack r2（新代码，即所看的图） |
|-------:|------------------:|--------------------:|-------------------------------:|
| 0.0 | 28.6 ± 4.2  | 29.1 ± 8.9  | 30.1 ± 4.8  |
| 0.2 | 51.2 ± 5.2  | 50.5 ± 4.6  | 61.5 ± 4.8  |
| 0.4 | 82.4 ± 7.6  | 69.5 ± 17.1 | 93.1 ± 7.7  |
| 0.6 | 107.7 ± 9.1 | 108.0 ± 6.6 | **145.6 ± 9.1** |
| 0.8 | 139.4 ± 9.7 | 122.9 ± 29.3 | **155.2 ± 10.0** |
| 1.0 | 200.5 ± 11.0 | 204.3 ± 10.3 | 209.0 ± 14.5 |

关键观察：

- **χ=0 和 χ=1 不经过 set_chi**（每个成员独立采样初始粒子），三次结果高度一致 → 说明代码修改本身几乎不改变结果。
- 中间 χ 的所有散布都来自那一次性的随机分配。
- 名义 χ=0.6 与 χ=0.8 在 varBack r2 里是 145.6 vs 155.2，几乎重叠；在 base1 里是 107.7 vs 139.4，分得开。**"分离清晰"本身带有运气成分。**

离线逐粒子冻结概率积分（用各 case 实际的 T(t)、Dp(t) 时间序列重建冻结 hazard）：

- 固定初始条件下，新旧面积公式差 **+8–10%**（均匀，不改变 χ 形状）。
- 固定公式下，r1→r2 的抽样差 **+20%**（χ=0.6）。

即：公式改动是小的、系统性的偏置；抽样噪声是大的、决定曲线间距的因素。

### 3. χ=60% ≈ 80% 的直接原因

决定冻结的物理量是「落在可活化粒子上的 Fe2O3 有效表面积」`A_act`。在 varBack repeat2 的这次抽样里：

| case（varBack r2） | A_new_act (m²·m⁻³) | 可活化 INP 数 (m⁻³) | 最终冰数 (m⁻³) |
|---|---|---|---|
| χ=0.6 | 1.398e-10 | 543 | 145.6 |
| χ=0.8 | 1.359e-10 | 625 | 155.2 |

χ=0.6 case 的可冻结有效表面积**反而略高于**它自己的 χ=0.8 case，起点几乎相同，曲线自然重叠。repeat1 同样如此（A_act 1.120 vs 1.132 → 108 vs 123）；base1 那次抽样恰好排得开（1.148 vs 1.277，+11% → 108 vs 139）。

### 4. 更深层的两个原因

**(a) 物理上 χ=0.6–0.8 段响应本就趋平。**
highCCN 的 max RH 仅 100.18%。χ≈0.6 时大部分 Fe2O3 已经附着在带足量 NaCl、能活化的粒子上（可活化 INP 数 543 vs 625 m⁻³），再提高 χ 的边际收益很小，真实差距容易被抽样噪声抹平或反转。作为旁证：lowCCN（max RH 100.64%）几乎全活化，两份 PDF 的 lowCCN 列都挤在一起且互相吻合——这与该机制一致。

**(b) `set_chi.py` 实现的 χ 既有偏差又有噪声。**
逐 bin「越过目标即停」、纯成分 bin 返回 NaN 被跳过，导致实现的全局 χ **系统性偏低**且**抽样间散布大**。从 restart.nc 反算实现的全局 χ（NaCl 合并后）：

| χ 目标 | base1 r1 | varBack r1 | varBack r2 |
|-------:|---------:|-----------:|-----------:|
| 0.2 | 0.175 | 0.156 | 0.168 |
| 0.4 | 0.290 | 0.246 | 0.319 |
| 0.6 | 0.401 | 0.445 | 0.501 |
| 0.8 | 0.604 | 0.527 | 0.645 |

图上标注的 χ 是**名义值**；在真实 χ 轴上，"χ=60%" 和 "χ=80%" 两个 case 实际相距比标称近得多（varBack r2：0.50 vs 0.65）。随机种子来自 `time.time()`，**不可复现**。

## 建议

1. **把 χ 初始化纳入不确定性量化。**
   目前 20 个 ensemble 成员共享同一个 `restart.nc`（已验证成员间 t=0 质量逐字节相同），阴影带只含冻结过程的随机性，严重低估中间 χ 的真实不确定度。要么每个成员单独跑一次 set_chi，要么多跑几个 repeat 实现（建议 ≥5）并把 repeat 间散布画出来。

2. **用实现的全局 χ 作横坐标 / 图例**（从 restart.nc 直接算），或把 set_chi 改成对全局 χ 收敛。顺带把随机种子改为由 caseName 派生，保证可复现。

3. **若想单独确认新旧核的净效应**：`base1` 各 case 的 `restart.nc` 都还在，用新二进制从同一 restart 重跑即可得到严格 A/B 对比（预期差别 ≲10%）。

4. **注意 A_ratio 依赖**：本次 A_ratio=0.1 时 INP 粒子 Fe2O3 体积分数高（~0.79），新面积公式（∝ f_Fe^(-1/3) 放大）效应小；若以后跑 A_ratio=0.5/0.9（NaCl 更多、f_Fe 更小），新旧公式差异会显著变大（f_Fe=0.1 时约 2.2×），届时不能再拿旧结果做基线。

## 附：分析所用数据与脚本位置

- 输出根目录：`/data/keeling/a/wenhant2/e/modeldata2/partmc_cases2/drop_ice/{base1,base1_varBack}`
- 相关源码：`src/ice_nucleation.F90`（ABIFM 面积公式、水判据）、`src/run_part.F90`（spec 读取）、`src/env_state.F90`（Murphy–Koop 饱和蒸气压）
- χ 初始化：`aero_init_tools/set_chi.py`、`aero_init_tools/run_setchi.py`
- 后处理 / 绘图：`process_iceGrowth.py`、`BenchPlots.py`
- 关键提交：`66326334`（Update immersion freezing core）、`e7a4f696`（Merge PartMC 2.9.0）
