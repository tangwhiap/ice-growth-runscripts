# iceGrowth 后处理 v2 升级计划

日期：2026-07-21
状态：待批准（未改任何代码）

## 0. 范围

**做：**
1. iceGrowth.nc 增加物种级物理常数（aero_density、aero_kappa、aero_abifm_m、aero_abifm_c、aero_molec_weight）
2. iceGrowth.nc 增加全局属性（provenance：case 参数、PartMC 版本、spec 全文、处理脚本信息、schema 版本）
3. 冰晶移除记录：模型侧打开 `record_removals`，后处理提取 `aero_removed_*` 到 iceGrowth.nc
4. zlib 压缩（实测 146 MB → 11 MB，约 13 倍）
5. 保证 BenchPlots.py 与新旧两种格式都兼容，并且完全不依赖会被删除的 raw 文件（现状已满足，用回归测试锁定）

**不做：**
- **不改任何 PartMC Fortran 源码**——全部改动限于配置文件（run_part.spec）与 Python 脚本
- `aero_mass` 保持完整 (time, species, particles) 布局不变——未来打开凝并/化学等过程后干物质会随时间变化，不能按"干成分只存一次"重构
- 冻结机制归因（immersion vs homogeneous）不做——可从实验设计中区分
- 数据类型不变（float32/int32 保持现状），压缩全部无损

## 1. 已核实的事实基础

| 事实 | 出处 |
|---|---|
| `record_removals yes` 时每个输出文件写 `aero_removed` 维 + `aero_removed_id`(int64) / `aero_removed_action`(int) / `aero_removed_other_id`(int64)，内容为**自上一输出以来**的移除 | src/aero_state.F90:2981-3013 |
| 移除缓冲在每次输出后清零（无跨快照重复） | src/run_part.F90:246,1166,1174 |
| 无移除的区间写 1 条占位记录：id=0, action=AERO_INFO_NONE(0)，必须过滤 | src/aero_state.F90:2993-2996 |
| 动作码：1=DILUTION, 2=COAG, 3=HALVED, 4=WEIGHT, **5=ICE_SHAPE（本 fork 新增）** | src/aero_info.F90:19-30 |
| BenchPlots.py 只读 experiment_config.json 和 iceGrowth*.nc，不读 raw、不读 .dat、无硬编码密度 | BenchPlots.py:588-601, 824-869 |
| `postproc_restart` 完整性判断链：experiment_config_tools.py → `from process_iceGrowth import postprocess_output_status` → `existing_output_is_valid` | experiment_config_tools.py:394 |
| 现有 iceGrowth.nc 未压缩；nccopy -d4 -s 实测 146 MB → 11 MB，1.8 s | 实测 base1_varBack chi=0.0 highCCN repeat1 |
| 非 H2O 物种逐粒子质量当前恰好恒定（验证了删 raw 的安全性，但按"不做"第 1 条仍不重构） | 实测同上 |
| delete_raw_partmc_nc.sh 只删 `freezing_part_0*_00*.nc`，.dat / spec / log / restart.nc / iceGrowth*.nc 均保留 | delete_raw_partmc_nc.sh:109-124 |

## 2. 变更文件总览

| 文件 | 变更 | 性质 |
|---|---|---|
| `settings/run_part.spec` | `record_removals no` → `yes`（1 行） | 影响新 run |
| `process_iceGrowth.py` | schema v2：新变量、全局属性、zlib、移除提取、版本化有效性检查 | 核心 |
| `BenchPlots.py` | **无必需改动**；仅跑回归测试；可选防御性小改见 §3.3 | 验证 |
| `loop_drop_ice_run.sh` | 无必需改动（spec 由 settings/ 拷贝，`comment_for_restart` 不碰 record_removals） | 验证 |
| `delete_raw_partmc_nc.sh` | 无必需改动；若采纳决策点 D1（保留首帧）则加一个 `! -name` 排除 | 可选 |
| `docs/` | 增加 schema v2 变量/属性说明（可由本文件 §3.2 表格充当） | 文档 |

## 3. 变更详情

### 3.1 `settings/run_part.spec`

把现有第 71 行 `record_removals no` 改为：

```
record_removals yes             # whether to record particle removals (yes/no)
```

- **这是配置文件而非源码**：该行现在就存在（值为 no），功能在 fork 中已完整实现（run_part.F90:895 读取、aero_state.F90 写出）。翻转值即可，零源码改动、零重新编译。
- 注意：不能改为"删掉该行、让 yes 成为默认"——PartMC 的 spec 解析是强制顺序读取（spec_file.F90:583，关键字行必须存在），删行会导致 PartMC 启动即报错；要支持"缺省默认值"必须改 run_part.F90 解析逻辑，违反"不改源码"约束，故不采用。
- 只影响之后的新 run；已有 raw 无移除信息，由后处理端优雅降级（§3.2.4）。
- raw 文件体积影响可忽略（每快照几条 int 记录）。
- partial-chi 流程跑两次 PartMC（t_max=0 + restart），两次都会带该开关，无副作用；driver 的 `comment_for_restart` 不触碰此键。

### 3.2 `process_iceGrowth.py`（核心）

#### 3.2.1 Schema v2 新增变量

维度不变：`time, particles, species, modes`；新增维度：`removals`（长度=实际移除数，可为 0）。

| 新变量 | 维度 | 类型 | 来源 | 说明 |
|---|---|---|---|---|
| `aero_density` | (species) | f8 | 首个 raw 文件 | kg/m^3 |
| `aero_kappa` | (species) | f8 | 同上 | 1 |
| `aero_abifm_m` | (species) | f8 | 同上 | ABIFM m |
| `aero_abifm_c` | (species) | f8 | 同上 | ABIFM c |
| `aero_molec_weight` | (species) | f8 | 同上 | kg/mol |
| `removed_time_index` | (removals) | i4 | 各快照 `aero_removed_*` | 记录所属快照的时间下标（0 起），精确 join 键 |
| `removed_time` | (removals) | f4 | 同上 | 快照时间 s（区间终点） |
| `removed_id` | (removals) | i8 | `aero_removed_id` | 与 `particle_ids` 对应 |
| `removed_action` | (removals) | i4 | `aero_removed_action` | 1=dilution 2=coag 3=halved 4=weight 5=ice_shape |
| `removed_other_id` | (removals) | i8 | `aero_removed_other_id` | coag 时为并入粒子 id，否则 0 |

物种常数在 `read_sample_metadata()` 中一次性读入（与现有 aero_species/weight_class 读取同处），随 metadata dict 传给各 ensemble 任务。

被移除粒子的"末状态"（质量、n_conc、frozen、phi）不单独存——其 id 必然出现在对齐后的 `particle_ids` 里，末状态即 `particle_present` 最后为 1 的快照行，离线可精确 join。

#### 3.2.2 Schema v2 全局属性

| 属性 | 来源 |
|---|---|
| `iceGrowth_schema_version = 2` | 常数 |
| `case_name`、`exp_name` | 入参 + experiment_config.json |
| `case_parameters_json`（完整 case 参数 JSON 串）+ 逐项 `param_<name>` | `$OutDir/experiment_config.json` 中对应 case 条目 |
| `run_options_json`（n_ensemble、n_part、isbin、isSRJD、modes_pattern） | 同上 |
| `ensemble_name` | 文件名解析（现有 `parse_partmc_file_name`） |
| `partmc_source`、`partmc_uuid`、`partmc_history` | 首个 raw 文件全局属性 |
| `run_part_spec_text`（spec 全文，~2 KB） | case 目录 `run_part.spec`（注意：driver 改写后的最终状态；partial-chi case 为 restart 配置——如实记录即可） |
| `removals_recorded`（0/1） | 首个 raw 文件是否含 `aero_removed_id` |
| `n_raw_files`、`raw_time_index_range` | ensemble 文件列表 |
| `processing_script`、`processing_script_version`、`processing_time_utc`、`processing_hostname` | 处理端；脚本内新增 `__version__` 常量 |
| `compression`（如 `zlib complevel=4 shuffle`） | 常数 |

容错：case 不在 config JSON 中（如 `out_` 前缀旧目录）→ 打 warning，相关属性写 `"unknown"`，不中断。

同时给**所有**变量（含既有变量）补 `units` / `long_name` 属性：time(s)、temperature(K)、pressure(Pa)、RH(1, w.r.t. liquid water)、IWC/LWC(kg/m^3)、n_conc(m^-3)、Dp(m, 含水/冰球等体积直径)、phi(1)、ice_density(kg/m^3)、aero_mass(kg)、frozen(1)、particle_present(1)、aero_particle_modes(weight class id)。

#### 3.2.3 zlib 压缩

`netcdf_out()` 中所有 `createVariable` 加 `zlib = True, complevel = 4, shuffle = True`（标量与小坐标变量加不加均可，统一加保持简洁）。chunk 采用 netCDF4 默认自动分块（BenchPlots 整块读取，无需定制）。dtype 一律不变。预期单 ensemble 文件 ~146 MB → ~10-15 MB。

#### 3.2.4 移除记录提取（读端）

- `read_time_file()`：`aero_removed_id` 存在则读三个变量，否则返回空数组（旧 raw / 未开开关的兼容路径）。**不**把 `aero_removed_*` 加入 `REQUIRED_TIME_VARIABLES`。
- `process_ensemble_files()`：逐快照过滤占位记录（`id == 0`，即 action==AERO_INFO_NONE），拼接为移除日志，附 `removed_time_index`/`removed_time`。
- 首快照（t=0）无前置区间，天然为空。
- `removals` 维长度为 0 时照常建维建变量（netCDF4 允许；xarray 读取正常）。

#### 3.2.5 版本化有效性检查（兼容性关键）

```
REQUIRED_OUTPUT_VARIABLES_V1 = <现有 18 个变量，冻结不动>
SCHEMA_V2_EXTRA_VARIABLES = [aero_density, aero_kappa, aero_abifm_m,
                             aero_abifm_c, aero_molec_weight,
                             removed_time_index, removed_time, removed_id,
                             removed_action, removed_other_id]
```

`existing_output_is_valid()` 新逻辑：
1. 读全局属性 `iceGrowth_schema_version`；
2. 无该属性 → 按 v1 校验（现有变量集 + time/particles 维非空）→ **有效**（旧文件宽限，避免 postproc_restart 对已删 raw 的旧 case 触发重处理）；
3. `== 2` → 校验 v1 集 + v2 新变量集；`removals` 维**不要求非空**（0 移除合法）；
4. 想把 raw 仍在的旧 case 升到 v2：走现有 `PROCESS_OVERWRITE=1` + `postproc` 模式，不新增机制。

`postprocess_output_status()`、`expected_postprocess_outputs()` 逻辑不变，自动继承。

### 3.3 `BenchPlots.py`

**结论：无必需改动。** 依据（已核实）：
- 数据入口仅 `experiment_config.json` + `case_dir/iceGrowth*.nc`，raw 删除后不受影响；
- 新增变量/维度/属性对 `xr.open_dataset` 只是多余条目，`compute_exp_file()` 按名取用不受干扰；
- zlib 压缩对读取透明；
- v1/v2 混合实验目录（旧实验 v1、新实验 v2）按 case 逐文件读取，天然兼容。

随本次一起做的仅限（均为防御性，可裁剪）：
- **B1（建议）**：`compute_exp_file()` 开头对必需变量做一次显式存在性断言，缺失时报出文件路径与变量名（当前缺失会以 AttributeError 形式深埋在栈里）；
- **B2（可选）**：若文件带 `case_name` 全局属性，与 CASE_LOOKUP 命中的 case 名做一致性 assert（防止手工挪动文件后张冠李戴）。

回归测试见 §5，测试通过即视为"BenchPlots 改动完成"。

### 3.4 大实验"跑完即删"工作流（本次仅铺垫，不实现自动化）

本次升级后，安全删除的判据链已经齐备：

```
per-case: run.log 有 PARTMC_CASE_SUCCESS
       && process.log 有 POSTPROCESS_SUCCESS
       && postprocess_output_status(...)["complete"] == True（schema v2）
       → 可删该 case 的 freezing_part_0*_00*.nc
```

后续若要在 `loop_drop_ice_run.sh` 集成每 case 自动清理（如 `CLEANUP_RAW_AFTER_POSTPROC=1`），在上述闸门后复用 delete_raw_partmc_nc.sh 的文件匹配模式即可，属独立小改动，见决策点 D2。

## 4. 兼容性矩阵

| 场景 | 行为 |
|---|---|
| 旧 v1 iceGrowth.nc + raw 已删 + `postproc_restart` | 判定完整，不触发重处理（§3.2.5 宽限） |
| 旧 v1 iceGrowth.nc + raw 尚在 + 想升 v2 | `PROCESS_OVERWRITE=1` 显式重跑 |
| 新 run（record_removals yes）→ v2 | 完整移除日志 |
| 旧 raw（无 aero_removed_*）→ v2 重处理 | `removals_recorded=0`，removals 维为空，其余 v2 特性齐全 |
| BenchPlots 读 v1/v2 混合 | 无感 |
| 完整性校验遇 0 移除文件 | 合法（removals 维不要求非空） |

## 5. 测试与验收清单

前置：选一个 raw 尚在的现有 case（如 base1_varBack 的 chi=0.0 highCCN repeat1）。

1. **数值回归（后处理）**：`PROCESS_OVERWRITE=1` 重跑该 case → 对比新旧文件：
   - v1 共有变量逐一 `np.array_equal`（NaN 感知）位级一致；
   - v2 新变量存在、物种常数与 raw 首文件一致、全局属性齐全；
   - 文件体积缩至 ~1/10 量级。
2. **BenchPlots 回归**：对同一 plot_list 条目（如 `--display_param BackType --n_repeat 2 --A_ratio 0.1`）在升级前后各跑一次 → PDF 正常生成、日志无新 warning、抽取关键数值（ff_INP 终值、ice_numconc 峰值）一致。
3. **混合 schema 回归**：目录中同时存在 v1 case 与 v2 case 时 BenchPlots 正常出图。
4. **postproc_restart 安全性**：对 v1 文件齐全、raw 已删的实验跑 `emit-incomplete-postprocess-case-records` → 输出为空（不要求重处理）。
5. **移除记录端到端**：小规模新 run（n_part 小、t_max 短、n_ensemble 1、record_removals yes）→ raw 含 `aero_removed_*` → iceGrowth.nc 的 removals 变量正确（含 0 移除的占位过滤）。
6. **删除演练**：对测试 case 跑 delete_raw_partmc_nc.sh 预览+execute → 之后 BenchPlots 与 `postproc_restart` 均正常（验证"完全独立于 raw"）。
7. **DRY_RUN=1 全流程冒烟**：driver 各 RunMode 走通。

## 6. 上线顺序

1. 改 `process_iceGrowth.py`（§3.2）+ BenchPlots B1 → 跑测试 1-4；
2. 改 `settings/run_part.spec`（§3.1）→ 跑测试 5；
3. 测试 6-7；
4. 之后的新实验默认产出 v2；旧实验保持 v1 不动（或按需 D3 迁移）。

## 7. 待拍板决策点

| # | 决策 | 默认建议 |
|---|---|---|
| D1 | 删 raw 时是否每 case 保留首帧 `freezing_part_*_00000001.nc`（~600 KB/case 的元数据保险） | 建议保留；delete 脚本加一个排除模式 |
| D2 | 是否在 driver 集成每 case"后处理成功即删 raw"自动化（大实验存储刚需） | 建议随后做，独立小 PR |
| D3 | 旧实验（如 base1_varBack，raw 12 GB/case 尚在）是否批量 OVERWRITE 重后处理为 v2 后删 raw（预计回收 ~TB 级） | 建议做，放在 v2 稳定运行一段时间后 |
| ~~D4~~ | ~~模型侧 `aero_removed_action` description 文案补动作码 5~~ | **已放弃**（涉及源码，纯注释性质；iceGrowth.nc 的 `removed_action` 自带完整 description 属性覆盖 1–5 含义，无信息损失） |

## 8. 预期收益

- 单 ensemble 文件 ~146 MB → ~10-15 MB；单 case（20 ensembles）2.9 GB → ~0.2-0.3 GB
- raw 删除后 iceGrowth.nc 完全自洽：物种常数、case 参数、spec 全文、PartMC 版本/UUID 全部内嵌
- 冰量收支可闭合：ICE_SHAPE 移除逐条可查（id + 时间 + 末状态 join）
- 旧数据零风险：v1 文件永久宽限，BenchPlots 双格式兼容
