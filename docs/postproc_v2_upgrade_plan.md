# iceGrowth 后处理 v2 + 逐 case 绑定流水线（run→postproc→删 raw）升级计划

日期：2026-07-22（版本 2，整合逐 case 绑定与 delete_raw 工作流）
状态：**已实施并通过全部测试**（2026-07-22；决策点采用 D1=保留首帧、D5=不加逃生开关）

实施与计划的偏差（实施中发现）：
1. 物种常数分组调整（§3.2.1）：当前 PartMC build（合并 2.9.0 后）的 raw 输出用
   `ins_species/ins_scheme/ins_parameter_1..5`（ins_entry 维，对应 INS.dat 行）取代了旧的
   `aero_abifm_m/c`。因此 v2 必需常数为 aero_density/aero_kappa/aero_molec_weight 三项
   （进有效性校验）；aero_abifm_m/c 与 ins_* 表为可选嵌入（raw 里有则抄，不进校验），
   新旧两代 raw 均兼容。
2. 新增修复：BenchPlots 的数据根目录原先写死为 drop_ice/<ExpName>，驱动的 OutDir 覆盖
   会使 plot 阶段找不到数据。现 BenchPlots 支持 EXPERIMENT_CONFIG_PATH 环境变量（并由
   其父目录推导 OutDir），驱动 plot 阶段自动传入 "$OutDir/experiment_config.json"。
3. 手动脚本 delete_raw_partmc_nc.sh 同步加入首帧排除（D1），删除改用 find -delete
   字面量模式。

## 0. 范围

**做：**
1. iceGrowth.nc 增加物种级物理常数（aero_density、aero_kappa、aero_abifm_m、aero_abifm_c、aero_molec_weight）
2. iceGrowth.nc 增加全局属性（provenance：case 参数、PartMC 版本、spec 全文、处理脚本信息、schema 版本）
3. 冰晶移除记录：spec 打开 `record_removals`，后处理提取 `aero_removed_*`
4. zlib 压缩（实测 146 MB → 11 MB，约 13 倍）
5. **逐 case 绑定流水线**：一个 case 跑完 PartMC 立即做该 case 的 postproc；`delete_raw` 开启时验证通过后立即安全删除该 case 的 raw
6. **`delete_raw` 配置参数**：仅在 initial 模式由 shell 参数生效，随即写入 experiment_config.json 的 run_options；后续所有模式一律从 JSON 读取
7. **restart 状态机**：按 case 实际状态（未跑完 / 跑完未后处理 / 后处理完 raw 未删净 / 全部完成）分别处理
8. **模式门禁**：JSON 中 delete_raw=true 时，`postproc` 与 `postproc_restart` 模式直接报错
9. **完整性判断与 raw 解耦**（修复现有缺陷，见 §1 事实 F8）：期望输出由 config 的 n_ensemble 推导，不再依赖 raw 文件列举
10. 保证 BenchPlots.py 与新旧格式兼容，且完全不依赖 raw（现状已满足，回归测试锁定）

**不做：**
- **不改任何 PartMC Fortran 源码**——全部改动限于配置文件（run_part.spec）与 shell/Python 脚本
- `aero_mass` 保持完整 (time, species, particles) 布局不变——未来打开凝并/化学等过程后干物质会随时间变化
- 冻结机制归因不做
- 数据类型不变（float32/int32），压缩全部无损
- 删除操作**绝不使用** `rm -rf ${VAR}` / `rm -rf *` 类变量展开或裸通配删除

## 1. 已核实的事实基础

| # | 事实 | 出处 |
|---|---|---|
| F1 | `record_removals yes` 时每个输出文件写 `aero_removed` 维 + `aero_removed_id/action/other_id`，内容为自上一输出以来的移除；每次输出后缓冲清零；零移除写 1 条 id=0/action=0 占位 | src/aero_state.F90:2981-3013, src/run_part.F90:246 |
| F2 | 动作码：1=DILUTION, 2=COAG, 3=HALVED, 4=WEIGHT, **5=ICE_SHAPE（fork 新增）** | src/aero_info.F90:19-30 |
| F3 | `record_removals no` 行已存在于 spec（settings 第 71 行）；翻转为 yes 零源码改动。spec 解析为强制顺序读取，删行会报错，"缺省默认 yes"反而需要改源码，不采用 | settings/run_part.spec:71, src/run_part.F90:895, src/spec_file.F90:583 |
| F4 | BenchPlots.py 只读 experiment_config.json 和 iceGrowth*.nc，不读 raw、不读 .dat、无硬编码密度 | BenchPlots.py:588-601, 824-869 |
| F5 | raw 文件名模式固定：`freezing_part_%04d_%08d.nc`（ensemble 号 0001..n_ensemble，时间序号 8 位）；观测与 n_ensemble=20 的 iceGrowth_0001..0020 一致 | 实测 base1_varBack |
| F6 | delete_raw_partmc_nc.sh 的安全删除模式：realpath 包含性校验 + 跳过符号链接 + `cd` 进 case 目录后对**字面量** glob `freezing_part_0*_00*.nc` 执行 `/bin/rm -f --` | delete_raw_partmc_nc.sh:74-124 |
| F7 | 现驱动流程：initial = 全部 run（Ncore 并行）→ 全部 postproc → plot，三段串行；run 成功标记 `PARTMC_CASE_SUCCESS`（run.log），postproc 成功标记 `POSTPROCESS_SUCCESS`（process.log） | loop_drop_ice_run.sh:992-1024, 703, 574 |
| F8 | **缺陷**：`expected_postprocess_outputs()` 通过列举 raw 文件推断期望输出，raw 删除后抛 FileNotFoundError → `postprocess_output_status` 把 postproc 已完成的 case 误判为不完整；restart 的全量 postproc 阶段在已删 raw 的 case 上会直接失败 | process_iceGrowth.py:405-416, 419-427 |
| F9 | run_options 的读回机制已存在：restart/param_update 经 `emit-run-options` 从 JSON 恢复 n_ensemble/n_part/isbin/isSRJD/modes_pattern，shell 参数被覆盖——`delete_raw` 完全复用此模式 | loop_drop_ice_run.sh:296-322 |
| F10 | 后处理跳过逻辑已存在：`process_and_write_ensemble` 对已有效的输出文件跳过（除非 PROCESS_OVERWRITE=1），postproc 天然可断点续跑 | process_iceGrowth.py:455-463 |
| F11 | 现有 iceGrowth.nc 未压缩；nccopy -d4 -s 实测 146 MB → 11 MB | 实测 |
| F12 | 只删 `freezing_part_0*_00*.nc` 时自动保留：iceGrowth*.nc、全部 .dat、run_part.spec、profile 文件、run.log/process.log、restart.nc | 文件名不匹配该模式 |

## 2. 变更文件总览

| 文件 | 变更 | 性质 |
|---|---|---|
| `settings/run_part.spec` | 第 71 行 `record_removals no` → `yes` | 配置，1 行 |
| `process_iceGrowth.py` | schema v2（新变量/属性/zlib/移除提取）+ **期望输出与 raw 解耦（F8 修复）** + `--verify` 子命令 + 陈旧 .tmp 清理 | 核心 |
| `experiment_config_tools.py` | run_options 增加 `delete_raw`（写入/读回/param_update 保留）+ 新命令 `emit-case-pipeline-states` | 核心 |
| `loop_drop_ice_run.sh` | 逐 case 流水线架构 + restart 状态机 + 模式门禁 + 安全删除函数 | 核心 |
| `BenchPlots.py` | 无必需改动；仅加变量缺失显式断言（B1）；回归测试锁定 | 验证 |
| `delete_raw_partmc_nc.sh` | 保留为独立手动工具（旧实验、delete_raw=false 实验事后清理用），不改动（除非 D1 采纳则加首帧排除） | 不变 |

## 3. 变更详情

### 3.1 `settings/run_part.spec`

把现有第 71 行 `record_removals no` 改为：

```
record_removals yes             # whether to record particle removals (yes/no)
```

- **配置文件而非源码**：功能在 fork 中已完整实现，翻转值即可，零编译。
- 不能"删行走默认值"：spec 解析强制顺序读取，删行报错；要支持缺省需改 run_part.F90，违反不改源码约束。
- 只影响新 run；旧 raw 无移除信息由后处理端优雅降级（§3.2.4）。
- partial-chi 双段运行均带该开关；`comment_for_restart` 不触碰此键。

### 3.2 `process_iceGrowth.py`

#### 3.2.1 Schema v2 新增变量

维度不变：`time, particles, species, modes`；新增维度：`removals`（长度=实际移除数，可为 0）。

| 新变量 | 维度 | 类型 | 来源 | 说明 |
|---|---|---|---|---|
| `aero_density` | (species) | f8 | 首个 raw 文件 | kg/m^3 |
| `aero_kappa` | (species) | f8 | 同上 | 1 |
| `aero_abifm_m` | (species) | f8 | 同上 | ABIFM m |
| `aero_abifm_c` | (species) | f8 | 同上 | ABIFM c |
| `aero_molec_weight` | (species) | f8 | 同上 | kg/mol |
| `removed_time_index` | (removals) | i4 | 各快照 `aero_removed_*` | 所属快照时间下标（0 起），精确 join 键 |
| `removed_time` | (removals) | f4 | 同上 | 快照时间 s（区间终点） |
| `removed_id` | (removals) | i8 | `aero_removed_id` | 与 `particle_ids` 对应 |
| `removed_action` | (removals) | i4 | `aero_removed_action` | description 属性写全 1=dilution 2=coag 3=halved 4=weight 5=ice_shape |
| `removed_other_id` | (removals) | i8 | `aero_removed_other_id` | coag 时为并入粒子 id，否则 0 |

物种常数在 `read_sample_metadata()` 一次性读入。被移除粒子的末状态不重复存——`removed_id` 与 `particle_ids` join，取 `particle_present` 最后为 1 的快照行即可。

#### 3.2.2 Schema v2 全局属性

`iceGrowth_schema_version=2`、`case_name`、`exp_name`、`case_parameters_json`（+逐项 `param_<name>`）、`run_options_json`（含 delete_raw）、`ensemble_name`、`partmc_source/uuid/history`（首个 raw 文件）、`run_part_spec_text`（spec 全文）、`removals_recorded`(0/1)、`n_raw_files`、`raw_time_index_range`、`processing_script/_version/_time_utc/_hostname`、`compression`。所有变量（含既有）补 `units`/`long_name`。case 不在 config JSON 时警告并写 "unknown"，不中断。

#### 3.2.3 zlib 压缩

全部 `createVariable` 加 `zlib=True, complevel=4, shuffle=True`；chunk 用默认；dtype 一律不变。预期单 ensemble ~146 MB → ~10-15 MB。

#### 3.2.4 移除记录提取

`read_time_file()` 条件读取 `aero_removed_*`（缺失→空，**不**加入 REQUIRED_TIME_VARIABLES）；逐快照过滤占位记录（id==0）后拼接，附 time_index/time。`removals` 维长度 0 合法。

#### 3.2.5 版本化有效性检查

- `REQUIRED_OUTPUT_VARIABLES_V1` = 现有 18 个变量，冻结不动。
- `existing_output_is_valid()`：无 `iceGrowth_schema_version` 属性 → 按 v1 校验并可判有效（旧文件宽限）；`==2` → 加验 v2 新变量；`removals` 维不要求非空。
- 旧文件升 v2：raw 尚在时走 `PROCESS_OVERWRITE=1` + postproc 模式，不新增机制。

#### 3.2.6 期望输出与 raw 解耦（F8 修复，删除工作流的地基）

- `expected_postprocess_outputs(caseName, OutDir)` 改为**优先从 `$OutDir/experiment_config.json` 的 `run_options.n_ensemble` 推导**：n_ensemble==1 → 期望 `iceGrowth.nc`；否则期望 `iceGrowth_0001..%04d(n_ensemble).nc`。config 不可用时才回退到现行 raw 列举（保持独立调用兼容）。
- `postprocess_output_status()` 因此在 raw 已删时也能正确判定"完整"。
- `main()` 处理逻辑增加：
  - raw 完全缺失但全部期望输出有效 → 打印说明并 exit 0（幂等）；
  - raw 完全缺失且输出不完整 → 明确报错"raw 已删且 postproc 不完整，需 restart 重跑"；
  - raw ensemble 数 < n_ensemble（部分缺失）且输出不完整 → 报错（防止悄悄产出少于预期的输出）。
- 新增 `--verify` 调用方式：`python process_iceGrowth.py --verify CASE OUT_DIR`，全部期望输出有效时 exit 0，否则非 0 并打印原因。作为删除前的最终闸门，与判定逻辑同源。
- postproc 启动时清理本 case 目录残留的 `iceGrowth*.nc.tmp.*`（上次中断的孤儿临时文件）。

### 3.3 `experiment_config_tools.py`

1. **`delete_raw` 进 run_options**：
   - initial：`emit-initial-case-records` 增加 delete_raw 位置参数（T/F），写入 config 的 `run_options.delete_raw`（布尔）。
   - `emit-run-options` 输出增加 `delete_raw` 行（旧 config 无此键 → 输出 F，默认不删，向后兼容）。
   - `sync-config-cases`（param_update）保留 run_options 原值不动。
2. **新命令 `emit-case-pipeline-states CONFIG OUT_DIR`**：对 config 中每个 case 输出 `caseName\tstate\t<原 record 字段>`，state ∈ {RUN_INCOMPLETE, POSTPROC_INCOMPLETE, RAW_REMAINING, DONE}，判定规则见 §3.4.2 状态机（复用 run.log 成功标记检查 + `postprocess_output_status` + raw 文件计数）。
3. schema_version 保持 1（新增可选键不破坏 BenchPlots 的版本检查与旧 JSON 读取）。

### 3.4 `loop_drop_ice_run.sh`（架构性变更）

#### 3.4.1 逐 case 绑定流水线

新函数 `run_case_pipeline`（取代"全 run → 全 postproc"两段式）：

```
run_case_pipeline:
  1. run_case            （现有逻辑，成功标记 PARTMC_CASE_SUCCESS）
  2. postprocess_case    （现有逻辑，成功标记 POSTPROCESS_SUCCESS）
  3. verify              （python process_iceGrowth.py --verify …，exit 0 才继续）
  4. delete_case_raw     （仅 delete_raw=true；见 3.4.3）
任一步失败 → 流水线中止，后续步骤不执行，失败原因落对应 log
```

- 并行单元从"单个 run"变为"整条流水线"：`queue_or_run_case` 系列改为 `queue_or_run_pipeline`，Ncore 限制并发流水线数（复用现有 `&` + `wait -n` 机制）。
- **存储峰值从 `case 总数 × ~12 GB` 降为 `≈ Ncore × 12 GB`**（delete_raw=true 时）。
- 注意资源画像变化：最坏情况 Ncore 个 postproc 同时运行（内存、PROCESS_ENSEMBLE_CORES 叠乘），在计划头部与 usage 说明中标注。
- plot 阶段不变：所有流水线结束后统一执行（依赖全部 case 的 post 数据）。
- delete_raw=false 时流水线同样绑定执行（run→postproc），只是没有第 3.5/4 步的删除——满足"不删 raw 也要绑定运行"。

#### 3.4.2 restart 状态机（param_update 的重跑候选同规则）

每个 case 由 `emit-case-pipeline-states` 判定（全部基于文件系统 + JSON，无内存状态，天然幂等可断点续跑）：

| 状态 | 判定条件 | delete_raw=true 动作 | delete_raw=false 动作 |
|---|---|---|---|
| RUN_INCOMPLETE | run.log 缺失或无 PARTMC_CASE_SUCCESS；**或** raw ensemble 数 < n_ensemble 且 postproc 不完整（半删+未后处理的不可恢复态） | 删整个 case 目录（现有 `safe_delete_case_dir`）→ 完整流水线 run→postproc→verify→删 raw | 同左但不删 raw |
| POSTPROC_INCOMPLETE | run 成功 + postproc 输出不完整（raw 齐全） | postproc（F10 跳过已完成 ensemble）→ verify → 删 raw | postproc → verify |
| RAW_REMAINING | postproc 输出全部有效 + case 目录仍有 `freezing_part_0*_00*.nc` | 仅执行删 raw | 无动作（raw 保留是预期） |
| DONE | postproc 输出全部有效 + 无 raw 匹配文件 | 忽略 | 忽略 |

- 状态判定发生在调度时刻，动作在各自流水线内执行，Ncore 并发。
- crash 安全不变量：**删除永远是最后一步且必须先过 verify**——任意时刻中断，重跑 restart 都能从状态表落到正确分支，不存在丢数据路径。

#### 3.4.3 安全删除函数 `delete_case_raw`

参照 delete_raw_partmc_nc.sh（F6），规则：

1. `resolve_case_dir` 取绝对路径；校验：是目录、非符号链接、`realpath` 严格位于 `realpath "$OutDir"` 之下、目录名与 caseName 一致——任一不满足即报错退出，绝不删除；
2. 删除命令**不含任何变量展开的目标**：`cd` 进已校验目录后，用 `find . -maxdepth 1 -type f -name 'freezing_part_0*_00*.nc' -delete`（模式为字面量；若采纳 D1 再加 `! -name 'freezing_part_*_00000001.nc'`）；
3. 删除前后各统计一次匹配数，写入该 case 的 `cleanup.log`（删除清单、数量、时间戳）；删除后匹配数必须为 0，否则按失败处理；
4. `DRY_RUN=1` 时仅打印将删除的文件清单；
5. 明确保留（因不匹配模式而天然不动，见 F12）：iceGrowth*.nc、.dat、spec、profile、log、restart.nc。

#### 3.4.4 `delete_raw` 参数流转与模式门禁

- 顶部参数区新增 `delete_raw=${delete_raw:-F}`，与 isbin/isSRJD 并列，注释注明"仅 initial 模式生效，随后以 JSON 记录为准"。
- initial：值传给 `emit-initial-case-records` 写入 JSON。
- restart / param_update：`load_run_options_from_config` 读回 `delete_raw`，覆盖 shell 值（复用 F9 机制）。
- **postproc / postproc_restart：main() 先经 `emit-run-options` 读 JSON**（这两个模式此前不读 run_options，需补上），若 delete_raw=true → 立即报错退出：
  `ERROR: run_options.delete_raw=true in experiment_config.json; postproc/postproc_restart are disabled because raw files are deleted after per-case postprocess. Use RunMode=restart instead.`
  无覆盖开关（按需求硬错）。delete_raw=false 时两模式行为完全不变（受益于 §3.2.6，raw 已被手动删过的 case 也能正确判完整）。
- plot_only：不受门禁影响。
- `print_run_header` 打印 delete_raw 生效值与来源（shell/JSON）。

#### 3.4.5 语义说明（写入脚本头部注释）

- delete_raw=true 的实验：postproc 代码更新**无法**重跑旧 case（raw 已删）；postproc 中断一律由 restart 状态机接管。此为有意设计。
- delete_raw=false 的实验：postproc/postproc_restart 保持现有"统一重后处理/补漏"用途。

### 3.5 `BenchPlots.py`

**无必需改动**（F4：数据入口仅 config JSON + iceGrowth*.nc，raw 删除不影响；新变量/属性/zlib 对 xarray 透明；v1/v2 混合目录逐文件兼容）。随本次仅做：
- B1（建议）：`compute_exp_file()` 开头对必需变量做显式存在性断言，缺失时报文件路径与变量名。
- B2（可选）：文件带 `case_name` 全局属性时与 CASE_LOOKUP 命中名做一致性 assert。

## 4. 兼容性矩阵

| 场景 | 行为 |
|---|---|
| 旧 config（无 delete_raw 键） | 读为 false；initial 之外模式行为与今天一致（仅执行顺序变为绑定式） |
| 旧 v1 iceGrowth.nc + raw 已删 + postproc_restart（delete_raw=false 实验） | §3.2.6 后判定完整，不再误判/报错（同时修复 F8 现存 bug） |
| 旧 v1 + raw 尚在 + 想升 v2 | `PROCESS_OVERWRITE=1` + postproc 显式重跑 |
| delete_raw=true + postproc / postproc_restart | 硬错误 + 指引用 restart |
| delete_raw=true + restart，各中断点 | 状态机四分支覆盖（含"半删 raw + postproc 不完整"→整 case 重跑） |
| 新 run（record_removals yes）→ v2 | 完整移除日志 |
| 旧 raw（无 aero_removed_*）→ v2 重处理 | removals_recorded=0，removals 维空 |
| BenchPlots 读 v1/v2 混合、raw 已删 | 无感 |

## 5. 测试与验收清单

前置：选 raw 尚在的现有 case（base1_varBack chi=0.0 highCCN repeat1）。

1. **数值回归**：`PROCESS_OVERWRITE=1` 重跑 → v1 共有变量位级一致（NaN 感知）；v2 新变量/属性齐全；体积 ~1/10。
2. **BenchPlots 回归**：同一 plot 条目升级前后数值一致（ff_INP 终值、ice_numconc 峰值）；v1/v2 混合目录正常。
3. **F8 修复验证**：postproc 完整 + raw 已删的 case → `postprocess_output_status` 判完整；`emit-incomplete-postprocess-case-records` 不选中；`--verify` exit 0。
4. **移除记录端到端**：小规模新 run（record_removals yes）→ iceGrowth removals 变量正确（含 0 移除占位过滤）。
5. **流水线冒烟（delete_raw=F）**：小实验 initial → 每 case 依次 run→postproc；raw 保留；postproc/postproc_restart 可用。
6. **流水线冒烟（delete_raw=T）**：小实验 initial → 每 case run→postproc→verify→raw 消失、iceGrowth/.dat/spec/log/restart.nc 保留、cleanup.log 记录正确；postproc/postproc_restart 报门禁错误；plot 正常。
7. **状态机注入测试（delete_raw=T，逐一人为构造后跑 restart）**：
   a. 删 run.log 成功标记 → 整 case 重跑并删 raw；
   b. 删一个 iceGrowth_00XX.nc → 仅补 postproc 后删 raw（F10 跳过其余 ensemble）；
   c. 手动留几个 raw 文件（模拟删除中断）→ 仅续删，post 数据不动；
   d. 全完成 case → 忽略（日志确认零动作）；
   e. 删一半 raw 且删一个 iceGrowth → 判 RUN_INCOMPLETE，整 case 重跑。
8. **删除安全测试**：`DRY_RUN=1` 清单正确；符号链接 case 目录被拒；realpath 越界（构造 OutDir 外链接）被拒。
9. **param_update 回归**：加参数组合 → 新 case 走完整流水线，老 case 不动；JSON 中 delete_raw 被保留。
10. **并发**：Ncore>1 下多流水线并行，失败一条不影响其余，汇总计数正确。
11. **DRY_RUN=1 全模式冒烟**。

## 6. 上线顺序

1. `process_iceGrowth.py`：schema v2 + F8 解耦 + `--verify`（§3.2）→ 测试 1-4；
2. `experiment_config_tools.py`：delete_raw + emit-case-pipeline-states（§3.3）；
3. `loop_drop_ice_run.sh`：流水线 + 状态机 + 门禁 + 安全删除（§3.4）→ 测试 5-11；
4. `settings/run_part.spec` 翻转 record_removals（§3.1）；
5. BenchPlots B1 + 测试 2；
6. 新大型实验以 `delete_raw=T` 起跑；旧实验维持 v1（或按 D3 迁移）。

## 7. 待拍板决策点

| # | 决策 | 默认建议 |
|---|---|---|
| D1 | 删 raw 时是否每 case 保留首帧 `freezing_part_*_00000001.nc`（~600 KB/case 元数据保险） | 建议保留；删除模式加一个字面量 `! -name` 排除 |
| ~~D2~~ | ~~跑完即删自动化~~ | **已并入本计划**（§3.4），不再是独立决策 |
| D3 | 旧实验（base1_varBack raw ~12 GB/case 尚在）是否批量 OVERWRITE 重后处理为 v2 后用手动脚本删 raw（回收 ~TB 级） | 建议做，放在 v2 稳定后 |
| ~~D4~~ | ~~模型侧 description 文案~~ | **已放弃**（涉及源码；`removed_action` 自带完整 description，无信息损失） |
| D5 | delete_raw=true 时 postproc 门禁是否需要一个显式逃生开关（如 `FORCE_POSTPROC=1`，仅当 raw 尚在时可用） | 默认不加（按需求硬错）；若首个大实验运行中发现需要再议 |

## 8. 预期收益

- 存储峰值：`case 总数 × ~12 GB` → `≈ Ncore × 12 GB`（delete_raw=true），大型扫参实验不再受 raw 总量限制
- 单 case 落盘：raw 12 GB + post 2.9 GB → 仅 post ~0.2-0.3 GB（zlib 后）
- raw 删除后 iceGrowth.nc 完全自洽（物种常数、case 参数、spec 全文、PartMC 版本/UUID 内嵌）
- 冰量收支可闭合（ICE_SHAPE 移除逐条可查）
- 任意中断点可由 restart 状态机无损恢复；删除路径无变量展开、有 realpath 围栏与 DRY_RUN 演练
