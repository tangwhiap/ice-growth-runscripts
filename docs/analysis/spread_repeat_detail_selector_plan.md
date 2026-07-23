# 修改计划:repeat 模式下 spread 恒为全部、`--n_repeat` 改为详情页 repeat 选择器

## Context / 动机

现状:`--spread_mode repeat` 下,`--n_repeat N` 会把跨 repeat 的池**限定成单个 repeat**,导致阴影带塌缩为零宽(std of 1 point = 0),失去 repeat 模式的意义。用户实际需求是两件本应分开的事被一个旗标兼任了:

- **spread / 汇总**(均值线 + 带):应**永远**用全部 repeat。
- **单实现详情页**("后面的"粒子分辨页):默认看 repeat1,但有时想看 repeat7。

## 已确认的页面数据来源(决定改动范围)

| 页 | 绘制函数 | 现在的数据来源 | 新设计 |
|---|---|---|---|
| 汇总时序(T/RH、number conc + 带) | `draw_TSs` | `add_repeat_timeseries_spread`,跨全部 repeat 均值 | 不变(恒全部) |
| INP bins / bins / phi-Dp maps | `draw_INP_bins_species` / `draw_bins` / `draw_phi_Dp_maps` | `compute_bin_stats(all_outputs)`,全部 repeat 池化 | 不变(恒全部) |
| Final frozen INP scatter + Multi-ensemble summary | `draw_multi_particle_scatter_grid` / `draw_multi_ensemble_particle_summary`,只读 `output["multi_particle_summary"]` = `compute_multi_particle_summary(all_outputs)` | **全部 repeat 池化**(总体分布图) | 不变(恒全部) |
| **粒子分辨详情页**(chi_species_ratio、droplet/ice_Dp/phi 曲线,成员 0001) | `load_particle_experiments` → `compute_particle_exp`,读 `particle_file_maps` | 锁死在**第一个 pooled repeat**的成员文件 | **跟随 `--n_repeat`(默认 config 首个 repeat)** |

结论:只有最后一类(单实现详情页)需要引入 repeat 选择;其余全部保持"恒全部 repeat"。

## 设计决策(已定)

- **接口**:repeat 模式下,`--n_repeat N` 重新定义为"详情页用哪个 repeat"(默认 = config 里第一个 repeat)。spread 恒为全部 repeat,不再受 `--n_repeat` 影响。
- ensemble 模式下 `--n_repeat` 语义**不变**(仍把整张图钉在该 repeat)。
- 中间的散点/summary 页保持全 repeat 池化(它们是聚合视图)。

## 具体改动(全部在 `BenchPlots.py`)

### 1. 新增全局 `DETAIL_REPEAT`
在 `POOLED_REPEAT_VALUES` 旁(~第 60 行)加:
```python
DETAIL_REPEAT = None  # repeat mode: which repeat feeds the particle-resolved detail pages
```

### 2. `configure_experiments`(~第 468–498 行)改 n_repeat 分支
把现在"把 `--n_repeat` 变成单元素池"的逻辑,改成"池恒为全部 + 记录详情 repeat":
```python
if name == "n_repeat" and SPREAD_MODE == "repeat":
    POOLED_REPEAT_VALUES = [str(v) for v in values]          # 恒为全部 repeat
    DETAIL_REPEAT = str(FIXED_PARAM_VALUES.get("n_repeat", values[0]))  # --n_repeat 或首个
    if DETAIL_REPEAT not in [str(v) for v in values]:
        raise ValueError(
            "detail repeat %s not in config n_repeat values %s; "
            "use --n_repeat with one of them." % (DETAIL_REPEAT, list(values)))
    continue   # 不进入 FIXED_PARAM_SELECTION
```
(记得在 `global` 声明里加上 `DETAIL_REPEAT`。)

### 3. `compute_exp_pooled_repeats`:particle_files 改用 DETAIL_REPEAT
现在 `particle_files = find_particle_files(case_dir)`,`case_dir` 是第一个成功 repeat 的目录。改为解析 DETAIL_REPEAT 的目录:
```python
# 详情页(粒子分辨)用 DETAIL_REPEAT 的成员文件;找不到就留空并告警,不影响聚合页
try:
    detail_name = compute_case_name(display_value, chi, n_repeat_value = DETAIL_REPEAT)
    detail_dir = OutDir / detail_name
    particle_files = find_particle_files(detail_dir)
    output["caseName"] = detail_name       # 详情页元数据指向 detail repeat
    output["case_dir"] = str(detail_dir)
except (KeyError, FileNotFoundError) as exc:
    print("Warning: detail repeat %s unavailable for %s chi=%s (%s); "
          "particle pages blank." % (DETAIL_REPEAT, display_value_label(display_value),
                                      chi_key(chi), exc))
    particle_files = {}
```
注意:`output` 里的**聚合字段**(bin stats、multi_particle_summary、时序带)仍来自 `all_outputs`(全部 repeat),不动;只有 particle_files 和它的元数据指向 detail repeat。

### 4. 详情页标题标出 repeat
`main()` 的粒子集循环(~第 2282 行)`page_label = "particle ensemble %s" % member_id` 改为:
```python
detail_tag = ("repeat%s/%s" % (DETAIL_REPEAT, member_id)) if SPREAD_MODE == "repeat" else member_id
page_label = "particle ensemble %s" % detail_tag
```
同步在 `build_pdf_page_titles`(生成目录页标题处)对粒子集页标题带上 `repeat<K>`,避免和别的 repeat 混淆。

### 5. caption / PDF 名
- `fixed_params_text`(~第 500 行):repeat 模式追加 `n_repeat=spread(pooled %s), detail(repeat%s)` % (",".join(POOLED_REPEAT_VALUES), DETAIL_REPEAT)。
- `build_pdf_name`:repeat 模式已带 `spread_repeat` 后缀;再追加 `detail<K>`(避免不同 detail repeat 覆盖同一 PDF)。

## 不变 / 不受影响

- 并行加载(`--jobs` / `_map_cells`)完全不动。
- ensemble 模式路径完全不动(`--n_repeat` 仍钉全图)。
- `--display_param n_repeat` + repeat 模式仍在 CLI 与 configure 两处报错。

## 边界与矛盾检查(逐条)

1. `--n_repeat` 两模式含义不同(ensemble 钉全图 / repeat 只选详情)→ help、caption、标题都写清,避免"看起来一样、行为不同"。
2. `--n_repeat K` 的 K 不在 config → configure 阶段硬报错并列出可选值(不静默 fallback)。
3. 某格缺 detail repeat 目录 → 该格粒子页留空 + 告警,聚合页照常(不崩)。
4. `PARTICLE_ENSEMBLE`(选成员 0001/0002…)与 `--n_repeat`(选 repeat)正交,合起来唯一确定一个实现。
5. 中间散点/summary 页保持全 repeat 池化(总体分布视图),不跟随 detail repeat。

## 验证

1. **回归**:`--spread_mode ensemble`(默认)行为逐字不变。
2. **spread 恒全部**:`--spread_mode repeat --n_repeat 2` 的**带**必须与 `--spread_mode repeat`(不带 --n_repeat)**完全相同**(证明 spread 不再受 --n_repeat 影响);二者只有粒子详情页和标题不同。
3. **详情页跟随**:`--n_repeat 1` vs `--n_repeat 2` 下,粒子分辨详情页读取的成员文件分别来自 `_repeat1` / `_repeat2` 目录(可在日志/标题核对)。
4. **报错**:`--n_repeat 7`(config 只有 1,2)→ configure 阶段报错列出 [1,2]。
5. **缺失容错**:临时移走某格的 detail repeat 目录 → 该格粒子页空 + 告警,其余页正常出图。
6. 重活在 qlogin/srun 12 核节点上跑;语法/回归可在登录节点。

## 备注

- `base1_varBack` 只有 2 个 repeat,detail 只能选 1 或 2;真正多 repeat 的 `base1_varBack_r5` 可选 1–5。
- 若日后也想让中间散点/summary 页能切到单 repeat,可再加 `--n_repeat` 到那两页的开关;当前按"聚合视图恒全部"实现。
