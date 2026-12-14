---
name: fmri-qc-raw
description: 对 fMRI 数据做数据检查 / 质量检查 / 入库体检。输出每个 run 的 TR（volume）数、6 方向头动（run 内 + run 间）、采集是否齐全、参数是否一致、outlier/DVARS/tSNR，给出 pass/warn/fail 名单与带原因的 HTML 报告和文本表。只做 EPI-to-EPI 刚体估计，不做解剖或模板配准。当用户说「对这批数据做数据检查」「查一下数据质量」「数据能不能用」「头动大不大」「数据采集齐了没」「跑个 QC」，或需要在预处理前判断新到的数据是否合格时使用。主流程输入是 BIDS，拿到原始 DICOM 先用 bids-convert 转换。另含 qc_shim.py：查匀场框(shim box)与扫描框是否对齐、反向 PE 图是否继承了定位、跨 run 匀场结果是否一致、发射校准(reference amplitude)是否被手动覆盖——这一项只能读 DICOM 私有头，必须在转 BIDS 前跑，当用户问「匀场框和扫描框对齐没」「AP/PA 配不准」「topup/畸变校正有问题」「fieldmap 对不上」「reference amplitude 警告是什么」「翻转角不对」时也用本 skill。
---

# fmri-qc-raw · 原始数据入库体检

```
SKILL_DIR=${CLAUDE_SKILL_DIR:-$HOME/.claude/skills/fmri-qc-raw}
```

回答一个问题：**这批数据能不能用，不能用的是哪几个 run、为什么。**
只用 `3dvolreg` 做 EPI-to-EPI 刚体估计，不配 T1、不配模板。

## 先确认输入是什么（第一步永远是 `ls`）

| 拿到的是 | 怎么做 |
|---|---|
| BIDS（`sub-*/func/*_bold.nii.gz`） | 直接跑 `qc_raw.py` |
| 平铺 DICOM（`.IMA` / `.dcm`） | 先跑 `qc_shim.py`（匀场框只在 DICOM 里有），再用 **bids-convert** 转 BIDS，再跑 `qc_raw.py` |
| 散装 NIfTI | `--pattern` 给 glob；run/task 解析退化，完整性检查基本失效 |

## 检查什么

| 层 | 脚本 | 查什么 |
|---|---|---|
| 0 匀场 | `qc_shim.py`（DICOM） | 匀场框 vs 扫描框、func/reverse 定位配对、跨 run 匀场结果、发射校准是否被手动钉死、序列名撞名 |
| 1 完整性 | `qc_raw.py`（BIDS） | run 齐不齐、volume 够不够、anat/fmap/json/events |
| 2 一致性 | 同上 | TR / 层数 / 体素 / 矩阵 / TE / FA 跨 run 跨被试 |
| 3 头动 | 同上 | FD、enorm、run 内位移、run 间位移、func↔reverse 头位差、B0 漂移 |
| 4 信号 | 同上 | outlier、DVARS、tSNR、全脑漂移、非稳态帧 |

依赖：AFNI（`3dvolreg 3dToutcount 3dTstat 3dAutomask 3dmaskave 3dTto1D`）、
python3 + numpy + nibabel（pyyaml、matplotlib 可选）；`qc_shim.py` 只要 pydicom + numpy。

## 启动前要问（不要默认假设）

| 问题 | 影响 |
|---|---|
| 3T 还是 7T？体素多大？ | `tsnr_warn/fail` 必须改；各协议实测值见 `references/metrics.md` §4 |
| **有没有扫描协议表？** | 有就把逐 run 期望 volume 数抄进 `expected_volumes` 走严格比对；变长范式只靠推断抓不到「少 6 个 TR」 |
| 每个 task 几个 run、几个 fmap？ | `expected_runs` / `expected_fmap` |
| 采集时保留了几个 dummy？ | `nonsteady_expected` |

## 跑

```bash
# [0] DICOM 阶段（转 BIDS 前）：匀场框 / 定位 / 发射校准 / 撞名。约 3 秒
python3 "$SKILL_DIR/scripts/qc_shim.py" --dicom <dicom_session> -o "$PROJECT_DIR/derivatives/qc-shim/<sub>"

# [1] 配置：7T 或高分辨率必须改 tSNR 门限
cp "$SKILL_DIR/templates/qc_config.yaml" "$PROJECT_DIR/code/qc_config.yaml"

# [2] 主流程（输出默认 <bids>/derivatives/qc-raw）
python3 "$SKILL_DIR/scripts/qc_raw.py" --bids "$PROJECT_DIR/bids" \
  --config "$PROJECT_DIR/code/qc_config.yaml" --jobs 8

# 改阈值 / 补协议表后只重判不重算（秒出）
python3 "$SKILL_DIR/scripts/qc_raw.py" --rejudge <qc-raw 输出目录> --config <cfg>

# 文本表（序列汇总 + 头动汇总 + func↔reverse 配对表），主流程跑完会自动写 summary.txt
python3 "$SKILL_DIR/scripts/qc_summary.py" --bids <bids> --qc <qc-raw 输出目录>
```

| 参数 | 说明 |
|---|---|
| `--participant` / `--task` | 只跑部分被试 / task |
| `--no-tsnr` | 跳过 tSNR（唯一写大中间文件的步骤；7T 单 run 约 2.6 GB） |
| `--motion-base global\|per-run` | 默认 global：同几何组共用基准卷，才能算 run 间位移。只影响头动，tSNR 始终配本 run 自己的卷 |
| `--keep-tmp` | 保留中间文件 |

有 fail 退出码为 1。7T 单被试 8 run 约 10 分钟。

## 输出放哪

- 正式结果写进项目：`qc_raw.py` 默认 `<bids>/derivatives/qc-raw`；`qc_shim.py` 写 `$PROJECT_DIR/derivatives/qc-shim/<sub>`。
- 没有项目目录（试跑、只看一个 session、DICOM 还没转）时，放 `$HOME/work/<YYYYMMDD>_qc_<说明>/`，
  先建再 `cd` 进去；临时脚本、nohup 日志也放这里。
- **不要直接写到 `$HOME` 根下**，`-o` / `--bids` / 日志一律写绝对路径——ssh 远程执行时
  当前目录就是 `~`，相对路径会全落在家目录。

## 产物

```
qc_raw_runs.tsv      一行一个 run（76 列），status + reason
qc_raw_subjects.tsv  一行一个 sub[_ses]，准入名单（含 B0 漂移估计）
qc_raw.json          全量 + 所用阈值
report.html          fail 的 run 默认展开曲线
summary.txt          序列表 / 头动表 / func↔reverse 配对表
motion/*_desc-rawmotion_timeseries.tsv   BIDS confounds 兼容列名，可与 fmriprep 对拍
qc_shim.tsv / .json  （qc_shim.py）一行一个 series
```

## 判读

`fail` = 必须人看，**不等于排除**；处置（排除 / 截尾 / scrubbing / 加协变量）写进
`reason` 列或 `decision_log.md`。只看 warn/fail，逐条对照：

- **哪列判什么**：run 内头动看 `maxdisp_range`（不是 `maxdisp_max`）；run 间看
  `betrun_disp_vs_median`；func↔reverse 看 `fmap_disp_clean`；方向看 `Phase_Dir`（不信序列名）。
  完整对照表在 `references/pitfalls.md` 开头。
- **B0 漂移**（被试表 `b0_drift_pe_mm`）：7T 长时程常见 3–4 mm。每 run 配紧邻 reverse
  就能用；只扫一个 reverse 服务全场时要警惕。
- **QC 的 tSNR 只用来找坏 run**，不要拿来比两套序列（pitfalls §18）。
- 报 `volume 数 X != 期望 Y` → 回 bids-convert [7a] 处理后重跑。

## 判定之后

- 有 fail / warn：先按上面「判读」逐条看完、把处置写下来，再谈下一步。
- 准入名单定了之后，可以向用户提下一步，不要替他决定：进预处理（fMRIPrep）；想要更全的图像质量指标或结构像、弥散像质控，再跑 MRIQC。本 skill 不查结构像，也不出 carpet plot。
- 建议跑 MRIQC 时提醒一句：它默认把匿名化的指标上传到公共数据库，不想传要加 `--no-sub`。
- 和 MRIQC 各管什么见 `README.md`「与 MRIQC 的关系」。两边的 FD 公式相同，但运动估计不同数值就不同，对照时看趋势和量级；tSNR、DVARS 算法细节不同，不能直接比。

## 按需参考（不要预先全读）

| 文件 | 什么时候读 |
|---|---|
| `references/pitfalls.md` | 判读 warn/fail、某个数看着不对劲时 |
| `references/shim.md` | 解释 `qc_shim.py` 输出；匀场框冻结、定位不配对、发射校准被钉死、PE 方向怎么推 |
| `references/metrics.md` | 指标定义、单位、阈值出处、tSNR 标定值 |
| `references/implementation.md` | **改代码前**：FD 与 fmriprep 等价、符号换算、几何分组、tSNR/头动分离、fmap 配对规则 |
| `CHANGELOG.md` | 旧结果口径（如无 `tsnr_base` 列）、某个设计为什么这样、开发备忘 |
| `tests/` | 改代码后跑 `python3 -m unittest discover -s tests` |
