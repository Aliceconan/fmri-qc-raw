# fmri-qc-raw 判读指南与陷阱

还需要**人来判断**的事项。代码已经防住的历史问题在 `../CHANGELOG.md`，
匀场 / 发射校准 / DICOM 相关的在 [`shim.md`](shim.md)。

## 先看懂这几列

| 列 | 是什么 | 别误读成 |
|---|---|---|
| `maxdisp_range` | run 内位移极差，**判 run 内头动用它** | —— |
| `maxdisp_max` | 相对共享基准卷的位移，含 run 间偏移 | run 内头动 |
| `betrun_disp_vs_median` | 相对组内中位头位，**判 run 间位移用它** | —— |
| `betrun_disp_vs_ref` / `_vs_prev` | 相对配准基准卷 / 采集顺序前一个，诊断用 | 判定依据（基准卷可能在头位分布边缘） |
| `fmap_disp_clean` | func 与配对 reverse 的头位差，只含不受畸变污染的分量 | —— |
| `PE轴(含畸变)`（summary 配对表） | ≈ 2× 单向畸变 | 场漂移（见 §5g） |
| `Phase_Dir` | 从 affine + PhaseEncodingDirection 算的解剖方向 | 序列名里的 AP/PA（常相反） |
| `tsnr_median` | 本 run 配回自己的卷后的 tSNR（`tsnr_base=own`） | 跨序列比较的依据（见 §18）；无 `tsnr_base` 列的是旧口径 |
| `geom_group` | 几何分组（矩阵/体素/PE/层面规划） | —— |

---

## A. 判读

### 4. tSNR 阈值必须跟着场强和分辨率走

默认 40/20 是按 3T 3mm EPI 定的，7T 高分辨率数据不改就全线误报。
各协议的实测值和建议门限统一记在 [`metrics.md`](metrics.md) §4「怎么给自己的协议定绝对下限」，
这里不再重复（旧版这里有一张与之不一致的表，已删）。

### 5g. `PE轴(含畸变)` 不是场漂移，它约等于 2× 单向畸变

`summary.txt` 的 func↔reverse-PE 配对表里那列 `PE轴(含畸变)`，表头已经写了
「混了头动与畸变差异，**不参与判定**」。**它也不能拿来读 run 内的场漂移。**

原因：func 与 reverse 的 PE 方向相反，同一个 B0 不均匀会把两张图往**相反方向**
推。所以这一列 ≈ **2 × 单向畸变量**，而不是两次采集之间场变了多少。

实测（7T 1.2mm、TR 2s、8 个 run、每 run 配紧邻的 reverse-PE）：

```
func-01 vs rev-01:  2.5 mm   →  单向畸变 ≈ 1.2 mm
func-08 vs rev-08:  8.1 mm   →  单向畸变 ≈ 4.1 mm
```

看着像「run 内漂了 8mm、topup 要失效」，实际不是。

**要看 run 内场漂移，去比相邻两个 reverse-PE。** 它们 PE 方向相同，
差值直接对应夹在中间那个 run 期间的变化：

```bash
for n in 01 02 ... ; do 3dTstat -mean -prefix rev_$n.nii.gz <fmap_$n>; done
3dTcat -prefix revs.nii.gz rev_*.nii.gz
3dvolreg -base 0 -1Dfile revs_mot.1D -prefix revs_reg.nii.gz revs.nii.gz
# 取第 6 列 dP（A-P，即 PE 方向），逐行差分
```

同一批数据实测（相邻 fmap 之差，mm）：

| 期间 | run-02 | run-03 | run-04 | run-05 | run-06 | run-07 | run-08 |
|---|---|---|---|---|---|---|---|
| 被试 A | **1.35** | 0.71 | 0.54 | 0.45 | −0.01 | 0.26 | −0.14 |
| 被试 B | **1.37** | 0.49 | 0.48 | 0.28 | 0.09 | 0.17 | −0.11 |

**第一个 run 之后场就稳了**（< 0.5mm，不到半个体素），整场累积 2.8–3.3mm。
梯度线圈冷启动时升温最快，之后趋于热平衡。结论是**每个 run 配一个紧邻的
fmap 完全够用，不需要前后两个 fmap 做内插**。

注意这个数混了头动（相邻两个 reverse 之间隔着整个 run），所以是场漂移的
**上界**；上界都这么小时，不必再花力气用 blip-up/down 分离。

顺带：这也解释了为什么 `run-01` 是最脆弱的一个 run——头位偏离最大、场变化
最快（是其余 run 的 3 倍）、而且它通常是唯一前面没有 fmap 的 run
（reverse 一般采在每个 run 之后）。在 run-01 前放一段**真实扫描**
（片头、空跑 EPI）当适应期，能同时解决姿势沉降和梯度预热；
让被试干躺着只解决前者。

### 11. 每个 run 都报「检出 N 个非稳态帧」通常是真的

实测某 3T 数据集 12/12 个 run 的第 1 帧都是坏的：

```
global_signal   前10: [428.0 519.3 525.6 ...]  稳态中位数 531.2   ← 低 19%
outlier_fraction 前10: [0.685 0.046 0.021 ...]                    ← 68.5% 体素离群
```

这是 dummy 没剔干净。确认后要么在预处理里丢掉，要么把
`nonsteady_expected` 设成实际数量止住告警——但**不要在没确认前就设**。

注意非稳态帧的信号可能偏**低**而不是偏高，取决于序列的预脉冲设置。

### 12. 「整体协议与队列多数派不同」是最该停下来看的告警

实测某数据集 sub-01 是 30 层 / 4.0mm，其余三人是 20 层 / 4.7mm——
被试间协议不一致，混进组分析会直接污染结果。

脚本区分两种情况：
- 该被试**所有** run 都与多数派不同 → 协议不同 → 直接 `fail`
- 只有部分 run 不同 → run 间参数漂移 → `warn`

### 13. FD 小但 maxdisp_range 大 = 慢漂移

不是急动。任务态 GLM 影响有限，静息态功能连接会受影响。看曲线判断，
不要只看单个数。

### 13b. 别人的脚本 mean_FD 比你小好几倍，先看是不是同一个被试

实测对比过一次：参考脚本 mean_FD 0.017–0.042，本工具 0.081–0.127，
差 3–5 倍，看起来像公式不同。实际是**两个不同被试**。

真要排除公式差异，直接把 3dvolreg 的原始 `.1D` 喂给 nipype 复算：

```python
from nipype.algorithms.confounds import FramewiseDisplacement
FramewiseDisplacement(in_file='mot.1D', parameter_source='AFNI').run()
```

本工具与它逐帧差 2e-16（见 [`metrics.md`](metrics.md) §2.1）。
所以 FD 对不上时，问题一定在运动估计或参考卷，不在公式。

### 14. DVARS 是在未做 MoCo 的原始数据上算的

因此绝对值比 fmriprep 的高很多，**只能用来在本批数据内部做相对比较**，
不要和文献阈值或 fmriprep 输出直接比。

### 15. fail 不等于排除

`fail` 的语义是「必须人看」，不是「已判死刑」。处置有好几种：整体排除 /
截掉尾部 / scrubbing / 保留但加协变量。决定要落到 `reason` 列或
`decision_log.md`，不许只记在脑子里。

### 18. 别拿 QC 表里的 tSNR 比两套序列

QC 的 tSNR 是「找明显坏掉的 run」用的：只去线性趋势、中位数取在各自 automask 内，
两套摆位不同的序列覆盖的脑区也不同。比序列要另算：各自配回自己的卷、至少去二次
趋势，只把最终 tSNR 图（最近邻）重采样到同一空间，在 mask 交集内比。实测同一对数据
换口径，比值能在 0.94–1.09 之间摆，而序列间真实差异只有 2–4%（CHANGELOG §5h）。

---

## B. 环境与运行

### 6. dcm2niix 不在 PATH，但 AFNI 自带一个

AFNI 装了就有 `~/abin/dcm2niix_afni`。dcm2bids 找的是 `dcm2niix`：

```bash
mkdir -p /tmp/bin && ln -sf ~/abin/dcm2niix_afni /tmp/bin/dcm2niix
export PATH=/tmp/bin:$PATH
```

比全局装一份干净，也不动用户环境。检查版本要 ≥ v1.0.20211006。

### 7. tSNR 是唯一会写大文件的步骤

`3dvolreg` 要真正输出配准后的数据才能算 tSNR。7T 470 vol × 150×150×124
单个 run 的中间文件约 2.6 GB，`--jobs 4` 峰值就是 10 GB 临时盘 + 相应内存。

大数据用 `--no-tsnr`，或把 `--jobs` 降到 2–3。脚本跑完会自动删中间文件
（`--keep-tmp` 可保留）。

### 9b. 西门子 `.IMA` 文件名里的时间戳是导出时刻，不是采集时刻

文件名形如 `<名>.MR.<描述>.<series>.<instance>.2026.09.10.12.34.07.<…>.IMA`，
中间那串时间**不是**这一场什么时候扫的。实测差了两个多小时：

```
文件名内嵌       12:34
StudyTime       09:51     ← 检查开始
AcquisitionTime 09:58     ← 第一个 series 采集
```

拿文件名当采集时间会把整条时间线排错——尤其在「哪一场之后协议被改了」
这类推断上，顺序一错结论就反了。

**用 DICOM 字段**：`StudyTime`（检查开始）或 `AcquisitionTime`（该 series 采集）。
前者适合标一场数据，后者适合排 series 内部的先后。

### 19. 3dvolreg 报错找不到 base / 维度不匹配

`--motion-base global` 时基准卷写成 `path[idx]`。若某 run 与组内其他 run 几何不同
却被分到一组，说明分组键不够——看 `geom_group` 列，检查 `dim_str` / `vox_str` /
`pe_dir` / 层面规划是否读到了（implementation.md「几何分组」）。

---

## C. 与 bids-convert 的边界

### 16. qc_raw.py 不吃平铺 DICOM

必须先转 BIDS。bids-convert 的 `[7a] cleanup_aborted.py` 已经处理 1-vol 的
aborted run；qc_raw.py 抓的是它漏掉的「跑了一半才停」（例如 470 期望里只有
104 vol）以及所有质量指标。

### 17. 重复扫描的 run 编号要在转换阶段定死

实测数据里 DICOM 序列名 `run2` 实际是 run1（扫描时来不及改名），
`run2_2` 才是 run2。**哪个 run 对应范式里的第几个**，这种事 qc_raw.py 看不出来，
只能在 bids-convert 的 `[3] 交互确认` 阶段问人，并写进 `decision_log.md`。

但**序列名撞名**本身是能自动查的：`qc_shim.py` 第 [5] 层在 DICOM 阶段按
`SeriesDescription` 归组，同名就报，并按帧数差异提示是「中断+重扫」还是
「两次完整采集」。实测一场里 `coco_run_01` 扫了两遍完整的 464 帧、序列名一字不差。

三者分工别搞混：

| 阶段 | 谁 | 查什么 |
|---|---|---|
| DICOM | `qc_shim.py` [5] | 序列名是否撞名（自动） |
| 转换 | bids-convert [3] | 撞名了怎么办、哪个是第几个 run（问人） |
| BIDS | `qc_raw.py` | **不查撞名**——它面对的已经是转换结果 |

时机是关键：转换后若两个同名 series 被合并或覆盖，BIDS 里只剩一个文件，
qc_raw 无从知道原本有两个。所以这一项必须在转换前查。

保留中断 run 时建议用 `acq-aborted` 标记而不是往后顺延 run 号，
这样 run 编号始终对应范式里的真实编号：

```
sub-01_task-A_acq-aborted_run-03_bold.nii.gz   ← 中断的那次
sub-01_task-A_run-03_bold.nii.gz               ← 重扫成功的
```
