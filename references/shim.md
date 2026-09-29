# qc_shim.py：匀场框 / 扫描框 / 匀场结果 / 发射校准

只在 DICOM 阶段能查（dcm2niix 不导出 `sAdjData.*`），必须在转 BIDS 前跑。
需要解释 qc_shim 的输出、或怀疑匀场/定位/发射校准有问题时读这篇。

## 1. 用法与检查项

**为什么必须在这一步**：匀场框（Siemens 的 adjustment volume）只存在于 DICOM
私有头 `(0029,1020)` 的 ASCCONV 文本段里。**dcm2niix 不会把它写进 BIDS sidecar**，
转完 BIDS 这个信息就永久丢了。所以它是本 skill 里唯一一个吃 DICOM 的脚本，
和 `qc_raw.py` 那条链完全独立。

```bash
# 最简：一场扫描的 DICOM 目录
python3 "$SKILL_DIR/scripts/qc_shim.py" --dicom /path/to/dicom_session

# 落盘 tsv + json
python3 "$SKILL_DIR/scripts/qc_shim.py" --dicom /path/to/dcm -o "$PROJECT_DIR/derivatives/qc-shim/sub-01"

# 核对本机型的坐标约定（换机器/换软件版本时值得跑一次）
python3 "$SKILL_DIR/scripts/qc_shim.py" --dicom /path/to/dcm --verify
```

只依赖 pydicom + numpy，不需要 AFNI。3982 个文件约 3.5 秒（每个 series 只读第一帧）。

查六层：

| 层 | 查什么 | 判定 |
|---|---|---|
| **series 内** | 匀场框 vs 扫描框：中心偏移、法向夹角、FOV 覆盖 | 偏移 > `--max-offset`(5mm) 或夹角 > `--max-angle`(3°) → `fail`；匀场框比扫描框小 → `warn` |
| **series 间·匀场框几何** | 匀场框几何分组，组内面内朝向是否统一 | 朝向差 > `--max-rot`(0.5°) → `warn` |
| **series 间·扫描框几何** | 同规格 EPI 的扫描框分组——func 与其反向 PE 图必须同组 | 某组只有一种 PE 极性、相反极性在别的组 → `warn`；各组内 func/reverse 齐全不报（CHANGELOG §20） |
| **series 间·匀场结果** | 实际 shim 电流 + 中心频率分组 | 同一定位下出现多套匀场结果 → `warn` |
| **series 间·发射校准** | reference amplitude 是否被手动钉死、同规格 EPI 内是否一致 | 带 `ucManualReferenceAmplitudeValid` → `warn`，并折算实际翻转角占标称的比例 |
| **series 名撞名** | 按 `SeriesDescription` 归组，同名即报 | 非定位像同名 → `warn`，并按帧数差异提示是中断+重扫还是两次完整采集 |

**别拿 `sAdjData.lCoupleAdjVolTo` 当判据。** 它看着像"匀场框是否耦合到 slice group"，
但实测 6 个 7T session **全部** `lCoupleAdjVolTo = 1`，实际行为却分成两类：2 场匀场框
严丝合缝跟着扫描框走（其中一场技师中途把 FOV 移了 16.68mm、转了 21.4°，匀场框同步跟到位，
偏移始终 0.00mm），另外 4 场匀场框冻结在协议模板值上纹丝不动，偏移 3.6 / 6.9 / 10.4 / 18.8 mm。
**这个字段的值和实际是否跟随无关**，只能当参考信息看（表里的 `耦合` 列照原样显示）。
唯一可靠的判据是直接比几何，也就是第一层在做的事——第一层永远要看，
不能因为 `耦合=1` 就跳过。

六层都会抓到东西，实测在 7T 数据上抓到过这些：

- **匀场框冻结在协议模板值，不跟 FOV 走**（最严重，见 本文 §5d）：连续 4 个
  session 的匀场框中心都是同一个 `[-5.44, 2.02, 15.76]`，而扫描框每次按被试头位
  重定，最差一场偏 18.8mm、法向差 15.15°。匀的是一块跟成像区错开的脑组织。
  同一台机器前一场还是跟随的，所以是设置被改动，不是固有行为。
- **func 与反向 PE 图定位不配对**（第 2b 层）：一场里所有 func 落一组、所有 reverse
  落另一组，差 0.87mm / 1.19°；另一场前 3 个 run 的 func 与 reverse 差 3.17mm，
  技师中途重新定位后才配上。这一层独立于匀场框分组——匀场框冻结时所有 EPI 会挤进
  同一个匀场几何组，只比匀场框看不出 func/reverse 之间的定位差异。
- **发射校准被手动钉死**（第 4 层，见 本文 §5f）：一个手动值 220.0 V 贯穿 8 场里的 7 场，
  但挂的位置会变——一场挂在 forward 的单个 run 上（造成**同一场内 run 之间**翻转角
  83.2% vs 100%），另外六场挂在所有 reverse 上。所以 func 和 reverse 两边都要查。
  判据是 `ucManualReferenceAmplitudeValid` 存不存在，
  **不能看 `bReferenceAmplitudeValid`**（两种情况都是 1）。
- **反向 PE 图的面内朝向没继承 func 的定位**：func 是 −4.100°（技师定位时转过），
  reverse 是整数 180.000°（模板默认值），对 180° 取模后净差 4.1°。
  中心和法向都是精确复制的，只有这一项没跟上。
  注意 `dInPlaneRot` **与 PE 极性无关**（极性另由 `PhaseEncodingDirectionPositive`
  区分），所以正确继承的 reverse 这一项应当与 func **完全相同**，不是差 180°——详见 本文 §5c。
  那个极性标志可以用来确认 func / reverse 确实反向（取值必须相反），
  但**不能拿它推绝对解剖方向**，会算反，见 本文 §5e。
- **AP 与 PA 用了两套匀场结果**：shim 电流差最多 189 DAC，f0 差 72 Hz。
  topup/SDC 的前提是 AP/PA 经历同一个 B0 场、只有 PE 极性相反，这个前提被破坏。

**别把这两条混为一谈**：4.1° 旋转对正方形 FOV 覆盖的组织影响很小，shim 差异更可能
只是「又独立 adjust 了一次」——间隔两小时的 7T，72 Hz 的 f0 漂移属正常范围。
从 DICOM 分辨不出到底是哪个原因，报告里也不下这个结论。

输出的 `零阶项参考量级: N voxel` 是拿 Δf0 除 `BandwidthPerPixelPhaseEncode` 折算的，
**不是实际位移**——扫描仪重设了 f0，常数项大部分会被 topup 吸收进场估计；
真正建模不了的是一/二阶 shim 的空间不均匀差异。别拿这个数去汇报。

产物 `qc_shim.tsv`（一行一个 series，28 列）+ `qc_shim.json`（含完整框几何与 shim 电流）。
有 `fail` 退出码为 1。

**厂商限制**：只有 Siemens 经典 DICOM/`.IMA` 能拿到完整几何。
Siemens XA 系列私有标签迁到 `(0021,xxxx)` 且导出时可能被剥掉；
GE `(0043,xxxx)` 一般没有独立 shim box（auto-shim 直接基于处方 FOV）；
Philips `(2005,xxxx)` 通常只能拿到模式不是几何。
读不到时脚本会明说原因并正常退出，不会假装通过。


## 2. 相关陷阱（编号沿用原 pitfalls，便于旧引用查找）

### 5c. 反向 PE 图和 func 的 affine 不一致时，`fslmerge` 会静默错位

topup 的标准流程是 `fslmerge -t AP_PA AP PA`，**但 fslmerge 只是按体素堆叠，
不看 affine，也不重采样**，输出沿用第一个输入的 header。所以只要 AP 和 PA
的体素网格朝向不同，合出来的 4D 文件就是错位的，而且没有任何报错。

`3dTcat` / `3dbucket` 同理。

**实测案例**（7T，见 `qc_shim.py`）：PA 的面内朝向比 AP 差 4.100°——
中心和法向都是精确复制的，只有 `dInPlaneRot` 没继承：AP 是技师定位时转出的
−4.100°，PA 是模板默认的整数 180.000°。

> **`dInPlaneRot` 与 PE 极性无关。** 相位编码反向由独立的极性标志
> （CSA image header 的 `PhaseEncodingDirectionPositive`）控制，不是靠把
> `dInPlaneRot` 加 180° 实现的。已在同机型另外两场数据上确认：func 与 reverse
> 的 `dInPlaneRot` 完全相同（都是 −0.300°），而 PE 极性确实相反（1 vs 0）。
> 所以**正确继承的 reverse，`dInPlaneRot` 应当和 func 一模一样**——本例中
> 应为 −4.100°。度量两者差异时对 180° 取模（矩形 FOV 转 180° 是同一个框）。

按体素强行对应的错位量：

| 距 FOV 中心 | 错位 | 体素数（1.2mm） |
|---|---|---|
| 25 mm | 1.79 mm | 1.49 |
| 50 mm（皮层典型） | 3.58 mm | 2.98 |
| 70 mm（大脑外缘） | 5.01 mm | 4.17 |
| 90 mm（FOV 边缘） | 6.44 mm | 5.37 |

中心几乎不动（0.06 mm），**错位随离中心距离线性增长**——这是这个 bug 的指纹：
中央区域看着还行，越往外缘越糟。topup 的模型里只有 PE 方向的位移、没有旋转项，
它会试图用 PE 位移去解释这个旋转，估出来的场因此被污染，后续所有
unwarp 和 BOLD→T1 配准跟着歪。

**怎么确认**：转完 BIDS 后直接比 affine，`fslhd` 的 `sto_xyz` 或

```bash
python3 -c "
import nibabel as nib, numpy as np
a=nib.load('..._dir-AP_..._bold.nii.gz').affine[:3,:3]
b=nib.load('..._dir-PA_..._epi.nii.gz').affine[:3,:3]
R=b@np.linalg.inv(a)
print('网格旋转 %.3f°'%np.degrees(np.arccos((np.trace(R)-1)/2)))"
```

不是 0 就有问题。**注意头动配准掩盖不了它**：这是采集几何差异，不是被试动了，
FD 再小也照样存在（案例里 Mean_FD 只有 0.08–0.13 mm）。

fMRIPrep / sdcflows 会先做刚体配准，比裸 topup 稳，但代价是多一次插值，
且不同版本处理程度不同。根治办法是改协议模板让 PA 正确继承 AP 的定位。

### 5d. 匀场框会冻结在协议模板值上，而 `lCoupleAdjVolTo` 不会告诉你

西门子协议里 adjustment volume 存的是一组绝对坐标。技师按被试头位重定 FOV 时，
**匀场框不一定跟着走**——跟不跟随取决于 UI 上的耦合状态，而那个状态
**没有忠实反映在 `sAdjData.lCoupleAdjVolTo` 里**。

**实测**（同一台 7T、同一份协议、6 个 session）：`lCoupleAdjVolTo` 全部为 1，
实际行为却分成两类。

**跟随组**（匀场框始终等于扫描框，偏移 0.00mm）：

- 另一批更早的 7T 数据：匀场框 `[6.69, −48.20, 15.62]`，等于扫描框。
- session A-1：中途技师重新定位，扫描框从 `[−5.44, 2.02, 15.76]` 移到
  `[−7.02, 15.82, 6.52]`（**16.68 mm、21.4°**），**匀场框同步跟到新位置**，
  全部 10 个 EPI series 偏移都是 0.00 mm。

**冻结组**（匀场框卡死在协议模板值 `[−5.44, 2.02, 15.76]`，法向 `[−0.046, 0.0546, 0.9975]`，
扫描框每场按被试头位重定）：

| session | 时间 | 扫描框中心 | 偏移 | 法向夹角 |
|---|---|---|---|---|
| A-2 | 第1天 场次2 | [−5.60, 4.25, 18.61] | 3.62 mm | 5.02° |
| B-1 | 第2天 场次1 | [0.42, −1.51, 16.41] | 6.87 mm | 7.66° |
| A-3 | 第2天 场次2 | [1.98, 7.27, 10.65] | 10.42 mm | 9.40° |
| B-2 | 第4天 场次1 | [3.59, 6.30, −0.16] | **18.80 mm** | **15.15°** |

**关键**：A-1 跟随，紧接着同一天的 A-2 就不跟随了，
之后再没跟随过。所以这不是机器或协议的固有行为，**是 A-1 与 A-2 之间某个设置被改动了**——
意味着它可以改回来。查那个时间点前后动过协议的什么。

**后果**：匀的是一块和成像区错开的脑组织。成像区内的 B0 均匀性没被优化，
眶额/颞极的 dropout 加重、EPI 畸变变大。7T 上磁化率效应正比于 B0，比 3T 敏感一倍多。
**这是采集期损失，后期补不回来**——fieldmap 能校几何畸变，但信号已经 dropout 的地方
没有信息可恢复。

**判据只能是直接比几何**（`qc_shim.py` 第一层），不能看 `lCoupleAdjVolTo`。
每场扫完立刻跑一遍，当场发现当场重定，比事后追悔便宜得多。

### 5e. CSA 的 `PhaseEncodingDirectionPositive` 不能直接折算成解剖方向

CSA image header 里有个 `PhaseEncodingDirectionPositive`，看着像是「PE 沿正方向与否」，
很容易写成「取 `ImageOrientationPatient` 的列向量，按这个标志定符号，再看 y 分量定 A/P」。
**这样算出来是反的。**

**实测**：同一批数据上这样算得 func 朝 P、reverse 朝 A；而 dcm2niix 转出的 BIDS
sidecar 给的是 func `j`（P→A，朝 A）、reverse `j-`（A→P，朝 P）——正好相反。
西门子的行/列约定加上 mosaic 的存储翻转，中间有不止一层符号，光靠这一个标志推不出来。

**只能用 dcm2niix 的 sidecar**。SBRef 只有一帧，转起来很快：

```bash
mkdir -p /tmp/pe/in /tmp/pe/out
cp <session>/*.<series>.0001.*.IMA /tmp/pe/in/
~/abin/dcm2niix_afni -b y -z n -o /tmp/pe/out /tmp/pe/in
```

再把 sidecar 的 `PhaseEncodingDirection` 和 NIfTI affine 合起来折算：

```python
axis = {'i':0,'j':1,'k':2}[ped[0]]
v = nib.load(nii).affine[:3, axis] * (-1 if ped.endswith('-') else 1)
k = int(np.argmax(np.abs(v)))          # affine 是 RAS+
to = [('L','R'),('P','A'),('I','S')][k][1 if v[k] > 0 else 0]
```

**这个标志本身仍然有用**——func 与 reverse 的取值必须相反（1 vs 0），
用来确认「两者确实是反向配对」是可靠的；只是不能拿来定绝对方向。

`qc_shim.py` 因此不报 PE 方向，只在 [2b] 层查 func / reverse 的扫描框是否同组。

### 5f. 发射校准会被手动钉死，而且会在 func 和 reverse 之间搬家

协议里可以手动指定 reference amplitude（发射电压），跳过每个被试的自动校准。
开着时控制台每次都弹 *"The reference amplitude has been manipulated"*。

**判据是 `sTXSPEC.asNucleusInfo[0].ucManualReferenceAmplitudeValid` 存不存在**
（ASCCONV 省略默认值，所以「字段不在」＝关闭）。
**不要看 `bReferenceAmplitudeValid`**，它在手动和自动两种情况下都是 1，
只表示「值可用」，不区分来源——和 §5d 的 `lCoupleAdjVolTo` 一个毛病。

**实测**（同一台 7T、8 场）：有一个手动值 220.0 V 贯穿其中 7 场，但**挂的位置会变**：

| 场次 | 手动值挂在哪 | 后果 |
|---|---|---|
| 第 2 场 | forward 的 **run1 一个 run** | 该 run 翻转角 83.2%，同场其他 run 100%——**同一场内 run 之间不一致** |
| 第 3–8 场 | **所有 reverse** | reverse 翻转角 84.8%–92.5% 且随被试浮动，forward 恒为标称值 |

所以**两边都要查**，只查 reverse 会漏掉第一种。

**影响有多大**：翻转角正比于发射幅度，但如果标称角本来就在 Ernst 角附近，
信号对它是二阶不敏感的。实测标称 68°、TR 2000 ms、7T 灰质 T1≈1950 ms
（Ernst 角 69.0°），发射幅度掉 11.6% → 实际 60.1°，灰质信号只掉 1.4%、
白质 4.0%、CSF 反升 4.3%。

对 topup 影响很小：`b02b0.cnf` 默认带 `--scale=1`（各图单独归一到共同均值），
全局强度差异被直接吸收；剩下的几个百分点对比度变化，相对 EPI 本身几个 voxel
的畸变是小量。**真正的代价是被试间浮动**（forward 恒定、reverse 随被试变）
**和警告污染**——每场每个 reverse 都弹窗，技师会养成不看就点 Continue 的习惯。

修法是关掉那个开关，`refAmpl`、RF 脉冲幅度、整套 SAR 保护标定会一起回来。
