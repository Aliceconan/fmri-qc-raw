# 关键实现事实（改代码前必读）

### FD 与 fmriprep 完全一致

`framewise_displacement` 用 Power FD（r=50mm），和
`nipype.algorithms.confounds.FramewiseDisplacement`（fmriprep 用的就是它）
**逐帧差 2e-16**，已在真实数据上实测。所以这一列可以直接和 fmriprep 的
同名列比；对不上就是运动估计或参考卷的问题，不是公式问题。

顺带：nipype 的 AFNI 参数归一化不做符号翻转，它的 6 参数和本工具在 z 和三个
旋转上差一个负号——但 FD 是 `|一阶差分|` 求和，不受影响。详见
[`metrics.md`](metrics.md) §2.1。

### 头动参数的坐标与符号

`3dvolreg -1Dfile` 输出 `roll pitch yaw dS dL dP`（旋转在前，degree；平移在后，mm），
并且给的是**把该卷配回基准所需的校正量，即头动的逆**。两层符号叠加后：

```
trans_x = +dL   trans_y = +dP   trans_z = -dS        (mm)
rot_x = -pitch  rot_y = -yaw    rot_z = -roll        (deg → rad)
```

已用已知位移/旋转的合成数据验证：平移误差 < 0.01 mm，旋转误差 < 0.05°，轴间串扰 ≈ 0。
输出的是**头动了多少**（`trans_x=+3` 表示头向右移动 3mm）。

### run 内 vs run 间必须分开

`--motion-base global` 下所有 run 配到同一个基准卷，基准卷可能在别的 run 里。因此：

- `maxdisp_max` = 相对**基准卷**的位移，**含 run 间偏移**，不能当 run 内头动
- `maxdisp_range` = 同 run 内极差，与基准卷无关，**这才是 run 内位移**（判定用它）
- `betrun_disp_vs_ref` / `_vs_prev` = 各 run 中位姿态之差，才是 run 间头动

FD 和 enorm 基于一阶差分，与基准卷无关，不受影响。

### 相位编码方向：查配对，不查全队列一致

**跨 session / 跨被试用相反的相位编码方向是允许的**，真正的硬性要求是
「同一 session 内，至少有一个 fmap 与 func 方向严格相反」——这是 blip/topup
矫正的前提。所以：

- `pe_dir` **不在**默认 `consistency_fields` 里（放进去会把正常的 session
  差异误报成协议不一致）
- 改由 `check_pe_opposite` 单独查，不满足直接 `fail`
- 同 session 内 func 各 run 方向不统一，也 `fail`

方向一律**从 affine + `PhaseEncodingDirection` 算**，不看序列名。
被试表输出 `func_pe` / `fmap_pe` / `pe_opposite_ok` 三列。

```
subject status func_pe fmap_pe  pe_opposite_ok  reason
 sub-01   pass    P->A    A->P            True
 sub-02   fail    P->A    P->A           False  没有与 func (P->A) 方向相反的 fmap，blip 矫正做不了
 sub-03   pass    A->P    P->A            True  ← 整体与 sub-01 相反，但自身配对正确，不报错
```

### 几何分组

分辨率/矩阵/PE 方向不同的 run 之间做刚体配准没有意义，脚本先按
`(subject, session, dim, vox, pe_dir)` 粗分，再在组内按**层面规划**聚类
（FOV 中心差 > `presc_group_shift_mm`=1mm 或朝向差 > `presc_group_angle_deg`=1°
即拆成另一组）。每组独立选基准卷，run 间头动只在组内算，组名写在
`geom_group` 列。

为什么要按规划拆：3dvolreg 在体素网格里配准、不理会两套规划的朝向差，
同矩阵但摆位不同的两套协议（测试序列、没按被试重摆的模板位置）
配到同一个基准卷，会把规划差当成头动，重采样还会把 tSNR 抬高。
实测 6.2mm / 13° 的规划差让 tSNR 虚高 16%，见 CHANGELOG §5h。

### tSNR 与头动用不同的基准卷

- **头动**：配到组内共享基准卷（`--motion-base global`），run 间位移才可比
- **tSNR**：一律配到**本 run 自己的** min-outlier 卷，再 `3dTstat -cvarinv`
  （去均值 + 线性趋势），在本 run 的 automask 内取中位数。`tsnr_base=own`

共享基准会让离基准远的 run 被重采样得更狠，插值平滑压低时间标准差，
tSNR 系统性偏高——基准 run 自己反而最低。代价是非基准 run 多跑一次
不写盘的 3dvolreg。**2026-09-29 之前的结果（没有 `tsnr_base` 列）是旧口径**，
非基准 run 的 tSNR 偏高，别和新结果直接比。

### fmap 配对与轨迹按几何分组

- 配对先限定**同矩阵同体素** → **同层面规划** → func 带 acq 时**同 acq** 的 fmap，
  然后才走 IntendedFor → run 实体 → **采集空档最小**（两段采集区间之间的间隔，
  不是开始时刻之差——reverse 接在 run 之后采，按开始时刻比会偏向上一个 run 的
  reverse）。
- dcm2bids 3.2 只认 `sidecar_changes: {"IntendedFor": [...]}`；顶层
  `intended_for`（2.x 写法）会被静默忽略，fmap 里就没有 IntendedFor，配对只能靠兜底。
- fmap 轨迹（估 B0 漂移用）按 `(矩阵, 体素, acq)` 分组各自计算；
  被试级 `b0_drift_pe_mm` 只在同一几何组 + 同一轨迹组内估。
- 相对 tSNR（`tsnr_rel_pct`）按 `(task, acq, 矩阵, 体素)` 分组；
  层面重新规划检测（`presc_shift_mm`）的分组也带 acq。

### 期望值：配置优先，否则比例推断

`expected_volumes` 配了就**严格比对**（差 1 个 TR 都报）。没配则用「同 task 最长 run」
当参照做**比例判定**：< 60% 判 fail（疑似中断），< 95% 判 warn。

不能用众数做严格比对——自定步调 / 按键结束的范式 run 长度本来就不等
（实测 419–479 都是设计值），严格比对会全线误报。

`expected_volumes` 支持逐 run：

```yaml
expected_volumes:
  taskA: {"01": 464, "02": 470, "03": 419}   # 逐 run
  rest: 240                                  # 或该 task 统一
```
