# cassini-repro-m

卡西尼 AACS 文献复现的 MATLAB 版本，对应论文 Lee & Hanover, *Cassini Spacecraft Attitude Control System Flight Performance*, AIAA 2005-6269。
由 Python 版 [cassini-repro](https://github.com/wans20250703-coder/cassini-repro) 移植而来。

## 运行

要求 MATLAB R2015a 或更高版本，不需要任何工具箱。GNU Octave 6 及以上也能运行。

```matlab
cd 仓库目录
cas_main                              % 运行 Stage 1~8
cas_main('D:\cassini-repro\data')     % 同时与 Python 版基线 CSV 逐列比较
```

运行后会生成：

- `data/`：全部仿真数据 CSV（格式与 Python 版相同：表头 + `%.12e`）
- `figures/`：全部曲线 PNG（200 dpi）
- `reports/latest.txt`：完整运行报告（门禁结果、差异清单、图与论文的对应关系、与基线的比较）
- `reports/gates.csv`：逐条门禁记录

源文件为 GBK 编码，适配中文 Windows 上的 MATLAB R2015a。用 Octave 运行时先执行 `__mfile_encoding__('gbk')`。

## 内容

| 阶段 | 文件 | 内容 | 对应论文 |
|---|---|---|---|
| Stage 1 | `stg1.m` | 四元数、轮系几何、刚体动量守恒、参数自洽 | II.D、IV.J 式(36) |
| Stage 2 | `stg2.m`、`lp_*.m` | SOI 变质量重建（式 29~30）、按 BW/GM/PM 重建四个回路补偿器、挠性/晃动模态 | II.A、III.A~E |
| Stage 3 | `stg3.m`、`s3_*.m` | BOB 极限环；Probe 中继 WDS+APWA（图 11）；RWAC 机动；TVC；探测器释放（图 13）；SOI TVC 0.033 Hz 稳定极限环（图 14~18、式 15） | III.B~D、IV.B1~B4、IV.C2~C3 |
| Stage 4 | `stg4.m`、`s4_*.m` | 估计器、SID 暂停（含图 20/21 自旋工况）、Titan-5 密度反演（图 36、式 32~36）、HGA 方向图与十字扫描（式 20~21、表 12）、IRU 标定（式 17、表 10）、SRU 标定（图 27）、SSA 比对（图 28） | IV.D、IV.E、IV.J |
| Stage 5 | `stg5.m`、`s5_thr.m` | GWE-1 力矩、太阳/RTG 力矩、图 37 拟合、消耗量、HRG SET 与图 35 映射、温度、推力器在轨标定（式 22~28） | IV.E8、IV.I、IV.L，表 13~17 |
| Stage 6 | `stg6.m`、`s6_cmt.m` | IPV 奇偶监视、CMT 停止距离/平滑性/几何约束、CMT 规避机动（图 30~32）、误差监视器 HWM | IV.F、IV.G |
| Stage 7 | `stg7.m` | 按论文自身公式和表格复算正文结论，输出差异清单 | 全文 |
| Stage 8 | `stg8.m`、`s8_*.m` | 机动限幅、在轨惯量估计（式 2~8）、RWA-4 标定（式 9~12、图 10）、RBOT（式 13）、轴承阻力矩（式 18~19、图 23~26） | IV.A、IV.E3 |

公共函数：`cas_prm.m`（参数）、`q_*.m`（四元数）、`rw_geo.m`（轮系）、`trp.m`（机动剖面）、`df_*.m`（描述函数）、`rk4s.m`、`csv_w.m`、`csv_r.m`、`gt_*.m`（门禁）、`cmp_ref.m`（基线比较）。

## 版本

- 标签 `py-equivalent`：与 Python 版逐项等价的移植（369/369 门禁）。
- 分支 `matlab-port` 最新提交：按论文完整复现。对 Fable5.2 版模型和参数的每一处修改都在源码注释和 `reports/latest.txt` 的差异清单里写明论文依据；论文未给数值、由论文图形反推的参数标为 `[R]`。

## 对 Python 版的主要修改（依据见差异清单）

- 惯量取式(1) 全张量；反作用轮 2029 rpm、J=0.16、34 N.m.s；SOI 取 848.3 kg、5780.5 s、ve=2987.1。
- Stage 2 理想积分回路改为按论文 BW/GM/PM 重建的补偿器。TVC 在论文规定的 0.3 Hz 滚降与 EGA 滞后下 30 deg/9 dB 不能同时达到，取 GM 9 dB、PM >= 30 deg。
- 图 13 探测器释放、Titan 密度剖面按论文重建；新增图 11、14~18、20/21、23~28、30~32、37 及式 2~13、17~28 的模型。
- Python 版 360 s SID 工况、BOB 工况、HGA 栅格扫描保留作对照。

## 未能复现

- 图 34 与式(39)~(40)：论文未给所需参数。
- 图 1~9 为示意图。
