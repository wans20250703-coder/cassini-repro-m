# cassini-repro-m

卡西尼 AACS 文献复现的 MATLAB 版本，对应论文 Lee & Hanover, *Cassini Spacecraft Attitude Control System Flight Performance*, AIAA 2005-6269。
由 Python 版 [cassini-repro](https://github.com/wans20250703-coder/cassini-repro) 移植而来。

## 运行

要求 MATLAB R2015a 或更高版本，不需要任何工具箱。GNU Octave 6 及以上也能运行。

```matlab
cd 仓库目录
cas_main                              % 运行 Stage 1~7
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
| Stage 2 | `stg2.m` | SOI 变质量重建、回路基线、挠性/晃动模态位置 | II.A、III.C~E |
| Stage 3 | `stg3.m`、`s3_*.m` | RCS BOB 死区极限环、RWAC 四元数机动、TVC 晃动/挠性耦合、探测器释放消旋 | III.B~D、IV.B1、IV.B4，图 11、13 |
| Stage 4 | `stg4.m`、`s4_*.m` | 估计器不确定度、SID 暂停外推、Titan 密度反演、HGA 电轴标定 | IV.D1~D2、IV.J、IV.E6，图 19、36 |
| Stage 5 | `stg5.m` | GWE-1 非引力力矩、太阳/RTG 力矩、消耗量、HRG 单粒子瞬态、设备温度 | IV.L 式(37)(38)、表 13~17、图 33、37 |
| Stage 6 | `stg6.m` | IPV 奇偶监视、CMT 停止距离/平滑性/几何约束、误差监视器 HWM | IV.F1~F2、IV.G1~G2，式(31) |
| Stage 7 | `stg7.m` | 按论文自身公式和表格复算正文结论（MATLAB 版新增） | 全文各节 |

公共函数：`cas_prm.m`（参数）、`q_*.m`（四元数）、`rw_geo.m`（轮系）、`rk4s.m`、`csv_w.m`、`csv_r.m`、`gt_*.m`（门禁）、`cmp_ref.m`（基线比较）。

## 与 Python 版的差别

- 生效的模型、参数和门禁按 Python 版最终验收版本移植：Stage 2 为 run_stage3.py，Stage 3 为 run_stage7.py，Stage 4 为 run_stage9.py，Stage 5 为 run_stage11.py，Stage 6 为 run_stage15.py。
- Python 版 Stage 1（run_stage1.py）文件被截断，从未运行。MATLAB 版修正了其中三处错误后补齐运行，说明见 `stg1.m` 注释。
- Python 版用 numpy PCG64 随机数，MATLAB 无法复现该序列。三处随机仿真（SID 暂停、IPV、误差监视器）改用 `rnd_n.m` 可移植发生器，MATLAB 与 Octave 输出逐位一致；这三个文件的噪声列与 Python 版不同，门禁结论不受影响。
- 原工程中由 Octave 运行的独立交叉检查脚本，已并入各阶段的门禁。
- 新增 Stage 7 文献复算与差异清单。程序使用的部分参数与论文不一致（Iyy、反作用轮容量、SOI 推进剂量等），详见 `reports/latest.txt` 的“与论文的差异清单”。
