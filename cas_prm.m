function p = cas_prm()
% CAS_PRM 卡西尼复现参数基线。
% 证据标记：P=论文 AIAA 2005-6269，D=原工程文档，R=重建值（论文未给出，按论文图形或物理约束反推）。
% 相对 Fable5.2（Python 版）修改的参数均写明论文依据，Python 原值保留在标签 py-equivalent。

p.g0  = 9.80665;
p.deg = pi/180;
p.mrad = 1.0e-3;
p.urad = 1.0e-6;
p.rti = 0.125;                       % P：IV.F2，1 RTI = 125 ms

% 质量（P：II 节）
p.m_launch = 5574;
p.m_dry    = 2442;                   % P：已含 320 kg 探测器和 9 kg 氦气
p.m_bip    = 3000;
p.m_hyd    = 132;

% SOI 主发动机点火（P：IV.C1、IV.E9 式 29/30）
% 修改：Python 版取推进剂 800 kg、时长 96 min（来自原工程文档），论文给出
%       M0=4522 kg、末质量 3673.7 kg、T=5780.5 s、Isp=2987.1 N.s/kg、dV=626.17 m/s。
p.m0_soi = 4522;
p.m1_soi = 3673.7;
p.mp_soi = p.m0_soi - p.m1_soi;     % 848.3 kg
p.t_soi  = 5780.5;
p.ve_me  = 2987.1;                   % 比冲 [N.s/kg] = 有效排气速度 [m/s]
p.isp_me = p.ve_me/p.g0;             % 304.6 s
p.dv_soi = 626.17;
p.F_me   = p.m0_soi*p.ve_me*(1 - exp(-p.dv_soi/p.ve_me))/p.t_soi;   % 式 30：441.9 N
p.mdot_me = p.F_me/p.ve_me;
p.F_nom  = 445;                      % P：标称推力
p.th_soi = 6.88*pi/180;              % P：推力与 -Z 轴夹角
p.a_soi  = 0.108;                    % P：加速度计平均加速度
p.steer  = 0.14e-3;                  % P：SOI 姿态转动速率 0.14 mrad/s

% 反作用轮（P：II.D 锥角；V 节 34 N.m.s / 2029 rpm；式 37 J=0.16）
% 修改：Python 版取 30 N.m.s / 2250 rpm（原工程文档），与论文 V 节、IV.F1 的
%       2029 rpm 监视阈值和式 (37) 的 0.16 kg.m^2 矛盾。
p.rw_ang    = acos(1/sqrt(3));
p.rw_rpmmax = 2029;
p.rw_wmax   = p.rw_rpmmax*2*pi/60;
p.rw_j      = 0.16;
p.rw_hmax   = p.rw_j*p.rw_wmax;      % 34.0 N.m.s
p.rw_tmax   = 0.1;                   % D：论文未给出单轮力矩上限，保留原值
p.rw_az     = [90 210 330]*pi/180;   % P：图 4 方向余弦
p.rw_low    = 300;                   % P：IV.A5 低速区 ±300 rpm
p.rw_hi     = 1850;                  % P：IV.A5 权函数急剧增大的转速

% 航天器转动惯量（P：式 1，2000-03-15 星上值；式 8 为在轨估计）
% 修改：Python 版取 diag(8810,8383,4721)，Iyy=8383 无论文出处。
p.I  = [8810.8 -136.8 115.3; -136.8 8157.3 156.4; 115.3 156.4 4721.8];
p.I8 = [8655.2 -144 132.1; -144 7922.7 192.1; 132.1 192.1 4586.2];

% 姿态机动限幅（P：IV.A1、IV.B1）
p.rw_rate  = [1.65 1.78 3.08]*1e-3;
p.rw_acc   = [9 10 17]*1e-6;
p.rw_rate2 = [1.92 2.30 3.90]*1e-3;  % 探测器释放后
p.rw_acc2  = [10 13 22]*1e-6;
p.rcs_rate = [4.54 4.54 4.54]*1e-3;
p.rcs_acc  = [98 81 201]*1e-6;

% 推力器（P：III.B、IV.B3、IV.E8）
p.thr_f   = [0.97 0.75 0.69];        % 发射、SOI、探测器中继
p.pw_min  = 0.007;  p.pw_max = 0.125;
p.wds     = 120e-6; p.wds_n  = 5;    % 发射时；A7.7.6 起 200 urad
p.fnlc0   = sqrt(0.75); p.fnlc1 = sqrt(0.5);

% 回路指标（P：III.B~III.E）
p.rwac_bw = 0.0299; p.rwac_gm = 10; p.rwac_pm = 30;
p.bob_bw  = 0.15;   p.bob_gm  = 18; p.bob_pm  = 25;
p.tvc_bw  = 0.23;   p.tvc_gm  = 9;  p.tvc_pm  = 30;
p.rcs_bw  = 0.07;   p.rcs_gm  = 15; p.rcs_pm  = 35;
p.ega_tau = 0.036;                   % P：IV.C2
p.tvc_rf  = 0.3; p.tvc_rz = 0.5;     % P：III.D 二阶滚降滤波器
p.notch   = 0.7;                     % P：III.B 0.7 Hz 陷波

% 挠性与晃动（P：II.A、IV.C3）
p.mag_f1   = 0.7;  p.mag_f2  = 4.0;
p.rpws_f1  = 0.13; p.rpws_f2 = 0.86;
p.slosh_lo = 0.05; p.slosh_hi = 0.14;

% 容差
p.qnorm_tol   = 1.0e-9;
p.hmom_tol    = 1.0e-3;
p.dv_tol_frac = 0.002;
