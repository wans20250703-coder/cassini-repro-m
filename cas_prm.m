function p = cas_prm()
% CAS_PRM 卡西尼复现参数基线（移植自 Python 版 cas_prm.m 与 run_stage5.py）。
% 证据标记：P=论文 AIAA 2005-6269，D=原工程提供文档，R=重建值。
% 注意：部分 D/R 参数与论文不一致，见 stg7.m 的差异清单。

p.g0  = 9.80665;
p.deg = pi/180;
p.mrad = 1.0e-3;
p.urad = 1.0e-6;

% 质量与主发动机（P：5574 kg、445 N、626.17 m/s；D：SOI 推进剂 800 kg）
p.m_launch = 5574;
p.m_dry    = 2442;
p.m_bip    = 3000;
p.F_me     = 445;
p.t_soi    = 96*60;
p.dv_soi   = 626.17;
p.mp_soi   = 800;
p.isp_me   = p.F_me*p.t_soi/(p.mp_soi*p.g0);
p.ve_me    = p.isp_me*p.g0;
p.m0_soi   = p.mp_soi/(1-exp(-p.dv_soi/p.ve_me));
p.mdot_me  = p.F_me/p.ve_me;

% 反作用轮（P：54.7356 度锥角；D：30 N.m.s、2250 rpm、0.1 N.m）
p.rw_ang    = acos(1/sqrt(3));
p.rw_hmax   = 30;
p.rw_rpmmax = 2250;
p.rw_wmax   = p.rw_rpmmax*2*pi/60;
p.rw_tmax   = 0.1;
p.rw_j      = p.rw_hmax/p.rw_wmax;
p.rw_az     = [90 210 330]*pi/180;

% 航天器转动惯量（R：Python 版取值，Iyy 与论文式(1)不同）
p.I = diag([8810 8383 4721]);

% 回路指标（P：表述于 III.B~III.E）
p.rwac_bw = 0.0299; p.rwac_gm = 10; p.rwac_pm = 30;
p.bob_bw  = 0.15;   p.bob_gm  = 18; p.bob_pm  = 25;
p.tvc_bw  = 0.23;   p.tvc_gm  = 9;  p.tvc_pm  = 30;
p.rcs_bw  = 0.07;   p.rcs_gm  = 15; p.rcs_pm  = 35;

% 挠性与晃动（P：II.A）
p.mag_f1   = 0.7;
p.mag_f2   = 4.0;
p.rpws_f1  = 0.13;
p.rpws_f2  = 0.86;
p.slosh_lo = 0.05;
p.slosh_hi = 0.14;

% 容差
p.qnorm_tol   = 1.0e-9;
p.hmom_tol    = 1.0e-3;
p.dv_tol_frac = 0.002;

% Stage 3/6 公共常数
p.rti = 0.125;
