function g = stg3(dd, fd)
% STG3 Stage 3：非线性场景（BOB 极限环、RWAC 机动、TVC 耦合、探测器释放消旋）。
% 移植自 run_stage7.py（调用 run_stage5/run_stage6 中的生效函数）。

g = gt_new('STAGE3');
p = cas_prm();
dg = pi/180; mr = 1e-3; ur = 1e-6;

fprintf('--- 3.1 RCS Bang-Off-Bang ---\n');
b = s3_bob();
g = gt_chk(g, 'S3-B01', 'BOB 稳态峰值 <=2.24 mrad', b.peak, -Inf, 2.24*mr);
g = gt_chk(g, 'S3-B02', 'BOB 稳态 RMS', b.rms, -Inf, 2.00*mr);
g = gt_chk(g, 'S3-B03', 'BOB 最大角速度', b.mrt, -Inf, 0.02*dg);
g = gt_chk(g, 'S3-B04', 'BOB 喷气占空比', b.duty, 0, 0.25);
g = gt_chk(g, 'S3-B05', 'BOB 切换次数', b.nsw, 2, Inf);
csv_w(fullfile(dd, 'stage3_bob.csv'), {'time_s','theta_rad','rate_rad_s','torque_Nm','firing'}, ...
    [b.t, b.th, b.rt, b.cm, b.fr]);
f = fig_new(9, 7);
a1 = subplot(3,1,1);
plot(b.t, b.th/mr, 'b-', 'LineWidth', 1); hold on;
plot([b.t(1) b.t(end)], [b.db b.db]/mr, 'r--', [b.t(1) b.t(end)], -[b.db b.db]/mr, 'r--');
ylabel('Attitude error [mrad]'); grid on;
title('Stage 3-1: RCS Bang-Off-Bang nonlinear deadband response');
legend('theta', '+2 mrad deadband', '-2 mrad deadband', 'Location', 'northeast');
a2 = subplot(3,1,2);
plot(b.t, b.rt/mr, 'g-', 'LineWidth', 1); ylabel('Rate [mrad/s]'); grid on;
a3 = subplot(3,1,3);
stairs(b.t, b.cm, 'k-', 'LineWidth', 0.8);
ylabel('Control torque [N m]'); xlabel('Time [s]'); grid on;
set([a1 a2 a3], 'XLim', [0 b.t(end)]);
fig_sav(f, fullfile(fd, 'stage3_bob.png'));

fprintf('--- 3.2 RWAC 四元数机动 ---\n');
w = s3_rwac();
g = gt_chk(g, 'S3-R01', 'RWAC 终端误差 <=30 urad', w.final_err, -Inf, 30*ur);
g = gt_chk(g, 'S3-R02', 'RWAC 末 60 s RMS', w.stab, -Inf, 2.0*ur);
g = gt_chk(g, 'S3-R03', 'RWAC 最大角速度', w.max_rate, -Inf, 0.15*dg);
g = gt_chk(g, 'S3-R04', '体轴力矩', w.max_bt, -Inf, 0.18);
g = gt_chk(g, 'S3-R05', '单轮力矩 <=0.1 N.m', w.max_wt, -Inf, p.rw_tmax);
g = gt_chk(g, 'S3-R06', '轮动量 <=30 N.m.s', w.max_wm, -Inf, p.rw_hmax);
g = gt_chk(g, 'S3-R07', '四元数模长误差', w.max_qe, -Inf, 1e-9);
g = gt_chk(g, 'S3-R08', '稳定时刻 [300,400] s', w.sett, 300, 400);
csv_w(fullfile(dd, 'stage3_rwac.csv'), {'time_s','q1','q2','q3','q4','wx','wy','wz', ...
    'tx','ty','tz','att_err_rad','wt1','wt2','wt3','wm1','wm2','wm3'}, ...
    [w.t, w.q, w.w, w.tau, w.ea, w.wht, w.whm]);
f = fig_new(9, 8);
a1 = subplot(3,1,1);
semilogy(w.t, max(w.ea/ur, 1e-4), 'b-', 'LineWidth', 1.2); hold on;
plot([0 w.t(end)], [30 30], 'r--');
ylabel('Attitude error [urad]'); grid on;
title('Stage 3-2: RWAC 3-axis quaternion rest-to-rest maneuver');
legend('error', '30 urad flight limit', 'Location', 'northeast');
a2 = subplot(3,1,2);
plot(w.t, w.w(:,1)/dg, 'r-', w.t, w.w(:,2)/dg, 'g-', w.t, w.w(:,3)/dg, 'b-', 'LineWidth', 0.9); hold on;
plot([0 w.t(end)], [0.15 0.15], 'k--', [0 w.t(end)], [-0.15 -0.15], 'k--');
ylabel('Rate [deg/s]'); grid on; legend('X', 'Y', 'Z', 'Orientation', 'horizontal');
a3 = subplot(3,1,3);
plot(w.t, w.wht(:,1), 'r-', w.t, w.wht(:,2), 'g-', w.t, w.wht(:,3), 'b-', 'LineWidth', 0.9); hold on;
plot([0 w.t(end)], [p.rw_tmax p.rw_tmax], 'k--', [0 w.t(end)], -[p.rw_tmax p.rw_tmax], 'k--');
ylabel('Wheel torque [N m]'); xlabel('Time [s]'); grid on;
legend('RWA-1', 'RWA-2', 'RWA-3', 'Orientation', 'horizontal');
set([a1 a2 a3], 'XLim', [0 w.t(end)]);
fig_sav(f, fullfile(fd, 'stage3_rwac.png'));

fprintf('--- 3.3 TVC 执行机构、晃动与挠性 ---\n');
v = s3_tvc();
g = gt_chk(g, 'S3-T01', 'EGA 时间常数 0.036 s', v.tau, 0.0324, 0.0396);
g = gt_chk(g, 'S3-T02', '晃动谱峰 0.05~0.14 Hz', v.slosh_pk, 0.05, 0.14);
g = gt_chk(g, 'S3-T03', '挠性谱峰 0.7 Hz', v.flex_pk, 0.686, 0.714);
g = gt_chk(g, 'S3-T04', 'TVC 末段峰值', v.fin_pk, -Inf, 0.5*mr);
g = gt_chk(g, 'S3-T05', 'EGA 摆角饱和', v.max_g, -Inf, 2.0*dg);
g = gt_chk(g, 'S3-T06', 'TVC 最大角速度', v.max_r, -Inf, 0.15*dg);
csv_w(fullfile(dd, 'stage3_tvc.csv'), {'time_s','theta_rad','rate_rad_s','gimbal_rad', ...
    'slosh','flex','cmd_rad','torque_Nm'}, [v.t, v.th, v.rt, v.gm, v.sl, v.fx, v.cmd, v.tq]);
csv_w(fullfile(dd, 'stage3_tvc_actuator_step.csv'), {'time_s','normalized_gimbal'}, [v.ts, v.ys]);
f = fig_new(9, 10);
subplot(4,1,1);
plot(v.t, v.th/mr, 'b-', 'LineWidth', 1); grid on;
ylabel('Attitude error [mrad]'); title('Stage 3-3: TVC actuator, slosh and flex coupling');
subplot(4,1,2);
plot(v.t, v.gm/dg, '-', 'Color', tabc('blue')); hold on;
plot(v.t, v.cmd/dg, 'r--'); grid on;
ylabel('Gimbal angle [deg]'); legend('Actual EGA', 'Commanded EGA');
subplot(4,1,3);
plot(v.t, v.sl, '-', 'Color', tabc('blue')); hold on;
plot(v.t, v.fx, '-', 'Color', tabc('orange')); grid on;
ylabel('Modal coord'); xlabel('Time [s]'); legend('Slosh 0.09 Hz', 'Flex  0.70 Hz');
subplot(4,1,4);
plot(v.ts, v.ys, 'g-', 'LineWidth', 1.5); hold on;
plot([0 v.ts(end)], [1 1]*(1 - exp(-1)), 'r--');
plot([0.036 0.036], [0 1], 'k:'); grid on;
ylabel('Normalized step response'); xlabel('Time [s]');
legend('step', '63.2%', 'tau=0.036 s', 'Location', 'southeast');
fig_sav(f, fullfile(fd, 'stage3_tvc.png'));

fprintf('--- 3.4 Huygens 探测器释放 ---\n');
r = s3_prb();
g = gt_chk(g, 'S3-P01', '探测器质量 320 kg', r.mass, 319, 321);
g = gt_chk(g, 'S3-P02', '分离速度 0.39 m/s', r.vsep, 0.38, 0.40);
g = gt_chk(g, 'S3-P03', '探测器自旋 8.1 rpm', r.rpm, 8.0, 8.2);
g = gt_chk(g, 'S3-P04', '初始角速度模 0.95 deg/s', r.r0, 0.93, 0.97);
g = gt_chk(g, 'S3-P05', '消旋完成时刻', r.damp, 300, 960);
g = gt_chk(g, 'S3-P06', '末端 X/Y 角速度', r.fxy, -Inf, 0.01*dg);
g = gt_chk(g, 'S3-P07', '末端 Z 自旋误差', r.fze, -Inf, 0.20*mr);
g = gt_chk(g, 'S3-P08', 'RCS 力矩包络', r.max_tq, -Inf, 0.173205081);
csv_w(fullfile(dd, 'stage3_probe_release.csv'), {'time_s','thx','thy','thz','rx','ry','rz', ...
    'tx','ty','tz','rn'}, [r.t, r.th, r.rt, r.tq, r.rn]);
f = fig_new(9, 8);
a1 = subplot(3,1,1);
plot(r.t, r.th(:,1)/mr, 'r-', r.t, r.th(:,2)/mr, 'g-', r.t, r.th(:,3)/mr, 'b-', 'LineWidth', 0.9);
ylabel('Attitude [mrad]'); grid on;
title('Stage 3-4: Huygens probe release, RCS rate damping');
legend('X', 'Y', 'Z', 'Orientation', 'horizontal');
a2 = subplot(3,1,2);
semilogy(r.t, max(r.rn/dg, 1e-9), 'b-', 'LineWidth', 1); ylabel('Rate norm [deg/s]'); grid on;
a3 = subplot(3,1,3);
plot(r.t, r.tq(:,1), 'r-', r.t, r.tq(:,2), 'g-', r.t, r.tq(:,3), 'b-', 'LineWidth', 0.9);
ylabel('RCS torque [N m]'); xlabel('Time [s]'); grid on;
legend('X', 'Y', 'Z', 'Orientation', 'horizontal');
set([a1 a2 a3], 'XLim', [0 r.t(end)]);
fig_sav(f, fullfile(fd, 'stage3_probe_release.png'));

fprintf('--- 3.5 独立复算 ---\n');
G = rw_geo();
g = gt_chk(g, 'S3-X01', '锥角复算', G.ang_deg, 54.7355, 54.7357);
g = gt_chk(g, 'S3-X02', '安装矩阵 |det|', abs(det(G.T)), 0.999999, 1.000001);
tv = (0:2000)'*1e-4;
yv = 1 - exp(-tv/0.036);
g = gt_chk(g, 'S3-X03', 'EGA 细网格时间常数', tv(find(yv >= 1 - exp(-1), 1)), 0.034, 0.038);
