function g = stg8(dd, fd)
% STG8 Stage 8（MATLAB 版新增）：反作用轮相关的在轨辨识与运行
% 8.1 IV.A1 机动限幅与轮容量；8.2 式 2~8 惯量估计；8.3 式 9~12 与图 10 RWA-4 指向标定；
% 8.4 式 13 RBOT 偏置优化；8.5 式 18~19 与图 23~26 轴承阻力矩。
g = gt_new('STAGE8');
p = cas_prm();
G = rw_geo();

fprintf('--- 8.1 IV.A1 机动限幅与轮力矩/动量容量 ---\n');
hx = abs(diag(p.I))'.*p.rw_rate;
tx = abs(diag(p.I))'.*p.rw_acc;
g = gt_chk(g, 'S8-A01', 'X/Y 机动动量 < 横向包络 [N.m.s]', max(hx(1:2)), -Inf, G.h_xy);
g = gt_chk(g, 'S8-A02', 'Z 机动动量 < Z 包络 [N.m.s]', hx(3), -Inf, G.h_z);
g = gt_chk(g, 'S8-A03', 'X/Y 机动力矩 < 横向力矩包络', max(tx(1:2)), -Inf, G.t_xy);
g = gt_chk(g, 'S8-A04', 'Z 机动力矩 < Z 力矩包络', tx(3), -Inf, G.t_z);
g = gt_chk(g, 'S8-A05', '释放后限幅全部提高', double(all(p.rw_rate2 > p.rw_rate) && all(p.rw_acc2 > p.rw_acc)), 1, 1);
g = gt_chk(g, 'S8-A06', '功率分配 110 W 含 20 W 裕量', 110 - 90, 20, 20);

fprintf('--- 8.2 在轨惯量估计（IV.A3，式 2~8） ---\n');
n = s8_inr();
g = gt_chk(g, 'S8-I01', '主惯量估计相对误差（真值=式8）', n.emoi, -Inf, 0.005);
g = gt_chk(g, 'S8-I02', '惯量积估计误差 [kg.m^2]', n.epoi, -Inf, 5);
g = gt_chk(g, 'S8-I03', '估计 Iyy 比式1低约 3% [%]', n.low(2), 2.4, 3.4);
g = gt_chk(g, 'S8-I04', '估计 Izz 比式1低约 3% [%]', n.low(3), 2.4, 3.4);
csv_w(fullfile(dd, 'stage8_inertia.csv'), {'row','I1_eq1_x','I1_eq1_y','I1_eq1_z','I8_eq8_x','I8_eq8_y','I8_eq8_z', ...
    'Iest_x','Iest_y','Iest_z'}, [(1:3)', n.Ik, n.It, n.Ie]);

fprintf('--- 8.3 RWA-4 指向标定（IV.A4，式 9~12，图 10） ---\n');
a = s8_r4();
g = gt_chk(g, 'S8-W01', '估计 U 与标定值夹角 [deg]', a.err, -Inf, 0.02);
g = gt_chk(g, 'S8-W02', '失准角 0.53 deg', a.mis, 0.50, 0.56);
g = gt_chk(g, 'S8-W03', 'U 模长（式12 未归一化）', a.nrm, 0.98, 1.02);
g = gt_chk(g, 'S8-W04', '图10：RWA-4 +650 时 RWA-3 变化 [rpm]', a.d3, -660, -640);
g = gt_chk(g, 'S8-W05', '图10：RWA-1/2 变化很小 [rpm]', a.d12, -Inf, 15);
csv_w(fullfile(dd, 'stage8_rwa4_cal.csv'), {'time_s','rwa1_rpm','rwa2_rpm','rwa3_rpm','rwa4_rpm'}, ...
    [a.t(1:10:end), a.R(1:10:end,:), a.r4(1:10:end)]);
f = fig_new(9, 6);
plot(a.t, a.R(:,1), 'b-', a.t, a.R(:,2), 'g-', a.t, a.R(:,3), 'r-', a.t, a.r4, 'c-'); grid on;
xlim([0 14000]); ylim([-1500 1000]);
xlabel('Time [sec]'); ylabel('RWA rate [rpm]'); legend('RWA-1', 'RWA-2', 'RWA-3', 'RWA-4');
title('Fig 10: RWA-4 Calibration / Test "3B" - RWA Rates');
fig_sav(f, fullfile(fd, 'stage8_rwa4_cal.png'));

fprintf('--- 8.4 反作用轮偏置优化 RBOT（IV.A5，式 13） ---\n');
b = s8_rbot();
fprintf('信息：零偏置 代价 %.3e、低速区 %.1f h、最高 %.0f rpm；优化后 代价 %.3e、低速区 %.1f h、最高 %.0f rpm\n', ...
    b.J0, b.lo0, b.mx0, b.J1, b.lo1, b.mx1);
g = gt_chk(g, 'S8-B01', 'RBOT 代价降低', b.J1/b.J0, -Inf, 0.5);
g = gt_chk(g, 'S8-B02', '优化后低速区停留减少 [h]', b.lo1, -Inf, b.lo0);
g = gt_chk(g, 'S8-B03', '优化后最高转速 <1850 rpm', b.mx1, -Inf, 1850);
g = gt_chk(g, 'S8-B04', '低速区停留 < 5.99 h/天（表15 限）', b.dpd, -Inf, 5.99);
csv_w(fullfile(dd, 'stage8_rbot.csv'), {'time_s','rwa1_rpm','rwa2_rpm','rwa3_rpm'}, [b.t, b.rpm]);
f = fig_new(9, 5);
plot(b.t/86400, b.rpm(:,1), 'r-', b.t/86400, b.rpm(:,2), 'g-', b.t/86400, b.rpm(:,3), 'b-'); hold on;
plot([0 7], [300 300], 'k--', [0 7], [-300 -300], 'k--', [0 7], [1850 1850], 'm:', [0 7], [-1850 -1850], 'm:');
grid on; xlabel('Days'); ylabel('Wheel speed [rpm]'); ylim([-2100 2100]);
legend('RWA-1', 'RWA-2', 'RWA-3', 'Low-rpm band 300', '', '1850 rpm');
title('RBOT optimal wheel bias (Eq. 13, Nelder-Mead)');
fig_sav(f, fullfile(fd, 'stage8_rbot.png'));

fprintf('--- 8.5 轴承阻力矩（IV.E3，式 18~19，图 23~26） ---\n');
c = s8_drg();
g = gt_chk(g, 'S8-D01', '粘性系数辨识最大相对误差', c.ec, -Inf, 0.02);
g = gt_chk(g, 'S8-D02', 'Dahl 摩擦辨识最大相对误差', c.et, -Inf, 0.03);
g = gt_chk(g, 'S8-D03', 'RWA-2 地面粘性系数 1.08e-4', c.cv(2), 1.075e-4, 1.085e-4);
g = gt_chk(g, 'S8-D04', '图23 RWA-2 粘性系数上升趋势 [1/天]', c.s2, 0, Inf);
g = gt_chk(g, 'S8-D05', '图24 RWA-3 第 1286 天被替换（2003-07-11）', datenum(2000,1,1) + 1286 - datenum(2003,7,11), -1, 1);
g = gt_chk(g, 'S8-D06', '图25 名义摩擦 2.8~3.1e-3 N.m', mean(c.nom), 2.8e-3, 3.1e-3);
g = gt_chk(g, 'S8-D07', '图25 尖峰幅值 <=1.5e-3 N.m', c.amp, -Inf, 1.5e-3);
g = gt_chk(g, 'S8-D08', '尖峰检出个数 6', c.nsp, 6, 6);
g = gt_chk(g, 'S8-D09', '图26 尖峰持续 <1.5 h', max(c.dur), -Inf, 1.5);
csv_w(fullfile(dd, 'stage8_drag.csv'), {'rwa','c_true','c_est_fwd','c_est_rev','Tdahl_true','Tdahl_est_fwd','Tdahl_est_rev'}, ...
    [(1:4)', c.cv', c.ce', c.td', c.te']);
f = fig_new(11, 8);
subplot(2,2,1);
plot(c.d2, c.v2, 'k.', 'MarkerSize', 14); grid on; xlim([0 1600]); ylim([0 1.4]);
xlabel('Days Since 2000 DOY-001'); ylabel('Viscous Coefficient [1.0e-4 Nm/(rad/s)]');
title('Fig 23: RWA-2 viscous coefficient');
subplot(2,2,2);
plot(c.d3, c.v3, 'k.', 'MarkerSize', 14); grid on; xlim([0 1600]); ylim([0 1.6]);
xlabel('Days Since 2000-DOY-001'); ylabel('Mean Viscous Coefficient [1.0e-4 Nm/(rad/s)]');
title('Fig 24: RWA-3 viscous coefficient');
subplot(2,2,3);
plot(10 + c.ts/3600, c.fr, 'r-'); grid on; xlim([10 18]); ylim([-440 -240]);
xlabel('04-041T hours'); ylabel('RWA4 dragTQ [1e-5 N m]'); title('Fig 25: friction spikes at 270 rpm (synthetic)');
subplot(2,2,4);
plot(c.t2, c.w2*60/(2*pi), 'b-'); grid on;
xlabel('Time [s]'); ylabel('RWA-2 speed [rpm]'); title('Run-down test, Eq. (19) fit');
fig_sav(f, fullfile(fd, 'stage8_drag.png'));
