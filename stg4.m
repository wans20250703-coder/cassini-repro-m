function g = stg4(dd, fd)
% STG4 Stage 4：估计器不确定度、SID 暂停外推、Titan 密度反演、HGA 电轴标定。
% 移植自 run_stage9.py（调用 run_stage8.py）。
% 修改：Titan 密度反演（理由见 s4_ttn.m）；新增：图 20/21 自旋工况、式 21 十字扫描、
% 式 17 IRU 标定、图 27 星敏感器标定、图 28 太阳敏感器比对。

g = gt_new('STAGE4');
ur = 1e-6; mr = 1e-3; dg = pi/180;

fprintf('--- 4.1 姿态估计器 ---\n');
e = s4_est();
g = gt_chk(g, 'S4-E01', '静止 sigma X 12 urad', e.qs(1), 10*ur, 14*ur);
g = gt_chk(g, 'S4-E02', '静止 sigma Y 3 urad', e.qs(2), 2*ur, 4*ur);
g = gt_chk(g, 'S4-E03', '静止 sigma Z 3 urad', e.qs(3), 2*ur, 4*ur);
g = gt_chk(g, 'S4-E04', '自旋 sigma X 120 urad', e.ss(1), 110*ur, 130*ur);
g = gt_chk(g, 'S4-E05', '自旋 sigma Y 30 urad', e.ss(2), 25*ur, 35*ur);
g = gt_chk(g, 'S4-E06', '自旋 sigma Z 30 urad', e.ss(3), 25*ur, 35*ur);
g = gt_chk(g, 'S4-E07', '停旋后 sigma Z 5 urad', e.ps(3), 4*ur, 6*ur);
g = gt_chk(g, 'S4-E08', '自旋角速度 3.89 mrad/s', max(e.sp), 3.88*mr, 3.90*mr);
g = gt_chk(g, 'S4-E09', '合成星更新间隔下限', min(e.ui), 1, 5);
g = gt_chk(g, 'S4-E10', '合成星更新间隔上限', max(e.ui), 1, 5);
g = gt_chk(g, 'S4-E11', '静止用星数 4~5', max(e.ns(e.t < 250)), 4, 5);
g = gt_chk(g, 'S4-E12', '协方差非负', e.cmin, 0, Inf);
g = gt_chk(g, 'S4-E13', 'HRG 分辨率 0.25 urad', e.hrg, 0.249*ur, 0.251*ur);
g = gt_chk(g, 'S4-E14', 'SRU 半视场 7.5 deg', e.fov, 7.49*dg, 7.51*dg);
csv_w(fullfile(dd, 'stage4_estimator.csv'), {'time_s','sigma_x_rad','sigma_y_rad','sigma_z_rad', ...
    'star_count','spin_rate_rad_s','star_update_interval_s'}, [e.t, e.sg, e.ns, e.sp, e.ui]);
f = fig_new(9, 7);
a1 = subplot(2,1,1);
patch([250 600 600 250], [0 0 130 130], [0.88 0.88 0.88], 'EdgeColor', 'none'); hold on;
plot(e.t, e.sg(:,1)/ur, 'r-', e.t, e.sg(:,2)/ur, 'g-', e.t, e.sg(:,3)/ur, 'b-', 'LineWidth', 1.1);
ylabel('Estimator 1-sigma [urad]'); grid on; set(gca, 'Layer', 'top');
title('Stage 4-1: Cassini attitude-estimator uncertainty');
legend('3.89 mrad/s spin', 'X', 'Y', 'Z', 'Orientation', 'horizontal', 'Location', 'northeast');
a2 = subplot(2,1,2);
plot(e.t, e.ns, '-', 'Color', tabc('purple')); hold on;
plot(e.t, e.ui, '-', 'Color', tabc('orange'));
ylabel('Count / seconds'); xlabel('Time [s]'); grid on;
legend('Stars used', 'Composite-update interval');
set([a1 a2], 'XLim', [0 900]);
fig_sav(f, fullfile(fd, 'stage4_estimator.png'));

fprintf('--- 4.2 SID 暂停期间陀螺外推 ---\n');
s = s4_sid();
g = gt_chk(g, 'S4-S01', '末端外推误差 <=5 urad', s.fin, -Inf, 5*ur);
g = gt_chk(g, 'S4-S02', '最大外推误差', s.mx, -Inf, 5.5*ur);
g = gt_chk(g, 'S4-S03', '剩余零偏 X', abs(s.rb(1)), -Inf, 0.002*ur);
g = gt_chk(g, 'S4-S04', '剩余零偏 Y', abs(s.rb(2)), -Inf, 0.002*ur);
g = gt_chk(g, 'S4-S05', '剩余零偏 Z', abs(s.rb(3)), -Inf, 0.002*ur);
g = gt_chk(g, 'S4-S06', '误差增长比 360/90 s', s.gr, 2, 5);
csv_w(fullfile(dd, 'stage4_sid_suspension.csv'), {'time_s','rate_x_rad_s','rate_y_rad_s', ...
    'rate_z_rad_s','error_x_rad','error_y_rad','error_z_rad','error_norm_rad'}, ...
    [s.t, s.rate, s.ae, s.en]);
f = fig_new(9, 7);
a1 = subplot(2,1,1);
plot(s.t, s.ae(:,1)/ur, 'r-', s.t, s.ae(:,2)/ur, 'g-', s.t, s.ae(:,3)/ur, 'b-', 'LineWidth', 0.9);
ylabel('Propagation error [urad]'); grid on;
title('Stage 4-2: Gyro propagation during SID suspension');
legend('X', 'Y', 'Z', 'Orientation', 'horizontal');
a2 = subplot(2,1,2);
plot(s.t, s.en/ur, 'k-', 'LineWidth', 1.1);
ylabel('Error norm [urad]'); xlabel('SID suspension duration [s]'); grid on;
set([a1 a2], 'XLim', [0 360]);
fig_sav(f, fullfile(fd, 'stage4_sid_suspension.png'));

fprintf('--- 4.3 Titan-5 大气密度反演（IV.J，式 32~36，图 36） ---\n');
r = s4_ttn();
g = gt_chk(g, 'S4-T01', '阻力系数 2.1±0.1', r.cd, 2.0, 2.2);
g = gt_chk(g, 'S4-T02', 'Titan 相对速度约 6 km/s', r.V, 5900, 6100);
g = gt_chk(g, 'S4-T03', '最近点高度 1027 km', r.hmin, 1026.5, 1027.5);
g = gt_chk(g, 'S4-T04', '最近点真实密度 6.8e-10', r.rtca, 6.79e-10, 6.81e-10);
g = gt_chk(g, 'S4-T05', '1150 km 密度（图36 约 1.25e-10）', r.r1150, 1.2e-10, 1.3e-10);
g = gt_chk(g, 'S4-T06', '最近点气动力矩 >0.4 N.m', r.Tmax, 0.4, Inf);
g = gt_chk(g, 'S4-T07', '推力器控制力矩 > 气动力矩', r.Tc/r.Tmax, 1, Inf);
g = gt_chk(g, 'S4-T08', '方法一最近点反演 6.8e-10', r.r1tca, 6.8e-10*0.95, 6.8e-10*1.05);
g = gt_chk(g, 'S4-T09', '方法二最近点反演', r.r2tca, 6.8e-10*0.95, 6.8e-10*1.05);
g = gt_chk(g, 'S4-T10', '方法一 RMS 相对误差（<=1150 km）', r.e1, -Inf, 0.10);
g = gt_chk(g, 'S4-T11', '方法二 RMS 相对误差（<=1150 km）', r.e2, -Inf, 0.10);
g = gt_chk(g, 'S4-T12', 'Y 轴姿态保持在 5 mrad 死区附近', r.thmax*1e3, -Inf, 6.0);
g = gt_chk(g, 'S4-T13', '重力梯度/气动力矩 <1%', r.tgg/r.Tmax, -Inf, 0.01);
csv_w(fullfile(dd, 'stage4_titan_density.csv'), {'time_s','altitude_km','velocity_m_s', ...
    'true_density_kg_m3','density_method1_kg_m3','density_method2_kg_m3','aero_torque_Nm', ...
    'torque_method1_Nm','torque_method2_Nm','theta_y_rad'}, [r.t, r.h, r.v, r.rho, r.r1, r.r2, r.Ta, r.T1, r.T2, r.th]);
f = fig_new(11, 5);
subplot(1,2,1);
m = r.h <= 1200;
ii = find(m); ii = ii(1:40:end);
plot(r.h(m), r.rho(m), 'k-', 'LineWidth', 1); hold on;
plot(r.h(ii), r.r1(ii), 'r.', 'MarkerSize', 10);
plot(r.h(ii), r.r2(ii), 'bo', 'MarkerSize', 4);
plot(r.hk, r.rk, 'ks', 'MarkerSize', 5);
grid on; xlim([1000 1200]); ylim([0 8e-10]);
xlabel('Altitude [km]'); ylabel('Density [kg/m3]');
legend('Profile (Fig 36 digitized)', 'Method 1 (onboard)', 'Method 2 (ground)', 'Fig 36 points');
title('Fig 36: Titan-5 atmospheric density');
subplot(1,2,2);
plot(r.t, r.Ta, 'k-', r.t, r.T1, 'r--', r.t, r.T2, 'b:', 'LineWidth', 1); grid on;
xlabel('Time from closest approach [s]'); ylabel('Y-axis aerodynamic torque [N m]');
legend('True', 'Method 1', 'Method 2'); title('Torque reconstructed from Eq. (33)');
fig_sav(f, fullfile(fd, 'stage4_titan_density.png'));

fprintf('--- 4.3b SID 暂停期间 Z 轴自旋（IV.D2，式 16，图 20/21） ---\n');
q = s4_spn();
g = gt_chk(g, 'S4-Z01', '自旋总转角 56548.7 mrad', q.ang*1e3, 56548.0, 56549.4);
g = gt_chk(g, 'S4-Z02', '自旋约 9 圈（Y 误差周期数）', q.ncy, 7, 10);
g = gt_chk(g, 'S4-Z03', 'SID 恢复时 Z 误差 35 mrad', q.ezs*1e3, 34.5, 35.5);
g = gt_chk(g, 'S4-Z04', 'Z 误差/转角 = 0.061%', q.ratio*100, 0.060, 0.063);
g = gt_chk(g, 'S4-Z05', 'Y 误差正弦幅值（图 20 约 0.005 mrad）', q.yamp*1e3, 0.003, 0.009);
g = gt_chk(g, 'S4-Z06', '式 16 方差预算 [mrad]', q.v16*1e3, 30, 40);
g = gt_chk(g, 'S4-Z07', 'SID 暂停 <5 h（飞行规则 e8）', q.tsid/3600, -Inf, 5);
g = gt_chk(g, 'S4-Z08', 'RWAC 10 min 后消除跳变 [rad]', q.czf, -Inf, 0.1e-3);
csv_w(fullfile(dd, 'stage4_sid_spin.csv'), {'time_s','spin_rate_rad_s','y_error_rad','z_knowledge_error_rad','z_control_error_rad'}, ...
    [q.t(1:10:end), q.wz(1:10:end), q.ey(1:10:end), q.ez(1:10:end), q.cz(1:10:end)]);
f = fig_new(9, 9);
subplot(2,1,1);
plot(q.t/3600, q.ey*1e3, 'r-'); grid on; xlim([0 5]); ylim([-0.02 0.015]);
xlabel('Hours (05-074)'); ylabel('mrad'); title('Fig 20: Y-axis attitude error (spinning, SID suspended)');
subplot(2,1,2);
plot(q.t/3600, q.cz*1e3, 'r-'); grid on; xlim([0 5]); ylim([-5 35]);
xlabel('Hours (05-074)'); ylabel('mrad'); title('Fig 21: Z-axis attitude control error (spinning, SID suspended)');
fig_sav(f, fullfile(fd, 'stage4_sid_spin.png'));

fprintf('--- 4.4 HGA 电轴标定 ---\n');
h = s4_hga();
g = gt_chk(g, 'S4-H01', '电轴矢量误差', h.cen, -Inf, 0.05*mr);
g = gt_chk(g, 'S4-H02', '电轴 X 误差', abs(h.ce(1)), -Inf, 0.04*mr);
g = gt_chk(g, 'S4-H03', '电轴 Y 误差', abs(h.ce(2)), -Inf, 0.04*mr);
g = gt_chk(g, 'S4-H04', '二次拟合 RMS [dB]', h.rms, -Inf, 0.020);
g = gt_chk(g, 'S4-H05', '二次拟合最大误差 [dB]', h.mx, -Inf, 0.040);
g = gt_chk(g, 'S4-H06', '设计矩阵秩 6', h.rk, 6, 6);
g = gt_chk(g, 'S4-H07', 'Hessian 最大特征值 <0', h.ev, -Inf, -1);
g = gt_chk(g, 'S4-H08', '拟合峰值信号 -84 dBm', h.pk, -84.05, -83.95);
g = gt_chk(g, 'S4-H09', '扫描信号跨度', h.sp, 1, Inf);
csv_w(fullfile(dd, 'stage4_hga_calibration.csv'), {'x_offset_rad','y_offset_rad','ideal_signal_dBm', ...
    'measured_signal_dBm','fitted_signal_dBm','fit_residual_dB'}, [h.x, h.y, h.id, h.ms, h.fs, h.fs - h.ms]);
Mg = reshape(h.ms, 21, 21).';
Fg = reshape(h.fs, 21, 21).';
f = fig_new(11, 4.8);
axes('Position', [0.07 0.12 0.36 0.74]);
contourf(h.GX, h.GY, Mg, 20, 'LineStyle', 'none'); hold on;
plot(h.tc(1)/mr, h.tc(2)/mr, 'wx', 'MarkerSize', 9, 'LineWidth', 2);
title('Measured HGA raster'); xlabel('X offset [mrad]'); ylabel('Y offset [mrad]');
legend('raster', 'Injected center');
cb = colorbar; ylabel(cb, 'Signal [dBm]');
axes('Position', [0.56 0.12 0.36 0.74]);
contourf(h.GX, h.GY, Fg, 20, 'LineStyle', 'none'); hold on;
plot(h.fc(1)/mr, h.fc(2)/mr, 'r+', 'MarkerSize', 10, 'LineWidth', 2);
title('Quadratic pattern fit'); xlabel('X offset [mrad]'); ylabel('Y offset [mrad]');
legend('fit', 'Fitted center');
cb = colorbar; ylabel(cb, 'Signal [dBm]');
colormap(parula_like());
ax0 = axes('Position', [0 0 1 1], 'Visible', 'off');
text(0.5, 0.95, 'Stage 4-4: HGA electrical-boresight calibration', 'Parent', ax0, ...
    'HorizontalAlignment', 'center', 'FontSize', 12, 'FontWeight', 'bold');
fig_sav(f, fullfile(fd, 'stage4_hga_calibration.png'));


fprintf('--- 4.5 HGA 十字扫描与式 (21) 梯度法（IV.E6，表 12） ---\n');
tb = [5578 4704; 5721 4224; 5472 3931; 4704 4592; 4882 1740; 5159 4678; 4618 634; ...
      5294 5147; 5072 3943; 4698 10180; 4934 3405; 4570 5075]*1e-7;
kb = [4613 3477; 5639 4064; 2880 2130; 5884 5469; 4507 9902; 6171 4018]*1e-7;
ex = zeros(12,1); ek = zeros(6,1); it = zeros(12,1);
for k = 1:12
    hx = s4_hgx(tb(k,:), 9.77e-3, 0.1, 100 + k);
    ex(k) = hx.err; it(k) = hx.it;
    if k == 11
        h11 = hx;
    end
end
for k = 1:6
    hk = s4_hgx(kb(k,:), 3.32e-3, 0.1, 200 + k);
    ek(k) = hk.err;
end
g = gt_chk(g, 'S4-X01', '表12 X 波段 12 次标定最大误差', max(ex)*1e3, -Inf, 0.02);
g = gt_chk(g, 'S4-X02', '表12 Ka 波段 6 次标定最大误差', max(ek)*1e3, -Inf, 0.02);
g = gt_chk(g, 'S4-X03', '式 21 梯度法收敛', double(all(it < 20000)), 1, 1);
g = gt_chk(g, 'S4-X04', '峰值功率 P 误差 [dB]', abs(h11.P - h11.P0), -Inf, 0.05);
g = gt_chk(g, 'S4-X05', '方向图参数 k 相对误差', abs(h11.k/h11.k0 - 1), -Inf, 0.02);
g = gt_chk(g, 'S4-X06', '十字扫描 ±0.5 deg 约 1.5 倍 HPBW', 1*pi/180/11.34e-3, 1.45, 1.6);
csv_w(fullfile(dd, 'stage4_hga_crossscan.csv'), {'calibration','bx_true_rad','by_true_rad','err_rad'}, ...
    [(1:12)', tb, ex]);
f = fig_new(11, 4.5);
subplot(1,2,1);
n1 = sum(h11.ty == 0);
plot(h11.tx(1:n1)*1e3, h11.H(1:n1), 'b.', h11.ty(n1+1:end)*1e3, h11.H(n1+1:end), 'r.'); hold on;
xx = (-9:0.1:9)'*1e-3;
plot(xx*1e3, h11.P - h11.k*((xx - h11.b(1)).^2 + h11.b(2)^2), 'b-', ...
     xx*1e3, h11.P - h11.k*((xx - h11.b(2)).^2 + h11.b(1)^2), 'r-');
grid on; xlabel('Offset [mrad]'); ylabel('Signal [dBm]');
legend('X leg', 'Y leg', 'Eq.20 fit X', 'Eq.20 fit Y', 'Location', 'south');
title('HGA cross scan (2004-03-16, X-band)');
subplot(1,2,2);
plot(tb(:,1)*1e3, tb(:,2)*1e3, 'ko', 'MarkerSize', 7); hold on;
plot(kb(:,1)*1e3, kb(:,2)*1e3, 'ms', 'MarkerSize', 7); grid on;
xlabel('b_X [mrad]'); ylabel('b_Y [mrad]'); legend('X-band (Table 12)', 'Ka-band (Table 12)', 'Location', 'northwest');
title('Calibrated HGA boresight offsets');
fig_sav(f, fullfile(fd, 'stage4_hga_crossscan.png'));

fprintf('--- 4.6 IRU 在轨标定（IV.E2，式 17，表 10，图 22） ---\n');
u = s4_iru();
g = gt_chk(g, 'S4-U01', '标度因数误差估计偏差 [%]', u.dE*100, -Inf, 0.002);
g = gt_chk(g, 'S4-U02', '失准估计偏差 [mrad]', u.dT*1e3, -Inf, 0.01);
g = gt_chk(g, 'S4-U03', '零偏估计偏差 [urad/s]', u.dB*1e6, -Inf, 0.005);
g = gt_chk(g, 'S4-U04', '表10 零偏均在 4.848 urad/s 内', max(abs(u.bs(:))), -Inf, 4.848);
g = gt_chk(g, 'S4-U05', '表10 A2/A3 标度因数 <0.25%', max(max(abs(u.sf(:,2:3)))), -Inf, 0.25);
g = gt_chk(g, 'S4-U06', '表10 A1 标度因数“刚好在内” [%]', max(u.sf(:,1)), 0.24, 0.2501 + 1e-9);
g = gt_chk(g, 'S4-U07', 'A3 零偏趋势 0.0009 urad/s/天', -u.sl3, 0.0007, 0.0011);
g = gt_chk(g, 'S4-U08', '按 0.0009/天外推 2008-07-01 A3 零偏', u.a3e, -5.05, -4.85);
fprintf('信息：按拟合斜率 A3 零偏越过 4.848 urad/s 的日期 %s\n', datestr(u.a3x, 'yyyy-mm-dd'));
g = gt_chk(g, 'S4-U09', '失准真值在 1.75 mrad 内', max(abs(u.Th(:)))*1e3, -Inf, 1.75);
csv_w(fullfile(dd, 'stage4_iru_calibration.csv'), {'axis','sf_true','sf_est','bias_true_rad_s','bias_est_rad_s'}, ...
    [(1:3)', u.E, u.Ee, u.B, u.Be]);

fprintf('--- 4.7 星敏感器标定（IV.E4，图 27） ---\n');
v = s4_sru();
g = gt_chk(g, 'S4-R01', '像元角分辨率 255.6 urad x 1024 = 15 deg', v.fov, 14.9, 15.1);
% 25 颗星、0.1 像元质心噪声下焦距估计的理论精度为 v.sig，门限取 3 sigma（论文只给 <9 um）
fprintf('信息：焦距估计理论 1 sigma %.2f um\n', v.sig*1e6);
g = gt_chk(g, 'S4-R02', '焦距误差估计偏差 / 理论 1 sigma', abs(v.dfe - v.df)/v.sig, -Inf, 3);
g = gt_chk(g, 'S4-R03', '焦距误差 <9 um', abs(v.dfe)*1e6, -Inf, 9);
g = gt_chk(g, 'S4-R04', '修正后残差均为亚像元', max(v.er2), -Inf, v.ifv);
g = gt_chk(g, 'S4-R05', '修正后多数残差 <100 urad', mean(v.er2 < 100e-6), 0.8, 1);
f = fig_new(7, 6.5);
th = linspace(0, 2*pi, 200);
plot(512 + 600*cos(th), 512 + 600*sin(th), 'k-', 512 + 512*cos(th), 512 + 512*sin(th), 'k--'); hold on;
sc = 128/100e-6;
for k = 1:numel(v.x0)
    plot([v.x0(k) v.x0(k) + v.ex(k)*sc], [v.y0(k) v.y0(k) + v.ey(k)*sc], 'b-');
    plot(v.x0(k) + v.ex(k)*sc, v.y0(k) + v.ey(k)*sc, 'b.');
    text(v.x0(k) + 8, v.y0(k), sprintf('%d', k), 'FontSize', 7);
end
plot([60 188], [-60 -60], 'k-', 'LineWidth', 1.5); text(60, -90, '100 urad error arrow', 'FontSize', 8);
axis equal; axis([-100 1124 -150 1124]); set(gca, 'YDir', 'reverse'); grid on;
xlabel('column position'); ylabel('row position');
title('Fig 27: StarID measurement accuracy (25 stars, before focal-length correction)');
fig_sav(f, fullfile(fd, 'stage4_sru_calibration.png'));

fprintf('--- 4.8 太阳敏感器 A/B 比对（IV.E7，图 28） ---\n');
w = s4_ssa();
g = gt_chk(g, 'S4-A01', 'U1 最大 A/B 差（图28 1.0 deg）', w.dab(1), 0.5, 2.0);
g = gt_chk(g, 'S4-A02', 'U2 最大 A/B 差（图28 1.05 deg）', w.dab(2), 0.5, 2.0);
g = gt_chk(g, 'S4-A03', 'A/B 差在 3~4 deg 可接受限内', max(w.dab), -Inf, 4);
g = gt_chk(g, 'S4-A04', 'SSA-A 与 IVP 差 <4 deg', max(w.dai), -Inf, 4);
g = gt_chk(g, 'S4-A05', 'SSA-B 与 IVP 差 <4 deg', max(w.dbi), -Inf, 4);
g = gt_chk(g, 'S4-A06', 'U 坐标变换正交', w.Torth, -Inf, 1e-15);
f = fig_new(7, 6.5);
plot(w.A(:,1), w.A(:,2), 'bo', 'MarkerSize', 5); hold on;
plot(w.B(:,1), w.B(:,2), 'm+', 'MarkerSize', 5);
plot([-40 40], [0 0], 'r-', [0 0], [-40 40], 'r-'); grid on; axis([-40 40 -40 40]);
xlabel('U1 (deg)'); ylabel('U2 (deg)'); legend('SSA-A', 'SSA-B', 'Location', 'southeast');
title('Fig 28: SUN in SSA-A/B FOV, U1/U2 sensor head frame');
fig_sav(f, fullfile(fd, 'stage4_ssa_compare.png'));


function c = parula_like()
% 近似 viridis 的 64 级色表（R2015a 与 Octave 通用，无需工具箱）。
k = [0.267 0.005 0.329; 0.283 0.141 0.458; 0.254 0.265 0.530; 0.207 0.372 0.553; ...
     0.164 0.471 0.558; 0.128 0.567 0.551; 0.135 0.659 0.518; 0.267 0.749 0.441; ...
     0.478 0.821 0.318; 0.741 0.873 0.150; 0.993 0.906 0.144];
x = linspace(0, 1, size(k,1));
xi = linspace(0, 1, 64);
c = [interp1(x, k(:,1), xi)', interp1(x, k(:,2), xi)', interp1(x, k(:,3), xi)'];
