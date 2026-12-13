function g = stg4(dd, fd)
% STG4 Stage 4：估计器不确定度、SID 暂停外推、Titan 密度反演、HGA 电轴标定。
% 移植自 run_stage9.py（调用 run_stage8.py）。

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

fprintf('--- 4.3 Titan 大气密度反演 ---\n');
r = s4_ttn();
g = gt_chk(g, 'S4-T01', '阻力系数 2.1±0.1', r.cd, 2.0, 2.2);
g = gt_chk(g, 'S4-T02', '最小相对速度', r.vmin, 5800, 6100);
g = gt_chk(g, 'S4-T03', '最大相对速度 6 km/s', r.vmax, 5900, 6100);
g = gt_chk(g, 'S4-T04', '密度全为正', r.pos, 1, Inf);
g = gt_chk(g, 'S4-T05', '密度 RMS 相对误差', r.drms, -Inf, 0.012);
g = gt_chk(g, 'S4-T06', '力矩正反闭合', r.trms, -Inf, 1e-12);
g = gt_chk(g, 'S4-T07', '峰值时刻偏移', abs(r.tpk), -Inf, 20);
g = gt_chk(g, 'S4-T08', '最近点密度 6.8e-10', r.pk, 5.4e-10, 7.2e-10);
g = gt_chk(g, 'S4-T09', '剖面对称性', r.sym, -Inf, 0.025);
csv_w(fullfile(dd, 'stage4_titan_density.csv'), {'time_s','altitude_km','velocity_m_s', ...
    'true_density_kg_m3','reconstructed_density_kg_m3','true_torque_Nm','observed_torque_Nm', ...
    'reconstructed_torque_Nm','density_relative_error'}, [r.t, r.h, r.v, r.rho, r.rr, r.tt, r.to, r.tr, r.de]);
f = fig_new(9, 9);
a1 = subplot(3,1,1);
plot(r.t, r.h, '-', 'Color', tabc('blue'), 'LineWidth', 1.1); grid on;
ylabel('Altitude [km]'); title('Stage 4-3: Titan atmospheric-density reconstruction');
a2 = subplot(3,1,2);
semilogy(r.t, r.rho, 'k-', 'LineWidth', 1.2); hold on;
semilogy(r.t, r.rr, '--', 'Color', tabc('red'), 'LineWidth', 1.0); grid on;
ylabel('Density [kg/m^3]'); legend('Input density', 'Reconstructed density');
a3 = subplot(3,1,3);
plot(r.t, r.to*1e6, '-', 'Color', tabc('green'), 'LineWidth', 1.0); hold on;
plot(r.t, r.tr*1e6, '--', 'Color', tabc('orange'), 'LineWidth', 1.0); grid on;
ylabel('Aerodynamic torque [uN m]'); xlabel('Time from closest approach [s]');
legend('Observed', 'Reconstructed');
set([a1 a2 a3], 'XLim', [-900 900]);
fig_sav(f, fullfile(fd, 'stage4_titan_density.png'));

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


function c = parula_like()
% 近似 viridis 的 64 级色表（R2015a 与 Octave 通用，无需工具箱）。
k = [0.267 0.005 0.329; 0.283 0.141 0.458; 0.254 0.265 0.530; 0.207 0.372 0.553; ...
     0.164 0.471 0.558; 0.128 0.567 0.551; 0.135 0.659 0.518; 0.267 0.749 0.441; ...
     0.478 0.821 0.318; 0.741 0.873 0.150; 0.993 0.906 0.144];
x = linspace(0, 1, size(k,1));
xi = linspace(0, 1, 64);
c = [interp1(x, k(:,1), xi)', interp1(x, k(:,2), xi)', interp1(x, k(:,3), xi)'];
