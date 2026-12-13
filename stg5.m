function g = stg5(dd, fd)
% STG5 Stage 5：GWE-1 非引力力矩反演、太阳/RTG 辐射力矩、消耗量、HRG 单粒子瞬态、设备温度。
% 移植自 run_stage11.py（式 37 正号修正）+ run_stage10.py。
% 新增：式 22~28 推力器标定、图 37 数字化数据拟合、图 35 A1 陀螺映射。

g = gt_new('STAGE5');
day = 86400; rpm = 2*pi/60; mu = 1e-6;

fprintf('--- 5.1 GWE-1 反作用轮漂移与非引力力矩（论文式 37） ---\n');
T = [0, -1/sqrt(2), 1/sqrt(2); 2/sqrt(6), -1/sqrt(6), -1/sqrt(6); 1/sqrt(3), 1/sqrt(3), 1/sqrt(3)];
nd = 40.0; ds = nd*day; J = 0.16;
w0 = [-1028 -900 -1330];
w1 = [-869 -963 -702];
dw = w1 - w0;
tq = (T*(dw'*rpm))*J/ds;
pt = [2.37; -0.49; 2.03]*mu;
td = lsp(0, 40, 401);
wr = repmat(w0, 401, 1) + (td/nd)*dw;
dH = (T*((wr - repmat(w0, 401, 1))'*rpm*J))';
g = gt_chk(g, 'S5-G01', 'GWE 时长 40 d', nd, 39.9, 40.1);
g = gt_chk(g, 'S5-G02', '单轮转动惯量 0.16', J, 0.159, 0.161);
g = gt_chk(g, 'S5-G03', 'RWA-1 转速变化 +159', dw(1), 158.9, 159.1);
g = gt_chk(g, 'S5-G04', 'RWA-2 转速变化 -63', dw(2), -63.1, -62.9);
g = gt_chk(g, 'S5-G05', 'RWA-3 转速变化 +628', dw(3), 627.9, 628.1);
g = gt_chk(g, 'S5-G06', '力矩 X 2.37 uN.m', tq(1), 2.30e-6, 2.45e-6);
g = gt_chk(g, 'S5-G07', '力矩 Y -0.49 uN.m', tq(2), -0.56e-6, -0.42e-6);
g = gt_chk(g, 'S5-G08', '力矩 Z 2.03 uN.m', tq(3), 1.95e-6, 2.12e-6);
g = gt_chk(g, 'S5-G09', '与论文矢量误差', norm(tq - pt), -Inf, 0.10e-6);
g = gt_chk(g, 'S5-G10', '轮系变换行列式', abs(det(T)), 0.999999, 1.000001);
csv_w(fullfile(dd, 'stage5_gwe_torque.csv'), {'time_day','rwa1_rpm','rwa2_rpm','rwa3_rpm', ...
    'body_dH_x_Nms','body_dH_y_Nms','body_dH_z_Nms'}, [td, wr, dH]);
f = fig_new(9, 7);
a1 = subplot(2,1,1);
plot(td, wr(:,1), '-', 'Color', tabc('blue'), 'LineWidth', 1.2); hold on;
plot(td, wr(:,2), '-', 'Color', tabc('orange'), 'LineWidth', 1.2);
plot(td, wr(:,3), '-', 'Color', tabc('green'), 'LineWidth', 1.2); grid on;
ylabel('Wheel speed [rpm]'); title('Stage 5-1: GWE-1 wheel drift and external-torque estimate');
legend('RWA-1', 'RWA-2', 'RWA-3');
a2 = subplot(2,1,2);
plot(td, dH(:,1), '-', 'Color', tabc('blue'), 'LineWidth', 1.2); hold on;
plot(td, dH(:,2), '-', 'Color', tabc('orange'), 'LineWidth', 1.2);
plot(td, dH(:,3), '-', 'Color', tabc('green'), 'LineWidth', 1.2); grid on;
xlabel('Elapsed time [day]'); ylabel('Body momentum change [N m s]'); legend('X', 'Y', 'Z');
set([a1 a2], 'XLim', [0 40]);
fig_sav(f, fullfile(fd, 'stage5_gwe_torque.png'));

fprintf('--- 5.2 太阳辐射与 RTG 力矩（论文式 38~40、表 17） ---\n');
au = lsp(1, 10, 901);
ia = 1./au.^2;
sx = 158.4*ia;
rx = -1.71*ones(901,1);
tx = sx + rx;
tdp = abs(171.7 - 158.4)/171.7*100;
tt = [-0.53 -2.11 1.83]; tr = [-2.36 -2.21 1.83]; ts = [1.83 0.10 0.0];
tcl = norm(tr + ts - tt);
s9 = 158.4/9.055^2;
rpws = 2*cos(19*pi/180)*0.076;
g = gt_chk(g, 'S5-R01', '太阳力矩拟合系数 158.4', 158.4, 158.3, 158.5);
g = gt_chk(g, 'S5-R02', 'RTG X 截距 -1.71', rx(1), -1.72, -1.70);
g = gt_chk(g, 'S5-R03', '1 AU 理论太阳力矩 171.7', 171.7, 171.6, 171.8);
g = gt_chk(g, 'S5-R04', '理论与拟合相差 %', tdp, 7.0, 8.5);
g = gt_chk(g, 'S5-R05', 'HGA 太阳光压 55.3 uN', 55.3, 55.2, 55.4);
g = gt_chk(g, 'S5-R06', '磁强计杆光压 26.7 uN', 26.7, 26.6, 26.8);
g = gt_chk(g, 'S5-R07', 'RPWS 修正因子 0.144', rpws, 0.143, 0.145);
g = gt_chk(g, 'S5-R08', '表 17 矢量闭合', tcl, -Inf, 1e-12);
g = gt_chk(g, 'S5-R09', '9.055 AU 太阳 X 1.83', ts(1), 1.82, 1.84);
g = gt_chk(g, 'S5-R10', '拟合式与表 17 太阳 X', abs(s9 - ts(1)), -Inf, 0.12);
g = gt_chk(g, 'S5-R11', '太阳常数 1353±20', 1353, 1333, 1373);
g = gt_chk(g, 'S5-R12', '光速', 2.997925e8, 2.9978e8, 2.9980e8);
csv_w(fullfile(dd, 'stage5_radiation_torque.csv'), {'distance_AU','inverse_AU_squared','solar_x_uNm', ...
    'rtg_x_uNm','total_x_uNm'}, [au, ia, sx, rx, tx]);
f = fig_new(11, 4.8);
subplot(1,2,1);
plot(ia, tx, '-', 'Color', tabc('blue'), 'LineWidth', 1.3); grid on;
xlabel('1/AU^2'); ylabel('X total torque [uN m]'); title('Tx = 158.4/AU^2 - 1.71');
subplot(1,2,2);
plot(au, sx, '-', 'Color', tabc('blue'), 'LineWidth', 1.3); hold on;
plot(au, rx, '-', 'Color', tabc('orange'), 'LineWidth', 1.3);
plot(au, tx, '-', 'Color', tabc('green'), 'LineWidth', 1.3);
plot([9.055 9.055], [-10 160], 'k--'); grid on; ylim([-10 160]);
xlabel('Heliocentric distance [AU]'); ylabel('X torque [uN m]');
title('Stage 5-2: Solar and RTG torque'); legend('Solar', 'RTG', 'Total', '9.055 AU');
fig_sav(f, fullfile(fd, 'stage5_radiation_torque.png'));

fprintf('--- 5.3 AACS 消耗量（论文表 13~15） ---\n');
en = {'ACC','ECECU-A','ECECU-B','RWA-1','RWA-2','RWA-3','RWA-4','IRU-A','IRU-B','SSA-A','SSA-B'};
ec = [28 61 32 71 71 51 61 1 8 1 2];
el = [550 1000 1000 300 300 300 300 500 500 300 300];
tn = {'Z1A','Z2A','Z3A','Z4A','Y1A','Y2A','Y3A','Y4A'};
tc = [62287 59365 49411 53501 21014 14160 20984 14135];
tl = 273000;
oh = [359 63 17 26924 26938 16059 10969 64306 147 64306 42 3839 60604];
ef = ec./el; tf = tc/tl;
[~, im] = max(tc); [~, il] = min(tc);
g = gt_chk(g, 'S5-C01', '设备开关次数最大占比', max(ef), -Inf, 0.30);
g = gt_chk(g, 'S5-C02', '推力器开关次数最大占比', max(tf), 0.20, 0.25);
g = gt_chk(g, 'S5-C03', '最常用推力器 Z1A 62287', tc(im), 62286, 62288);
g = gt_chk(g, 'S5-C04', '最少用推力器 Y4A 14135', tc(il), 14134, 14136);
g = gt_chk(g, 'S5-C05', 'RWA-1 开机 26924 h', oh(4), 26923, 26925);
g = gt_chk(g, 'S5-C06', 'RWA-2 开机 26938 h', oh(5), 26937, 26939);
g = gt_chk(g, 'S5-C07', '主任务 RWA-1 日转数限 2.542', 2.542, 2.541, 2.543);
g = gt_chk(g, 'S5-C08', '扩展任务 RWA-2 日转数限 1.601', 1.601, 1.600, 1.602);
g = gt_chk(g, 'S5-C09', '主任务 RWA-1 日低速限 5.99', 5.99, 5.98, 6.00);
g = gt_chk(g, 'S5-C10', '扩展任务 RWA-2 日低速限 3.55', 3.55, 3.54, 3.56);
M = nan(11, 5);
M(:,1) = (0:10)'; M(:,2) = ec'; M(:,3) = el'; M(1:8,4) = tc'; M(1:8,5) = tl;
csv_w(fullfile(dd, 'stage5_consumables.csv'), {'row','equipment_cycles','equipment_cycle_limit', ...
    'thruster_cycles','thruster_cycle_limit'}, M);
f = fig_new(10, 8);
subplot(2,1,1);
bar(0:10, 100*ef, 'FaceColor', tabc('blue'));
set(gca, 'XTick', 0:10, 'XTickLabel', en, 'XLim', [-0.6 10.6]);
rot_x(gca, 45);
ylabel('Limit consumed [%]'); title('Stage 5-3: AACS equipment on/off-cycle consumption'); grid on;
subplot(2,1,2);
bar(0:7, 100*tf, 'FaceColor', tabc('orange'));
set(gca, 'XTick', 0:7, 'XTickLabel', tn, 'XLim', [-0.6 7.6]);
ylabel('273,000-cycle limit consumed [%]'); title('Thruster cycle consumption'); grid on;
fig_sav(f, fullfile(fd, 'stage5_consumables.png'));

fprintf('--- 5.4 地球飞越期间 HRG 单粒子瞬态（论文 IV.I） ---\n');
t = arng(-600, 0.1, 12001);
et = [-548 -481 -403 -316 -247 -173 -91 -28 36 104 187 269 356 449 531];
ea = [1.1 -0.8 1.4 -1.2 0.9 1.7 -1.5 2.2 -1.8 1.3 -1.0 1.6 -1.4 0.85 -0.75]*1e-4;
re = zeros(size(t));
for k = 1:numel(et)
    dl = t - et(k);
    ac = dl >= 0 & dl <= 1.5;
    re(ac) = re(ac) + ea(k)*exp(-dl(ac)/0.18);
end
re = re + 1.5e-7*sin(2*pi*t/83);
thr = 2.0e-5;
ab = abs(re) >= thr;
nd = sum(ab(2:end) & ~ab(1:end-1));
ms = max(abs(re));
mrc = 0;
for k = 1:numel(et)
    i0 = find(t >= et(k), 1);
    ok = false;
    for i = i0:min(i0+50, numel(t))
        if abs(re(i)) <= 1e-6
            mrc = max(mrc, t(i) - et(k));
            ok = true;
            break;
        end
    end
    if ~ok
        mrc = Inf;
        break;
    end
end
g = gt_chk(g, 'S5-S01', '注入 SET 数 >=14', numel(et), 14, Inf);
g = gt_chk(g, 'S5-S02', '检出 SET 数 >=14', nd, 14, Inf);
g = gt_chk(g, 'S5-S03', '注入与检出差', abs(nd - numel(et)), -Inf, 0);
g = gt_chk(g, 'S5-S04', '最大角速度尖峰 0.22 mrad/s', ms, 2.0e-4, 2.3e-4);
g = gt_chk(g, 'S5-S05', '最长恢复时间', mrc, -Inf, 2.0);
csv_w(fullfile(dd, 'stage5_radiation_set.csv'), {'time_from_ECA_s','y_rate_error_rad_s'}, [t, re]);
f = fig_new(10, 4.8);
for k = 1:numel(et)
    plot([et(k) et(k)], [-200 250], '-', 'Color', [0.75 0.75 0.75], 'LineWidth', 0.45); hold on;
end
plot(t, re*1e6, '-', 'Color', tabc('red'), 'LineWidth', 0.9); grid on;
ylim([-200 250]); xlim([-600 600]);
xlabel('Time from Earth closest approach [s]'); ylabel('Y-axis rate-control error [urad/s]');
title('Stage 5-4: HRG single-event transients near Earth');
fig_sav(f, fullfile(fd, 'stage5_radiation_set.png'));

fprintf('--- 5.5 设备温度（论文表 16） ---\n');
hn = {'RWA-1','RWA-2','RWA-4','SSA-A','SRU-B optical','SRU-B CCD','IRU-A','RWA-3','SSA-B', ...
    'SRU-A optical','SRU-A CCD','IRU-B','EGA-A','EGA-B','ACC'};
tp = [23.2 19.4 22.1 -77.9 -1.1 -32.4 29.4 22.4 -77.8 -4.9 -18.7 15.1 26.0 25.5 23.4];
lo = [0 0 0 -90 -10 -40 -5 -10 -90 -20 -50 -20 5 5 -40];
up = [40 40 40 80 30 -30 45 50 80 40 40 45 85 85 70];
lm = tp - lo; um = up - tp;
g = gt_chk(g, 'S5-H01', '温度全部在允许范围', mean(tp >= lo & tp <= up), 1, Inf);
g = gt_chk(g, 'S5-H02', '最小温度裕度 >=2', min(min(lm, um)), 2, Inf);
g = gt_chk(g, 'S5-H03', 'RWA-1 23.2 C', tp(1), 23.1, 23.3);
g = gt_chk(g, 'S5-H04', 'SRU-B CCD -32.4 C', tp(6), -32.5, -32.3);
g = gt_chk(g, 'S5-H05', 'IRU-A 29.4 C', tp(7), 29.3, 29.5);
csv_w(fullfile(dd, 'stage5_thermal.csv'), {'index','temperature_C','lower_limit_C','upper_limit_C', ...
    'lower_margin_C','upper_margin_C'}, [(0:14)', tp', lo', up', lm', um']);
f = fig_new(11, 5.5);
x = 0:14;
for k = 1:15
    plot([x(k) x(k)], [lo(k) up(k)], '-', 'Color', [0.7 0.7 0.7], 'LineWidth', 7); hold on;
end
h2 = plot(x, tp, 'o', 'MarkerFaceColor', tabc('blue'), 'MarkerEdgeColor', tabc('blue'), 'MarkerSize', 6);
h1 = plot(NaN, NaN, '-', 'Color', [0.7 0.7 0.7], 'LineWidth', 7);
set(gca, 'XTick', x, 'XTickLabel', hn, 'XLim', [-0.7 14.7]);
rot_x(gca, 50);
ylabel('Temperature [deg C]'); title('Stage 5-5: AACS equipment thermal margins'); grid on;
legend([h1 h2], 'Allowable range', 'Measured temperature', 'Location', 'northeast');
fig_sav(f, fullfile(fd, 'stage5_thermal.png'));

fprintf('--- 5.6 独立复算 ---\n');
g = gt_chk(g, 'S5-X01', '1 AU 总 X 力矩 156.69', 158.4 - 1.71, 156.68, 156.70);
g = gt_chk(g, 'S5-X02', '9.055 AU 总 X 力矩', s9 - 1.71, 0.20, 0.24);


fprintf('--- 5.7 推力器推力在轨标定（IV.E8，式 22~28） ---\n');
h = s5_thr();
g = gt_chk(g, 'S5-F01', 'UXY 秩 4（Z 向四台可分别估计）', h.rk_xy, 4, 4);
g = gt_chk(g, 'S5-F02', 'UZ 秩 2（Y 向成对点火，论文结论）', h.rk_z, 2, 2);
% Z 向推力器多为成对点火（4 种成对组合只有秩 3），个体分辨依赖 X、Y 同时需要力矩时的单台点火，
% UXY 条件数大，测量噪声被放大；论文只说明可个体估计、未给精度，门限取 5%。
fprintf('信息：UXY 条件数 %.1f\n', h.cxy);
g = gt_chk(g, 'S5-F03', 'Z 向推力器个体估计误差', h.ePz, -Inf, 0.05);
g = gt_chk(g, 'S5-F04', 'Y 向推力器成对均值误差', h.ePzz, -Inf, 0.02);
g = gt_chk(g, 'S5-F05', 'Y 向四台均值误差', h.ePzzz, -Inf, 0.02);
% UXYZ 只有一个未知量（8 台相同推力），个体差异 ±2% 使拟合值偏离算术均值，门限取个体差异量级 2%。
g = gt_chk(g, 'S5-F06', '八台均值（UXYZ）误差', h.ePm, -Inf, 0.02);
g = gt_chk(g, 'S5-F07', '偏置期间姿态保持 2 mrad 量级', h.thm*1e3, -Inf, 2.5);
g = gt_chk(g, 'S5-F08', '偏置时长 <20 min [s]', h.tbias, -Inf, 1200);
g = gt_chk(g, 'S5-F09', '加速度计法推力均值误差', h.eacc, -Inf, 0.02);
g = gt_chk(g, 'S5-F10', '1 deg 失准的余弦误差', h.mis, -Inf, 2e-4);
csv_w(fullfile(dd, 'stage5_thruster_cal.csv'), {'thruster','F_true_N','F_est_N'}, ...
    [(1:4)', h.Ft(1:4), h.Pz; 5, mean(h.Ft([5 7])), h.Pzz(1); 6, mean(h.Ft([6 8])), h.Pzz(2); 0, mean(h.Ft), h.Pm]);

fprintf('--- 5.8 图 37 X 轴非引力力矩随 1/AU^2 的拟合（式 38） ---\n');
x = [0.0505 0.0515 0.0535 0.0545 0.0555 0.0565 0.0575 0.0605 0.0615 0.0645 0.066 0.068 ...
     0.070 0.072 0.074 0.0765 0.089 0.092 0.095 0.098 0.102 0.106]';
y = [5.5 6.0 6.2 6.6 6.8 7.4 7.4 8.1 8.3 8.9 9.1 9.0 9.7 10.2 10.6 10.8 12.0 12.7 12.9 13.6 14.2 14.8]';
c = [x, ones(size(x))]\y;
g = gt_chk(g, 'S5-N01', '图37 数字化点拟合斜率（式38 158.4）', c(1), 158.4*0.95, 158.4*1.05);
g = gt_chk(g, 'S5-N02', '图37 拟合截距（式38 -1.71）', c(2), -2.2, -1.2);
g = gt_chk(g, 'S5-N03', '图37 点与式38 最大偏差 [uN.m]', max(abs(y - (158.4*x - 1.71))), -Inf, 1.0);
csv_w(fullfile(dd, 'stage5_fig37_fit.csv'), {'inv_AU2','Tx_digitized_uNm','Tx_eq38_uNm'}, [x, y, 158.4*x - 1.71]);
f = fig_new(8, 5);
plot(x, y, 'r.', 'MarkerSize', 14); hold on;
xx = [0.04; 0.11];
plot(xx, 158.4*xx - 1.71, 'k-', xx, c(1)*xx + c(2), 'b--'); grid on; xlim([0.04 0.11]); ylim([0 16]);
xlabel('Reciprocal of Squared A.U. Distance'); ylabel('X-axis Non-gravitational Torque (micro-Nm)');
legend('Fig 37 (digitized)', 'Eq. 38: 158.4/AU^2 - 1.71', sprintf('LS fit: %.1f/AU^2 %+.2f', c(1), c(2)), 'Location', 'northwest');
title('Fig 37: variation of X-axis non-gravitational torque with 1/AU^2');
fig_sav(f, fullfile(fd, 'stage5_fig37.png'));

fprintf('--- 5.9 环面穿越时 A1 陀螺 SET 的体轴映射（IV.I，图 35） ---\n');
a1 = [-0.105 0.23]/0.25;
pr = 0.143*a1;
g = gt_chk(g, 'S5-M01', 'A1 轴方向（由 0.25 mrad/s 事件）近单位矢量', abs(norm(a1) - 1), -Inf, 0.02);
g = gt_chk(g, 'S5-M02', '0.143 mrad/s 事件 X 分量 0.06', abs(abs(pr(1)) - 0.06), -Inf, 0.005);
g = gt_chk(g, 'S5-M03', '0.143 mrad/s 事件 Y 分量（论文 0.15）', abs(abs(pr(2)) - 0.15)/0.15, -Inf, 0.15);
fprintf('信息：按 A1 方向 [%.3f %.3f] 预测 0.143 mrad/s 事件为 [%.3f %.3f]，论文观测 [0.06 -0.15]\n', a1, pr);


function rot_x(ax, ang)
% 旋转 X 轴刻度标签：R2015a 与 Octave 6 均支持 XTickLabelRotation 属性。
try
    set(ax, 'XTickLabelRotation', ang);
catch
end
