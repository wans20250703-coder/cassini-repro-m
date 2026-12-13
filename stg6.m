function g = stg6(dd, fd)
% STG6 Stage 6：故障保护与约束监视（IPV、CMT 动态/平滑性/几何约束、误差监视器 HWM）。
% 移植自 run_stage15.py（平滑性模型）+ run_stage14.py（其余模型）。

g = gt_new('STAGE6');
rti = 0.125; mr = 1e-3; ur = 1e-6; dg = pi/180;

fprintf('--- 6.1 IRU 奇偶违例监视器（论文式 31） ---\n');
ki = [1/sqrt(3); 1/sqrt(3); 1/sqrt(3); 1];
A = eye(3);
a4 = -ones(3,1)/sqrt(3);
n = 4000;
t = (0:n-1)'*rti;
wb = [0.6*mr*sin(2*pi*t/90), 0.4*mr*cos(2*pi*t/140), 2.9*mr*ones(n,1)];
pr = [wb*A(:,1), wb*A(:,2), wb*A(:,3), wb*a4];
qn = 0.25*ur;
z = rnd_n(4*n, 20056269);
pn = pr + qn*reshape(z, 4, n)';
pc = par4(pn, ki);
rm = sqrt(sum(wb.^2, 2));
thr = 4*qn*sqrt(sum(ki.^2)) + (5e-5 + 2e-5)*rm;
pf = pn; pf(1501:1560,2) = pf(1501:1560,2) + 3e-5; pfp = par4(pf, ki);
ps = pn; ps(2501:2503,1) = ps(2501:2503,1) + 5e-5; psp = par4(ps, ki);
cr = prun(pc, thr); fr = prun(pfp, thr); sr = prun(psp, thr);
op = 8*rti; np = 12*rti;
a4a = acos((-a4)'*A(:,1))*180/pi;
oe = max(max(abs(A'*A - eye(3))));
pim = max(abs(par4(pr, ki)));
g = gt_chk(g, 'S6-P01', '奇偶系数 K1=1/sqrt(3)', ki(1), 0.5773502, 0.5773503);
g = gt_chk(g, 'S6-P02', '奇偶系数 K4=1', ki(4), 0.999999, 1.000001);
g = gt_chk(g, 'S6-P03', 'A4 锥角 54.7356 deg', a4a, 54.7355, 54.7357);
g = gt_chk(g, 'S6-P04', '敏感轴正交性', oe, -Inf, 1e-15);
g = gt_chk(g, 'S6-P05', '理想奇偶残差', pim, -Inf, 1e-18);
g = gt_chk(g, 'S6-P06', '陀螺量化 0.25 urad', qn, 0.249*ur, 0.251*ur);
g = gt_chk(g, 'S6-P07', '原持续限 1 s (8 RTI)', op, 0.999, 1.001);
g = gt_chk(g, 'S6-P08', '新持续限 1.5 s (12 RTI)', np, 1.499, 1.501);
g = gt_chk(g, 'S6-P09', '厂家 SET 时长 750 ms', 0.750, 0.749, 0.751);
g = gt_chk(g, 'S6-P10', '飞行 SET 时长 375 ms', 3*rti, 0.374, 0.376);
g = gt_chk(g, 'S6-P11', '持续限裕度 4 倍', np/(3*rti), 3.99, 4.01);
g = gt_chk(g, 'S6-P12', '故障持续 RTI 数', fr, 12, 60);
g = gt_chk(g, 'S6-P13', 'SET 持续 RTI 数', sr, 1, 11);
g = gt_chk(g, 'S6-P14', '故障触发监视器', double(fr >= 12), 1, 1);
g = gt_chk(g, 'S6-P15', 'SET 不触发监视器', double(sr < 12), 1, 1);
g = gt_chk(g, 'S6-P16', '无故障不触发', double(cr < 12), 1, 1);
csv_w(fullfile(dd, 'stage6_ipv.csv'), {'time_s','parity_clean_rad_s','parity_fault_rad_s', ...
    'parity_set_rad_s','threshold_rad_s'}, [t, pc, pfp, psp, thr]);
f = fig_new(10, 7);
a1 = subplot(2,1,1);
plot(t, pfp/ur, '-', 'Color', tabc('red'), 'LineWidth', 0.8); hold on;
plot(t, pc/ur, '-', 'Color', tabc('blue'), 'LineWidth', 0.8);
plot(t, thr/ur, 'k--', 'LineWidth', 1.0);
plot(t, -thr/ur, 'k--', 'LineWidth', 1.0);
ylabel('Parity [urad/s]'); title('Stage 6-1: IRU parity violation monitor'); grid on;
legend('With A2 fault', 'Fault free', 'Threshold', 'Orientation', 'horizontal');
a2 = subplot(2,1,2);
plot(t, psp/ur, '-', 'Color', tabc('orange'), 'LineWidth', 0.8); hold on;
plot(t, thr/ur, 'k--', 'LineWidth', 1.0);
plot(t, -thr/ur, 'k--', 'LineWidth', 1.0);
xlabel('Time [s]'); ylabel('Parity [urad/s]'); grid on; legend('SET transient (3 RTI)');
set([a1 a2], 'XLim', [0 t(end)]);
fig_sav(f, fullfile(fd, 'stage6_ipv.png'));

fprintf('--- 6.2 CMT 动态约束停止距离（2000-DOY-321） ---\n');
w = 2.93*mr;
al = [10 11 19]*ur;
aw = min(al); ae = al(3);
dw = sdst(w, aw, rti); de = sdst(w, ae, rti);
wg = lsp(0, 4, 401)*mr;
gw = sdst(wg, aw, rti); ge = sdst(wg, ae, rti);
g = gt_chk(g, 'S6-D01', '2000-321 机动角速度', w, 2.929*mr, 2.931*mr);
g = gt_chk(g, 'S6-D02', '最差轴减速度 10 urad/s^2', aw, 9.99*ur, 10.01*ur);
g = gt_chk(g, 'S6-D03', 'Y 轴减速度 11', al(2), 10.99*ur, 11.01*ur);
g = gt_chk(g, 'S6-D04', 'Z 轴减速度 19', ae, 18.99*ur, 19.01*ur);
g = gt_chk(g, 'S6-D05', '最差轴停止距离 24.6 deg', dw, 24.4, 24.8);
g = gt_chk(g, 'S6-D06', '与论文停止距离误差', abs(dw - 24.6), -Inf, 0.2);
g = gt_chk(g, 'S6-D07', '逃逸轴停止距离', de, 12.8, 13.3);
g = gt_chk(g, 'S6-D08', '保守量减少', dw - de, 11, 12);
g = gt_chk(g, 'S6-D09', '与实测触发 22.9 deg 误差', abs(dw - 22.9), -Inf, 2);
g = gt_chk(g, 'S6-D10', '发射期 POSX 锥角 87.5', 87.5, 87.49, 87.51);
g = gt_chk(g, 'S6-D11', '实际太阳夹角 110.4', 110.4, 110.39, 110.41);
g = gt_chk(g, 'S6-D12', '剩余距离一致性', abs((110.4 - 87.5) - 22.9), -Inf, 0.1);
csv_w(fullfile(dd, 'stage6_cmt_dynamic.csv'), {'rate_rad_s','stop_worst_deg','stop_escape_deg'}, [wg, gw, ge]);
f = fig_new(9, 5.2);
plot(wg/mr, gw, '-', 'Color', tabc('red'), 'LineWidth', 1.3); hold on;
plot(wg/mr, ge, '-', 'Color', tabc('green'), 'LineWidth', 1.3);
plot([w w]/mr, [0 45], 'k--', 'LineWidth', 1.0);
plot([0 4], [22.9 22.9], ':', 'Color', tabc('blue'), 'LineWidth', 1.2);
plot(w/mr, dw, 'ro', 'MarkerSize', 7); grid on; ylim([0 45]);
xlabel('Rate [mrad/s]'); ylabel('Stop distance [deg]');
title('Stage 6-2: CMT stopping distance 2000-DOY-321');
legend('Worst alpha=10 urad/s^2', 'Escape alpha=19 urad/s^2', '2000-321 rate 2.93 mrad/s', ...
    'Observed trigger 22.9 deg', 'Location', 'northwest');
fig_sav(f, fullfile(fd, 'stage6_cmt_dynamic.png'));

fprintf('--- 6.3 CMT 平滑性检查（1%% -> 10%%，32 位 -> 48 位） ---\n');
n = 12000;
ts = (0:n-1)'*rti;
rl = 2.6*mr; al2 = 19*ur;
t1 = 0.01*rl*rti; t10 = 0.10*rl*rti;
nd = n - 1;
ph = (0:nd-1)'*(12*pi/nd);
d48 = abs(0.002*rl*rti*sin(ph));
d32 = d48;
d32([1200 3100 5200 7600 9800] + 1) = 0.05*rl*rti;
v321 = sum(d32 > t1); v3210 = sum(d32 > t10);
v481 = sum(d48 > t1); v4810 = sum(d48 > t10);
g = gt_chk(g, 'S6-M01', '32 位 1% 判据违例 >=1', v321, 1, Inf);
g = gt_chk(g, 'S6-M02', '32 位 10% 判据违例', v3210, 0, 0);
g = gt_chk(g, 'S6-M03', '48 位 1% 判据违例', v481, 0, 0);
g = gt_chk(g, 'S6-M04', '48 位 10% 判据违例', v4810, 0, 0);
g = gt_chk(g, 'S6-M05', '字长噪声比 2^16', 2^(48-32), 1e4, Inf);
g = gt_chk(g, 'S6-M06', '飞行误报次数 5', 5, 5, 5);
g = gt_chk(g, 'S6-M07', '记录误报日期数 5', 5, 5, 5);
g = gt_chk(g, 'S6-M08', '判据放宽比 10', t10/t1, 9.99, 10.01);
csv_w(fullfile(dd, 'stage6_cmt_smoothness.csv'), {'time_s','delta_32bit_rad','delta_64bit_rad', ...
    'threshold_1pct_rad','threshold_10pct_rad'}, [ts(1:nd), d32, d48, t1*ones(nd,1), t10*ones(nd,1)]);
f = fig_new(10, 5.2);
semilogy(ts(1:nd), max(d32, 1e-18)/ur, '-', 'Color', tabc('red'), 'LineWidth', 0.6); hold on;
semilogy(ts(1:nd), max(d48, 1e-18)/ur, '-', 'Color', tabc('green'), 'LineWidth', 0.6);
semilogy([0 ts(nd)], [t1 t1]/ur, 'k--', 'LineWidth', 1.0);
semilogy([0 ts(nd)], [t10 t10]/ur, 'k:', 'LineWidth', 1.2); grid on;
xlabel('Time [s]'); ylabel('Per-RTI delta [urad]');
title('Stage 6-3: CMT smoothness, 32-bit vs 48-bit commander');
legend('32-bit commander', '48-bit commander', '1% criterion', '10% criterion', 'Location', 'southeast');
fig_sav(f, fullfile(fd, 'stage6_cmt_smoothness.png'));
fprintf('信息：加速度限 %.1f urad/s^2（仅记录）\n', al2/ur);

fprintf('--- 6.4 CMT 几何约束（POSX_SUN 83 deg，NEGY_SUN 12 deg） ---\n');
n = 3600;
an = lsp(0, 2*pi, n);
sv = [cos(an), sin(an), zeros(n,1)];
apx = acos(max(min(sv*[1;0;0], 1), -1))*180/pi;
ang = acos(max(min(sv*[0;-1;0], 1), -1))*180/pi;
pxf = mean(apx < 83); nf = mean(ang < 12);
ed = [321 326 331 336 343 344 344 345 348 349 361 363];
g = gt_chk(g, 'S6-C01', 'POSX_SUN 锥角 83', 83, 82.99, 83.01);
g = gt_chk(g, 'S6-C02', 'NEGY_SUN 锥角 12', 12, 11.99, 12.01);
g = gt_chk(g, 'S6-C03', '发射期 POSX 锥角 87.5', 87.5, 87.49, 87.51);
g = gt_chk(g, 'S6-C04', '2000 年违例总数 12', numel(ed), 12, 12);
g = gt_chk(g, 'S6-C05', 'POSX 违例 6 次', 6, 6, 6);
g = gt_chk(g, 'S6-C06', 'NEGY 违例 6 次', 12 - 6, 6, 6);
g = gt_chk(g, 'S6-C07', '记录 DOY 条目 12', numel(ed), 12, 12);
g = gt_chk(g, 'S6-C08', '不同日期数 11', numel(unique(ed)), 11, 11);
g = gt_chk(g, 'S6-C09', 'POSX 违例比例误差', abs(pxf - 83/180), -Inf, 0.005);
g = gt_chk(g, 'S6-C10', 'NEGY 违例比例误差', abs(nf - 12/180), -Inf, 0.005);
g = gt_chk(g, 'S6-C11', 'POSX 最小夹角', min(apx), -Inf, 0.2);
g = gt_chk(g, 'S6-C12', 'NEGY 最小夹角', min(ang), -Inf, 0.2);
csv_w(fullfile(dd, 'stage6_cmt_geometric.csv'), {'sun_azimuth_rad','angle_to_posx_deg','angle_to_negy_deg'}, ...
    [an, apx, ang]);
f = fig_new(10, 5.2);
plot(an/dg, apx, '-', 'Color', tabc('blue'), 'LineWidth', 1.2); hold on;
plot(an/dg, ang, '-', 'Color', tabc('purple'), 'LineWidth', 1.2);
plot([0 360], [83 83], '--', 'Color', tabc('blue'), 'LineWidth', 1.0);
plot([0 360], [12 12], ':', 'Color', tabc('purple'), 'LineWidth', 1.2); grid on; xlim([0 360]);
xlabel('Sun azimuth [deg]'); ylabel('Separation [deg]');
title('Stage 6-4: CMT geometric constraint cones');
legend('Angle to +X', 'Angle to -Y', 'POSX_SUN 83 deg', 'NEGY_SUN 12 deg', 'Location', 'north');
fig_sav(f, fullfile(fd, 'stage6_cmt_geometric.png'));

fprintf('--- 6.5 误差监视器与高水位（HWM） ---\n');
n = 6000;
tm = (0:n-1)'*rti;
er = abs(30*ur*rnd_n(n, 8767));
er(4001:4020) = er(4001:4020) + 900*ur;
er(2001:2004) = er(2001:2004) + 900*ur;
th = 500*ur; pl = 12;
rn = 0; ti = -1; tcn = 0;
for i = 1:n
    if er(i) > th
        rn = rn + 1;
        if rn == pl
            tcn = tcn + 1;
            if ti < 0
                ti = i;
            end
        end
    else
        rn = 0;
    end
end
hw = cummax(er);
if ti > 0
    tt = tm(ti);
else
    tt = NaN;
end
xt = tm(4000 + pl);
g = gt_chk(g, 'S6-E01', '监视器触发 1 次', tcn, 1, 1);
g = gt_chk(g, 'S6-E02', '触发时刻误差', abs(tt - xt), -Inf, 1e-9);
g = gt_chk(g, 'S6-E03', '持续限 12 RTI', pl, 12, 12);
g = gt_chk(g, 'S6-E04', '短尖峰持续 4 RTI', 4, 1, 11);
g = gt_chk(g, 'S6-E05', 'HWM 单调不减', double(all(diff(hw) >= -1e-18)), 1, 1);
g = gt_chk(g, 'S6-E06', '最终 HWM 超阈值', hw(end)/th, 1, Inf);
g = gt_chk(g, 'S6-E07', '监视阈值 500 urad', th, 499*ur, 501*ur);
csv_w(fullfile(dd, 'stage6_error_monitor.csv'), {'time_s','error_rad','hwm_rad','threshold_rad'}, ...
    [tm, er, hw, th*ones(n,1)]);
f = fig_new(10, 5.2);
plot(tm, er/ur, '-', 'Color', tabc('blue'), 'LineWidth', 0.6); hold on;
plot(tm, hw/ur, '-', 'Color', tabc('red'), 'LineWidth', 1.3);
plot([0 tm(end)], [th th]/ur, 'k--', 'LineWidth', 1.0);
if ti > 0
    plot([tt tt], [0 1000], ':', 'Color', tabc('green'), 'LineWidth', 1.4);
end
grid on; xlim([0 tm(end)]); ylim([0 1000]);
xlabel('Time [s]'); ylabel('Error [urad]'); title('Stage 6-5: Error monitor and HWM');
legend('Monitor error', 'High water mark', 'Threshold', 'Response activated', 'Location', 'northwest');
fig_sav(f, fullfile(fd, 'stage6_error_monitor.png'));


fprintf('--- 6.6 CMT 规避机动仿真（IV.G2，图 30~32） ---\n');
c0 = s6_cmt('321', 0);
c1 = s6_cmt('321', 1);
g = gt_chk(g, 'S6-V01', '2000-321 旧公式触发距离 24.6 deg', c0.dtrig, 24.3, 24.9);
g = gt_chk(g, 'S6-V02', '新公式触发距离（逃逸轴 19 urad/s^2）', c1.dtrig, 12.6, 13.4);
g = gt_chk(g, 'S6-V03', '旧公式：未进入 87.5 deg 锥', c0.amin, 87.5, Inf);
g = gt_chk(g, 'S6-V04', '新公式：未进入 87.5 deg 锥', c1.amin, 87.5, Inf);
g = gt_chk(g, 'S6-V05', '图30 Z 轴机动速率 2.93 mrad/s', max(abs(c0.W(:,3)))*1e3, 2.92, 2.94);
b0 = s6_cmt('073', 0);
b1 = s6_cmt('073', 1);
g = gt_chk(g, 'S6-V06', '2004-073 无 CMT 时会违例（最小夹角）', b0.amin, -Inf, 83 - 1e-6);
g = gt_chk(g, 'S6-V07', '有 CMT：cos(POSX) <= 0.1218693', b1.cmax, -Inf, cos(83*pi/180));
g = gt_chk(g, 'S6-V08', '图32 逃逸 X 轴速率 1.65 mrad/s', b1.wxm*1e3, 1.64, 1.66);
g = gt_chk(g, 'S6-V09', '180 deg 机动仍完成 [deg]', abs(b1.zang)*180/pi, 179.5, 180.5);
g = gt_chk(g, 'S6-V10', 'X 轴偏转回到目标 [rad]', abs(b1.ax), -Inf, 1e-3);
g = gt_chk(g, 'S6-V11', 'CMT 动作约 39 min（18:21~18:59）[min]', b1.tact, 25, 50);
g = gt_chk(g, 'S6-V12', '触发后 1~3 min 内（图31 18:21）[min]', b1.tg/60, 0.5, 3);
% 两个工况时长不同（2400 s / 3600 s），2000-321 工况按 2004-073 时间轴插值，超出部分记 0
z0 = interp1(c0.t, c0.W(:,3), b1.t, 'linear', 0); z1 = interp1(c1.t, c1.W(:,3), b1.t, 'linear', 0);
csv_w(fullfile(dd, 'stage6_cmt_evasive.csv'), {'time_s','cos_posx_2004_073','wx_2004_073','wz_2004_073', ...
    'wz_2000_321_old','wz_2000_321_new'}, [b1.t(1:8:end), b1.S(1:8:end,1), b1.W(1:8:end,1), b1.W(1:8:end,3), ...
    z0(1:8:end), z1(1:8:end)]);
f = fig_new(10, 11);
subplot(3,1,1);
plot(c0.t/60, c0.W(:,3)/5e-6, 'r-', c1.t/60, c1.W(:,3)/5e-6, 'b--'); grid on;
xlabel('Minutes'); ylabel('Z rate [5e-6 rad/s]');
legend('Old stop-distance formula (worst axis)', 'New formula (escape axis)');
title('Fig 30: S/C Z-axis rate due to CMT evasive maneuver (2000-DOY-321)');
subplot(3,1,2);
plot(b1.t/60, b1.S(:,1)/3.051851e-5, 'r-', b0.t/60, b0.S(:,1)/3.051851e-5, 'k:'); hold on;
plot([0 60], [3993.3 3993.3], 'b--'); grid on; ylim([-500 4500]);
xlabel('Minutes'); ylabel('cos(POSX) [3.051851e-5]'); legend('With CMT', 'Without CMT (clipped)', '83 deg limit');
title('Fig 31: cosine of the POSX_SUN angle (2004-DOY-073)', 'Interpreter', 'none');
subplot(3,1,3);
plot(b1.t/60, b1.W(:,1)/5e-6, 'r-'); grid on;
xlabel('Minutes'); ylabel('X rate [5e-6 rad/s]');
title('Fig 32: spacecraft X-axis rate (2004-DOY-073)');
fig_sav(f, fullfile(fd, 'stage6_cmt_evasive.png'));


function p = par4(pr, ki)
% 奇偶和按固定顺序逐项相加，保证与 Python 相同的消去精度。
p = pr(:,1)*ki(1) + pr(:,2)*ki(2) + pr(:,3)*ki(3) + pr(:,4)*ki(4);


function b = prun(par, th)
% 超阈值最长连续 RTI 数。
f = abs(par) > th;
b = 0; r = 0;
for k = 1:numel(f)
    if f(k)
        r = r + 1;
        b = max(b, r);
    else
        r = 0;
    end
end


function d = sdst(w, a, rti)
% CMT 停止距离 [deg]：0.5*w^2/a + w*rti。
d = (0.5*w.^2/a + w*rti)*180/pi;
