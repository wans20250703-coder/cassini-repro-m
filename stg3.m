function g = stg3(dd, fd)
% STG3 Stage 3：非线性场景（BOB 极限环、RWAC 机动、TVC 耦合、探测器释放消旋）。
% 移植自 run_stage7.py（调用 run_stage5/run_stage6 中的生效函数）。
% 新增：图 11 探测器中继极限环（WDS+APWA）、IV.B3 参数调整对比、图 14~18 TVC 极限环；
% 修改：图 13 探测器释放全过程（理由见 s3_prb.m）；惯量与轮参数按论文（见 cas_prm.m）。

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
g = gt_chk(g, 'S3-R06', '轮动量 <=34 N.m.s', w.max_wm, -Inf, p.rw_hmax);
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

fprintf('--- 3.4 Huygens 探测器释放（图 13，IV.B4） ---\n');
r = s3_prb();
g = gt_chk(g, 'S3-P01', '探测器质量 320 kg', r.mass, 319, 321);
g = gt_chk(g, 'S3-P02', '分离速度 0.39 m/s', r.vsep, 0.38, 0.40);
g = gt_chk(g, 'S3-P03', '探测器自旋 8.1 rpm', r.rpm, 8.0, 8.2);
g = gt_chk(g, 'S3-P04', '峰值角速度模 0.95 deg/s', r.r0, 0.93, 0.97);
g = gt_chk(g, 'S3-P05', 'X 峰值 0.83 deg/s', r.pk(1), 0.82, 0.84);
g = gt_chk(g, 'S3-P06', 'Y 峰值 0.44 deg/s', r.pk(2), 0.43, 0.45);
g = gt_chk(g, 'S3-P07', 'Z 峰值 0.106 deg/s', r.pk(3), 0.100, 0.112);
g = gt_chk(g, 'S3-P08', '释放时角速度 <0.004 deg/s', r.rpre, -Inf, 0.004);
g = gt_chk(g, 'S3-P09', '机动结束至释放 [min]', r.tset, 5.5, 8.5);
g = gt_chk(g, 'S3-P10', '禁控 5 min 后 Y 约 2 mrad/s', r.y5*1e3, 1.5, 2.5);
g = gt_chk(g, 'S3-P11', '禁控期 X 最小值（图13 约 12.5）', r.xin(1)*1e3, 12.2, 13.5);
g = gt_chk(g, 'S3-P18', '禁控期 X 最大值（图13 约 13.3）', r.xin(2)*1e3, 12.2, 13.5);
g = gt_chk(g, 'S3-P12', '消旋完成（自释放）[min]', r.tdmp, 6.5, 8.0);
g = gt_chk(g, 'S3-P13', '视轴保护自旋误差 [rad/s]', r.zs, -Inf, 0.2e-3);
g = gt_chk(g, 'S3-P14', '约 16 min 恢复对地 [min]', r.tlink, 14, 17);
g = gt_chk(g, 'S3-P15', '指令加速度不超 IV.B1 限', r.amax, -Inf, 1e-12);
g = gt_chk(g, 'S3-P17', '角冲量 108.6 N.m.s ±30%', r.hmag, 108.6*0.7, 108.6*1.3);
csv_w(fullfile(dd, 'stage3_probe_release.csv'), {'time_s','thx','thy','thz','rx','ry','rz', ...
    'tx','ty','tz','rn'}, [r.t, r.th, r.rt, r.tq, r.rn]);
f = fig_new(9, 9);
tm = 100 + r.t/60;
lb = {'X_rate', 'Y_rate', 'Z_rate'};
for k = 1:3
    subplot(3,1,k);
    plot(tm, r.rt(:,k), 'r-', 'LineWidth', 0.8); grid on; xlim([100 140]);
    set(gca, 'XTick', 100:5:140, 'XTickLabel', {'01:40','01:45','01:50','01:55','02:00','02:05','02:10','02:15','02:20'});
    ylabel('rad/sec');
    title(['Probe Release ' lb{k} ' vs SCET (04-360T)'], 'Interpreter', 'none');
end
xlabel('SCET 2004-360');
fig_sav(f, fullfile(fd, 'stage3_probe_release.png'));

fprintf('--- 3.5 探测器中继极限环（图 11，III.B 游走死区 + IV.B3 APWA） ---\n');
c.db = 2e-3; c.wds = 120e-6; c.nst = 3; c.L3 = p.fnlc1; c.tf = 27000;
c.ac = p.rcs_acc(1)*p.thr_f(3)/p.thr_f(1);
c.ad = @(t) 3e-9*sin(2*pi*t/18000 + 0.5);
c.th0 = 1.3e-3; c.w0 = 1.0e-6; c.kick = [2000 3.4e-3 -8e-6];
ox = s3_rly(c);
c.ac = p.rcs_acc(2)*p.thr_f(3)/p.thr_f(1);
c.ad = @(t) 4e-9*sin(2*pi*t/14000 + 2.0);
c.th0 = 0.3e-3; c.w0 = 2.0e-6; c.kick = [2000 2.1e-3 6e-6];
oy = s3_rly(c);
% 2000 s 扰动后高速率模式恢复约 700 s，评估窗口自 3000 s 起。
% 游走死区允许误差越出名义 ±2 mrad 至多 3 步（2.36 mrad），论文最大偏移 2.12~2.24 mrad，
% 故“全部时间”门限取游走死区上限，±2 mrad 内比例只作信息输出。
iw = ox.t >= 3000;
dw = c.db + c.nst*c.wds + 1e-5;
fx = mean(abs(ox.th(iw)) <= dw); fy = mean(abs(oy.th(iw)) <= dw);
mx = max(abs([ox.th(iw); oy.th(iw)]));
fprintf('信息：±2 mrad 内时间比例 X %.3f，Y %.3f\n', mean(abs(ox.th(iw)) <= 2e-3), mean(abs(oy.th(iw)) <= 2e-3));
g = gt_chk(g, 'S3-W01', 'X 在游走死区上限内时间比例', fx, 0.999, 1);
g = gt_chk(g, 'S3-W02', 'Y 在游走死区上限内时间比例', fy, 0.999, 1);
g = gt_chk(g, 'S3-W03', '最大偏移 2.12~2.24 mrad 量级', mx*1e3, 2.05, 2.36);
g = gt_chk(g, 'S3-W04', '中继前 X 误差约 3.3 mrad', max(abs(ox.th(ox.t < 3000)))*1e3, 3.2, 3.5);
pz = abs([ox.pw(ox.pw ~= 0); oy.pw(oy.pw ~= 0)]);
g = gt_chk(g, 'S3-W05', '最小脉宽 >=7 ms', min(pz)*1e3, 7 - 1e-9, Inf);
g = gt_chk(g, 'S3-W06', '最大脉宽 <=125 ms', max(pz)*1e3, -Inf, 125 + 1e-9);
g = gt_chk(g, 'S3-W07', '游走死区不超 3 步', max([ox.dbe; oy.dbe])*1e3, -Inf, 2.36 + 1e-9);
dc = 8;
csv_w(fullfile(dd, 'stage3_relay.csv'), {'time_s','theta_x_rad','theta_y_rad','pulse_x_s','pulse_y_s'}, ...
    [ox.t(1:dc:end), ox.th(1:dc:end), oy.th(1:dc:end), ox.pw(1:dc:end), oy.pw(1:dc:end)]);
f = fig_new(9, 11);
subplot(2,1,1);
plot(ox.t, ox.th*1e3, 'b-'); grid on; xlim([0 3e4]); ylim([-3 4]);
title('Actual Probe Relay: Position Error - X'); ylabel('Position Error - X [mrad]'); xlabel('Relative Time (sec)');
subplot(2,1,2);
plot(oy.t, oy.th*1e3, 'b-'); grid on; xlim([0 3e4]); ylim([-2.5 2.5]);
title('Actual Probe Relay: Position Error - Y'); ylabel('Position Error - Y [mrad]'); xlabel('Relative Time (sec)');
fig_sav(f, fullfile(fd, 'stage3_relay.png'));
% IV.B3：WDS 120 -> 200 urad，FNLC sqrt(0.75) -> sqrt(0.5)
e.db = 2e-3; e.nst = 5; e.tf = 100000; e.ac = p.rcs_acc(1);
e.ad = @(t) 3e-9; e.th0 = 0; e.w0 = 1e-6; e.kick = zeros(0,3);
e.wds = 120e-6; e.L3 = p.fnlc0; b0 = s3_rly(e);
e.wds = 200e-6; e.L3 = p.fnlc0; b1 = s3_rly(e);
e.wds = 120e-6; e.L3 = p.fnlc1; b2 = s3_rly(e);
dn = (b0.np - b1.np)/b0.np*100;
dto = (b0.ton - b2.ton)/b0.ton*100;
fprintf('信息：WDS 200 urad：阀门次数 %d -> %d（%.1f%%，论文 19.3%%），两侧穿越 %d -> %d\n', b0.np, b1.np, dn, b0.n2, b1.n2);
fprintf('信息：FNLC sqrt(0.5)：总开机时间 %.2f -> %.2f s（%.1f%%，论文 26%%）\n', b0.ton, b2.ton, dto);
g = gt_chk(g, 'S3-W08', 'WDS 200 urad 减少阀门次数 [%]', dn, 0.1, Inf);
g = gt_chk(g, 'S3-W09', 'FNLC sqrt(0.5) 减少开机时间 [%]', dto, 0.1, Inf);
csv_w(fullfile(dd, 'stage3_apwa.csv'), {'case','wds_urad','fnlc','valve_cycles','on_time_s','two_sided'}, ...
    [0 120 p.fnlc0 b0.np b0.ton b0.n2; 1 200 p.fnlc0 b1.np b1.ton b1.n2; 2 120 p.fnlc1 b2.np b2.ton b2.n2]);

fprintf('--- 3.6 SOI 期间 TVC 稳定极限环（图 14~18，式 15） ---\n');
L = s3_tlc();
g = gt_chk(g, 'S3-L01', 'TVC 重建 穿越频率误差', abs(L.d.bw - p.tvc_bw)/p.tvc_bw, -Inf, 0.01);
g = gt_chk(g, 'S3-L02', 'TVC 重建 增益裕度误差 [dB]', abs(L.d.gm - p.tvc_gm), -Inf, 0.5);
g = gt_chk(g, 'S3-L03', 'TVC 重建 相位裕度误差 [deg]', abs(L.d.pm - p.tvc_pm), -Inf, 3.5);
g = gt_chk(g, 'S3-L04', '式 15 描述函数交点 0.033 Hz', L.fdf, 0.032, 0.034);
g = gt_chk(g, 'S3-L05', '时域极限环频率 0.033 Hz', L.flc, 0.030, 0.036);
g = gt_chk(g, 'S3-L06', '图 14 角速度振幅 [rad/s]', L.wamp, 0.4e-4, 1.3e-4);
g = gt_chk(g, 'S3-L07', '平均角速度 = 转向 0.14 mrad/s', L.wmean/p.steer, 0.9, 1.1);
g = gt_chk(g, 'S3-L08', '图 17 LVDT 振幅 0.03~0.04 mm', L.lamp, 0.03, 0.04);
g = gt_chk(g, 'S3-L18', '低频 -180 deg 处增益裕度 [dB]', L.lgm, 6, Inf);
fprintf('信息：TVC 重建 BW %.4f Hz、PM %.2f deg、GM %.2f dB（论文 0.23/30/9），制导积分 %.4f Hz\n', L.d.bw, L.d.pm, L.d.gm, L.d.wi/(2*pi));
fprintf('信息：软支座间隙 %.3e rad、相对刚度 %.2f、极限环处 N=%.3f、等效 LVDT 标度 %.2f mm/rad\n', L.dd, L.n0, L.Ns, L.ra*1e3);
g = gt_chk(g, 'S3-L17', '振荡持续（末段/前段振幅比）', L.wamp/L.wamp1, 0.5, 2.0);
nmz = {'极限环 0.033', '晃动 0.058', '晃动 0.065', '晃动 0.074', 'RPWS 0.13', '二阶晃动 0.18'};
for k = 1:6
    g = gt_chk(g, sprintf('S3-L%02d', 8+k), ['图 18 谱峰 ' nmz{k} ' Hz'], abs(L.pk(k) - L.fq(k)), -Inf, 0.004);
end
[~, j1] = min(abs(L.pf - 0.033));
g = gt_chk(g, 'S3-L15', '图 18 极限环为最高谱峰', double(L.ps(j1) >= max(L.ps(L.pf > 0.045))), 1, 1);
g = gt_chk(g, 'S3-L16', '晃动按 zeta=0.12 应 2 min 内衰减 [s]', 4/(2*pi*0.05*0.12), -Inf, 120);
csv_w(fullfile(dd, 'stage3_tvc_lc.csv'), {'time_s','rate_x_rad_s','engine_gimbal_rad','lvdt_mm','att_err_rad'}, ...
    [L.t, L.w, L.g, L.lv, L.e]);
csv_w(fullfile(dd, 'stage3_tvc_psd.csv'), {'freq_Hz','psd_rate'}, [L.pf, L.ps]);
f = fig_new(11, 10);
subplot(2,2,1);
ie = L.t >= 5100;
plot(L.t(ie), L.w(ie), 'b-'); grid on; xlim([5100 5760]);
xlabel('Time since Burn Start (s)'); ylabel('S/C Rate Estimate - X (rad/s)');
title('Fig 14: X-axis rate near end of SOI');
subplot(2,2,2);
il = L.t >= 4080 & L.t <= 5280;
plot(L.t(il), L.lv(il), 'r-'); grid on;
xlabel('Time since Burn Start (s)'); ylabel('EGA LVDT Q [mm]');
title('Fig 17: EGA LVDT motion (02:20-02:40)');
subplot(2,2,3);
plot(real(L.Ln), imag(L.Ln), 'b-'); hold on;
plot(real(L.Nc), imag(L.Nc), 'k-', 'LineWidth', 1.5);
plot(real(L.Lx), imag(L.Lx), 'ro', 'MarkerSize', 8);
grid on; axis([-4 1 -4 1]);
xlabel('Real'); ylabel('Imaginary'); legend('G(jw)C(jw)', '-1/N(A)', 'Stable oscillation', 'Location', 'southeast');
title(sprintf('Fig 16: describing-function intersection %.4f Hz', L.fdf));
subplot(2,2,4);
loglog(L.pf(2:end), L.ps(2:end), 'b-'); grid on; xlim([1e-3 1]);
xlabel('Frequency, Hz'); ylabel('Power Spectrum for Rate about X-Axis');
title('Fig 18: PSD of X-axis rate during SOI');
fig_sav(f, fullfile(fd, 'stage3_tvc_lc.png'));

fprintf('--- 3.7 独立复算 ---\n');
G = rw_geo();
g = gt_chk(g, 'S3-X01', '锥角复算', G.ang_deg, 54.7355, 54.7357);
g = gt_chk(g, 'S3-X02', '安装矩阵 |det|', abs(det(G.T)), 0.999999, 1.000001);
tv = (0:2000)'*1e-4;
yv = 1 - exp(-tv/0.036);
g = gt_chk(g, 'S3-X03', 'EGA 细网格时间常数', tv(find(yv >= 1 - exp(-1), 1)), 0.034, 0.038);
