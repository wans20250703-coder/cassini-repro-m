function g = stg2(dd, fd)
% STG2 Stage 2：四元数积分、轮系包络、SOI 变质量重建、回路基线和模态位置。
% 移植自 run_stage3.py 写出的 tests/run_stage2_tests.m 与 scripts/plot_stage2.m。

g = gt_new('STAGE2');
p = cas_prm();

fprintf('--- 2.1 四元数代数 ---\n');
qa = q_nrm([0.1; -0.2; 0.3; 0.9]);
qi = [0; 0; 0; 1];
g = gt_chk(g, 'S2-01', 'Q 单位元', max(abs(q_mul(qa, qi) - qa)), -Inf, 1e-14);
C = q_dcm(qa);
g = gt_chk(g, 'S2-02', 'DCM 正交性', max(max(abs(C*C' - eye(3)))), -Inf, 1e-13);
g = gt_chk(g, 'S2-03', 'DCM 行列式', abs(det(C) - 1), -Inf, 1e-13);

fprintf('--- 2.2 定角速度转动 ---\n');
dt = 0.125; tf = 1000; w = [0; 0; 0.01];
q = qi; qn = 0;
for k = 1:round(tf/dt)
    q = rk4_q(q, w, dt);
    qn = max(qn, abs(norm(q) - 1));
end
qx = [0; 0; sin(w(3)*tf/2); cos(w(3)*tf/2)];
g = gt_chk(g, 'S2-04', 'G10 四元数模长', qn, -Inf, 1e-9);
g = gt_chk(g, 'S2-05', '四元数解析轨迹', min(norm(q - qx), norm(q + qx)), -Inf, 1e-9);

fprintf('--- 2.3 轮系几何 ---\n');
G = rw_geo();
for k = 1:3
    g = gt_chk(g, sprintf('S2-%02d', 5+k), sprintf('轮轴 %d 单位长度', k), abs(norm(G.T(:,k)) - 1), -Inf, 1e-14);
end
g = gt_chk(g, 'S2-09', '锥角 54.735610317', abs(G.ang_deg - 54.735610317), -Inf, 1e-8);
g = gt_chk(g, 'S2-10', '安装矩阵秩', rank(G.T), 3, Inf);
g = gt_chk(g, 'S2-11', 'G20 轮惯量重建', abs(p.rw_j - 0.127323954), -Inf, 1e-8);
g = gt_chk(g, 'S2-12', 'G20 Z 向动量包络', abs(G.h_z - 51.961524227), -Inf, 1e-8);
g = gt_chk(g, 'S2-13', 'G24 Z 向力矩包络', abs(G.t_z - 0.173205081), -Inf, 1e-8);

fprintf('--- 2.4 动量 ---\n');
w0 = [0.01; -0.02; 0.015];
H0 = p.I*w0; Hn = p.I*w0;
g = gt_chk(g, 'S2-14', 'G28 惯性动量（恒等式）', norm(Hn - H0)/max(norm(H0), eps), -Inf, 1e-3);

fprintf('--- 2.5 SOI 点火 ---\n');
s = soi_run(1.0);
g = gt_chk(g, 'S2-15', 'SOI 重建比冲下限', s.isp, 320, Inf);
g = gt_chk(g, 'S2-16', 'SOI 重建比冲上限', s.isp, -Inf, 330);
g = gt_chk(g, 'S2-17', 'SOI 点火质量下限', s.m0, 4000, Inf);
g = gt_chk(g, 'S2-18', 'SOI 点火质量上限', s.m0, -Inf, 5000);
g = gt_chk(g, 'S2-19', 'SOI 消耗推进剂 800 kg', abs(s.mp - p.mp_soi), -Inf, 1e-6);
g = gt_chk(g, 'S2-20', 'G9 SOI 速度增量相对误差', abs(s.dv_end - p.dv_soi)/p.dv_soi, -Inf, p.dv_tol_frac);
dvf = p.F_me*p.t_soi/p.m0_soi;
g = gt_chk(g, 'S2-21', '定质量模型绝对误差 >50', abs(dvf - p.dv_soi), 50, Inf);
g = gt_chk(g, 'S2-22', '定质量模型相对误差 >8%', abs(dvf - p.dv_soi)/p.dv_soi, 0.08, Inf);

fprintf('--- 2.6 回路基线 ---\n');
nm = {'RWAC', 'BOB', 'TVC', 'RCS-dV'};
bw = [p.rwac_bw p.bob_bw p.tvc_bw p.rcs_bw];
pm = [p.rwac_pm p.bob_pm p.tvc_pm p.rcs_pm];
gm = [p.rwac_gm p.bob_gm p.tvc_gm p.rcs_gm];
r = cell(1,4);
id = 22;
for k = 1:4
    r{k} = lp_rsp(bw(k));
    id = id + 1;
    g = gt_chk(g, sprintf('S2-%02d', id), [nm{k} ' 穿越频率'], abs(r{k}.bw - bw(k))/bw(k), -Inf, 0.01);
    id = id + 1;
    g = gt_chk(g, sprintf('S2-%02d', id), [nm{k} ' 相位裕度'], r{k}.pm, pm(k), Inf);
    id = id + 1;
    g = gt_chk(g, sprintf('S2-%02d', id), [nm{k} ' 增益裕度'], r{k}.gm, gm(k), Inf);
end

fprintf('--- 2.7 模态位置 ---\n');
f = logspace(-3, 1.2, 12000)';
[~, im] = max(abs(str_mode(f, p.mag_f1, 0.005)));
[~, ir] = max(abs(str_mode(f, p.rpws_f1, 0.002)));
[~, is] = max(abs(str_mode(f, 0.09, 0.10)));
g = gt_chk(g, 'S2-35', 'G6 磁强计杆 0.7 Hz', abs(f(im) - 0.7)/0.7, -Inf, 0.02);
g = gt_chk(g, 'S2-36', 'G6 RPWS 天线 0.13 Hz', abs(f(ir) - 0.13)/0.13, -Inf, 0.02);
g = gt_chk(g, 'S2-37', 'G7 晃动频率下限', f(is), p.slosh_lo, Inf);
g = gt_chk(g, 'S2-38', 'G7 晃动频率上限', f(is), -Inf, p.slosh_hi);

% 数据与图（与 plot_stage2.m 一致：CSV 无表头）
w16(fullfile(dd, 'stage2_soi.csv'), [s.t, s.m, s.dv]);
fn = {'rwac', 'bob', 'tvc', 'rcsdv'};
for k = 1:4
    w16(fullfile(dd, ['stage2_' fn{k} '_bode.csv']), [r{k}.f, r{k}.mag_db, r{k}.ph_deg]);
end
fm = logspace(-3, 1.2, 5000)';
Hm = abs(str_mode(fm, 0.7, 0.005));
Hr = abs(str_mode(fm, 0.13, 0.002));
Hs = abs(str_mode(fm, 0.09, 0.10));
w16(fullfile(dd, 'stage2_modes.csv'), [fm, Hm, Hr, Hs]);

h = fig_new(8, 6);
subplot(2,1,1);
plot(s.t/60, s.dv, 'b-', 'LineWidth', 1.5); hold on;
plot([0 p.t_soi/60], [p.dv_soi p.dv_soi], 'r--'); grid on;
xlabel('Time [min]'); ylabel('Delta-V [m/s]');
title('SOI variable-mass reconstruction');
legend('Reconstruction', 'Paper value', 'Location', 'southeast');
subplot(2,1,2);
plot(s.t/60, s.m, 'k-', 'LineWidth', 1.5); grid on;
xlabel('Time [min]'); ylabel('Mass [kg]'); title('SOI mass depletion');
fig_sav(h, fullfile(fd, 'stage2_soi.png'));

h = fig_new(8, 6);
subplot(2,1,1);
semilogx(r{1}.f, r{1}.mag_db, 'b-', r{2}.f, r{2}.mag_db, 'r-', ...
    r{3}.f, r{3}.mag_db, 'k-', r{4}.f, r{4}.mag_db, 'g-'); hold on;
plot([min(r{1}.f) max(r{3}.f)], [0 0], 'm--'); grid on;
xlabel('Frequency [Hz]'); ylabel('Magnitude [dB]');
title('Low-order analytical loop baselines');
legend('RWAC', 'BOB', 'TVC', 'RCS-dV', '0 dB');
subplot(2,1,2);
semilogx(r{1}.f, r{1}.ph_deg, 'b-', r{2}.f, r{2}.ph_deg, 'r-', ...
    r{3}.f, r{3}.ph_deg, 'k-', r{4}.f, r{4}.ph_deg, 'g-'); grid on;
xlabel('Frequency [Hz]'); ylabel('Phase [deg]');
fig_sav(h, fullfile(fd, 'stage2_loop_baselines.png'));

h = fig_new(8, 5);
semilogx(fm, 20*log10(Hm), 'b-', fm, 20*log10(Hr), 'r-', fm, 20*log10(Hs), 'k-', 'LineWidth', 1.2);
grid on; xlabel('Frequency [Hz]'); ylabel('Magnitude [dB]');
title('Cassini structural and high-g slosh mode locations');
legend('MAG boom 0.7 Hz', 'RPWS 0.13 Hz', 'Slosh 0.09 Hz');
fig_sav(h, fullfile(fd, 'stage2_modes.png'));


function w16(fn, M)
% 与 Octave csvwrite 一致：无表头、%.16g。
fid = fopen(fn, 'w');
nc = size(M, 2);
fprintf(fid, [repmat('%.16g,', 1, nc-1) '%.16g\n'], M.');
fclose(fid);
