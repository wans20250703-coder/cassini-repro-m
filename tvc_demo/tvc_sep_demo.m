function r = tvc_sep_demo(mkv, cs)
% TVC_SEP_DEMO 演示：大卫星左侧分离一个圆柱体后质心偏移，主发动机点火 10 s。
%   演示一：推力矢量控制（TVC）来回摆动发动机，使推力重新穿过新质心，完成轨道机动。
%   演示二（对比）：质心偏移更大（圆柱体 600 kg），同一台大推力主发动机：
%     方案 A 用 TVC，能控住；方案 B 发动机固定、只靠 12 台姿控发动机，偏心力矩超过姿控能力，姿态失控。
% 用法（在本文件夹下）：
%   tvc_sep_demo              两个演示：仿真 + 曲线图 + 关键帧 + 视频
%   tvc_sep_demo(0)           两个演示只出曲线图和数据，不做视频
%   tvc_sep_demo(1, 'tvc')    只做演示一；tvc_sep_demo(1, 'cmp') 只做对比演示
% 输出（tvc_demo/out/）：
%   演示一：tvc_sep.mp4、tvc_sep_curves.png、tvc_sep_key_*.png、tvc_sep.csv
%   对比：  cmp.mp4、cmp_curves.png、cmp_key_*.png、cmp.csv
%   summary.txt 主要数值
%   MATLAB 用 VideoWriter 直接生成 mp4；Octave 只输出帧序列 frames*/，由 ffmpeg 合成。
% 与平台的关系：只调用仓库根目录的 cas_prm、lp_dsn、lp_eval、lp_mrg、csv_w、rnd_n（只读），
% 不修改任何原有文件。TVC 补偿器即 Stage 2 按论文 III.D 指标重建的设计
% （0.23 Hz / GM 9 dB / PM>=30 deg，含 0.3 Hz 滚降与 0.036 s EGA 滞后），离散方法同 s3_tlc（Tustin）。
% 演示参数（[D] 为本演示的假设，非论文数据）：
%   分离前质量取 SOI 后 3673.7 kg、俯仰惯量 Iyy=8157.3（式 1），推力 441.9 N（式 30）；
%   演示一圆柱体 320 kg [D]，对比演示 600 kg [D]；圆柱体立放，半径 0.3 m、高 3.4 m（与星体等高）[D]；
%   圆柱体质心距星体轴 1.3 m [D]，分离速度 0.35 m/s [D]；
%   发动机摆心在原质心下方 2.5 m [D]；摆角限幅演示一 ±6 deg、对比演示 ±10 deg [D]；
%   12 台姿控发动机每台 10 N [D]，俯仰轴可用 4 台组成两对力偶、力臂 1.5 m [D]，
%   最大俯仰控制力矩 4 x 10 x 1.5 = 60 N.m；
%   分离后不更新控制器参数（控制器不知道质心已变）。
%   对比视频和对比曲线中方案 B 的姿态为翻滚示意：点火期间按仿真姿态放大，关机后保持关机时的
%   角速度继续翻滚，放大倍数使 22 s 时正好翻滚 2 圈；cmp.csv 和 summary.txt 为真实仿真值。
% 图中文字为中文：MATLAB 用微软雅黑（Microsoft YaHei），Octave 用 Noto Sans CJK SC。
if nargin < 1
    mkv = 1;
end
if nargin < 2
    cs = 'all';
end
here = fileparts(mfilename('fullpath'));
root = fileparts(here);
addpath(root);
od = fullfile(here, 'out');
if ~exist(od, 'dir')
    mkdir(od);
end
p = cas_prm();
c.ms0 = p.m1_soi; c.Iy0 = p.I(2,2); c.F = p.F_me;
c.mc = 320; c.rc = 1.3; c.La = 2.5; c.glim = 6*pi/180; c.vsep = 0.35;
c.Rc = 0.3; c.Lc = 3.4;          % 圆柱体立放：半径 0.3 m，高 3.4 m（与星体等高）
c.tsep = 3; c.tig = 6; c.tb = 10; c.tf = 22; c.dt = 0.02;
c.mode = 'tvc';
c.Tm = 4*10*1.5; c.kr = 3.0; c.dbr = 0.1*pi/180;
fprintf('设计 TVC 补偿器（lp_dsn，与 Stage 2 相同）...\n');
d = lp_dsn('tvc', p.tvc_bw, p.tvc_gm, p.tvc_pm);
fprintf('TVC：BW %.3f Hz，GM %.2f dB，PM %.1f deg\n', d.bw, d.gm, d.pm);
fid = fopen(fullfile(od, 'summary.txt'), 'w');
fprintf(fid, 'TVC 补偿器：BW %.3f Hz，GM %.2f dB，PM %.1f deg\n', d.bw, d.gm, d.pm);
r = struct();
if any(strcmp(cs, {'all', 'tvc'}))
    r = sim1(c, d, p);
    smry(fid, '演示一：圆柱体 320 kg，TVC', r, c);
    csv_w(fullfile(od, 'tvc_sep.csv'), hdr(), dat(r));
    crv(r, c, od);
    if mkv
        vid(r, [], c, od, 'tvc_sep', 1);
    end
end
if any(strcmp(cs, {'all', 'cmp'}))
    c2 = c; c2.mc = 600; c2.glim = 10*pi/180;
    ca = c2; ca.mode = 'tvc';
    cb = c2; cb.mode = 'rcs';
    ra = sim1(ca, d, p);
    rb = sim1(cb, d, p);
    smry(fid, '对比方案 A：圆柱体 600 kg，TVC', ra, ca);
    smry(fid, '对比方案 B：圆柱体 600 kg，发动机固定 + 12 台姿控发动机', rb, cb);
    fprintf(fid, '方案 B：偏心力矩 F*s = %.1f N.m，姿控最大力矩 %.1f N.m；能控住的最大质心偏移 Tm/F = %.3f m\n', ...
        c.F*rb.s, c.Tm, c.Tm/c.F);
    csv_w(fullfile(od, 'cmp.csv'), [hdr(), {'B_theta_deg','B_rcs_torque_Nm','B_engine_torque_Nm','B_thrust_dir_deg'}], ...
        [dat(ra), rb.th*180/pi, rb.u, rb.te, rb.thr*180/pi]);
    rbd = tumb(rb, c2);      % 方案 B 翻滚示意数据（只用于对比视频和对比曲线；CSV、summary 为真实值）
    crv2(ra, rbd, c2, od);
    if mkv
        vid(ra, rbd, c2, od, 'cmp', 2);
    end
    r = struct('A', ra, 'B', rb);
end
fclose(fid);
type(fullfile(od, 'summary.txt'));


function q = tumb(r, c)
% 方案 B 翻滚示意：点火期间按仿真姿态放大；关机后不再减速，保持关机时的角速度继续翻滚；
% 放大倍数使仿真结束时正好翻滚 nt 圈。姿控力矩在关机后置零（与持续翻滚一致）。
nt = 2;                                   % 翻滚圈数，改 3 即 3 圈
k1 = find(r.t < c.tig + c.tb, 1, 'last');
ia = r.t > r.t(k1);
th = r.th; w = r.w;
th(ia) = r.th(k1) + r.w(k1)*(r.t(ia) - r.t(k1));
w(ia) = r.w(k1);
kb = 2*pi*nt/abs(th(end));
q = r;
q.th = kb*th; q.w = kb*w;
q.thr = q.dl - q.th;
q.u(ia) = 0;


function h = hdr()
h = {'time_s','theta_deg','gimbal_deg','gimbal_req_deg','thrust_dir_deg', ...
    'torque_Nm','x_m','z_m','vx_mps','vz_mps','xc_m','zc_m','burn'};


function M = dat(r)
M = [r.t, r.th*180/pi, r.dl*180/pi, r.dq*180/pi, r.thr*180/pi, r.tau, r.x, r.z, r.vx, r.vz, r.xc, r.zc, r.on];


function smry(fid, nm, r, c)
ib = find(r.t >= c.tig & r.t < c.tig + c.tb);
k0 = ib(1); k1 = ib(end);
dv = [r.vx(end) - r.vx(k0), r.vz(end) - r.vz(k0)];
fprintf(fid, '\n%s\n', nm);
fprintf(fid, '  分离前/后质量 %.1f / %.1f kg，质心偏移 %.3f m，所需摆角 atan(s/La) = %.2f deg\n', ...
    c.ms0, c.ms0 - c.mc, r.s, r.dreq*180/pi);
fprintf(fid, '  分离后俯仰惯量 %.1f kg.m^2\n', r.Iy);
fprintf(fid, '  点火瞬间偏心力矩 %.1f N.m\n', r.te(k0));
if strcmp(c.mode, 'tvc')
    fprintf(fid, '  最大摆角 %.2f deg（限幅 %.1f deg），点火结束摆角 %.2f deg\n', ...
        max(abs(r.dl))*180/pi, c.glim*180/pi, r.dl(k1)*180/pi);
else
    fprintf(fid, '  发动机固定，姿控最大力矩 %.1f N.m\n', c.Tm);
end
fprintf(fid, '  最大姿态误差 %.2f deg，点火结束 %.2f deg，仿真结束 %.2f deg\n', ...
    max(abs(r.th))*180/pi, r.th(k1)*180/pi, r.th(end)*180/pi);
fprintf(fid, '  点火结束角速度 %.2f deg/s\n', r.w(k1)*180/pi);
fprintf(fid, '  速度增量 %.3f m/s（沿点火方向 %.3f，横向 %.3f），点火结束推力方向偏离 %.2f deg\n', ...
    norm(dv), dv(2), dv(1), r.thr(k1)*180/pi);


function r = sim1(c, d, p)
% 平面（俯仰）刚体 + 万向摆动发动机 + 姿控发动机。θ 逆时针为正，δ 为发动机摆角（推力在体系内偏向 +X 为正）。
% 推力对质心力矩：τe = F (La sin δ - s cos δ)，s 为新质心相对原质心沿 +X 的偏移；
% 惯性系推力方向（自 +Z 向 +X 量）= δ - θ。
% mode = 'tvc'：发动机摆动控制；'rcs'：发动机固定，姿控发动机按 σ = θ + kr ω 的继电控制，力矩 ±Tm。
ms = c.ms0 - c.mc;
s = c.mc*c.rc/ms;
Ic = c.mc*(3*c.Rc^2 + c.Lc^2)/12;      % 圆柱体绕自身质心、垂直于轴线的转动惯量
Iy = c.Iy0 - Ic - c.mc*c.rc^2 - ms*s^2;
dt = c.dt;
n = round(c.tf/dt) + 1;
Kc = d.K*c.Iy0/(c.F*c.La);             % 控制器按分离前参数设计
cc = 2/dt;
b0 = (d.wp/d.wz)*(cc + d.wz)/(cc + d.wp);
b1 = (d.wp/d.wz)*(d.wz - cc)/(cc + d.wp);
a1 = (cc - d.wp)/(cc + d.wp);
we = 1/p.ega_tau;
ea = (cc - we)/(cc + we); eb = we/(cc + we);
wr = 2*pi*p.tvc_rf; zr = p.tvc_rz;
up = 0; v1 = 0; v2 = 0; r1 = 0; r2 = 0; gc = 0; rp = 0;
th = 0; w = 0; x = s; z = 0; vx = 0; vz = 0;
xc = -c.rc; zc = 0; vxc = 0;
sp = false;
rcs = strcmp(c.mode, 'rcs');
o = zeros(n, 16);
for k = 1:n
    t = (k-1)*dt;
    on = t >= c.tig && t < c.tig + c.tb;
    if t >= c.tsep && ~sp
        sp = true;
        vx = vx + c.vsep*c.mc/c.ms0;     % 反冲
        vxc = -c.vsep*ms/c.ms0;
    end
    if sp
        sh = s; I = Iy; m = ms;
    else
        sh = 0; I = c.Iy0; m = c.ms0;
    end
    u = 0;
    if on && ~rcs
        e = 0 - th;
        v1n = a1*v1 + b0*e + b1*up; up = e;
        v2 = a1*v2 + b0*v1n + b1*v1; v1 = v1n;
        dc = Kc*v2;
        r2 = r2 + dt*(wr^2*(dc - r1) - 2*zr*wr*r2);
        r1 = r1 + dt*r2;
        gc = ea*gc + eb*(r1 + rp); rp = r1;
    end
    if rcs
        sg = th + c.kr*w;
        if abs(sg) > c.dbr
            u = -sign(sg)*c.Tm;
        end
    end
    if on
        Fm = c.F;
    else
        Fm = 0;
    end
    dl = max(min(gc, c.glim), -c.glim);
    te = Fm*(c.La*sin(dl) - sh*cos(dl));
    tau = te + u;
    an = dl - th;
    o(k,:) = [t, th, dl, atan2(sh, c.La), an, tau, x, z, vx, vz, xc, zc, on, u, te, w];
    w = w + dt*tau/I; th = th + dt*w;
    vx = vx + dt*Fm*sin(an)/m; vz = vz + dt*Fm*cos(an)/m;
    x = x + dt*vx; z = z + dt*vz;
    if sp
        xc = xc + dt*vxc;
    end
end
r.t = o(:,1); r.th = o(:,2); r.dl = o(:,3); r.dq = o(:,4); r.thr = o(:,5); r.tau = o(:,6);
r.x = o(:,7); r.z = o(:,8); r.vx = o(:,9); r.vz = o(:,10); r.xc = o(:,11); r.zc = o(:,12); r.on = o(:,13);
r.u = o(:,14); r.te = o(:,15); r.w = o(:,16);
r.s = s; r.Iy = Iy; r.dreq = atan2(s, c.La);


function f = fig(w, h, bg)
f = figure('Visible', vis(), 'Color', bg, 'Units', 'pixels', 'Position', [20 20 w h], ...
    'PaperUnits', 'inches', 'PaperPosition', [0 0 w/100 h/100], 'PaperPositionMode', 'manual', ...
    'InvertHardcopy', 'off');
fn = cjk();
set(f, 'DefaultAxesFontName', fn, 'DefaultTextFontName', fn);


function fn = cjk()
if exist('OCTAVE_VERSION', 'builtin') ~= 0
    fn = 'Noto Sans CJK SC';
else
    fn = 'Microsoft YaHei';
end


function crv(r, c, od)
% 演示一曲线图：6 幅
f = fig(1400, 900, 'w');
t = r.t; tb = [c.tig c.tig + c.tb];
subplot(2,3,1);
shade(tb, ylim_(r.dl*180/pi, r.dq*180/pi));
h1 = plot(t, r.dl*180/pi, 'b-', 'LineWidth', 1.5);
h2 = plot(t, r.dq*180/pi, 'r--', 'LineWidth', 1.2);
grid on; xlabel('时间 (s)'); ylabel('发动机摆角 (°)');
legend([h1 h2], '发动机摆角', '穿过新质心所需摆角', 'Location', 'southeast');
title('发动机摆向新质心');
subplot(2,3,2);
shade(tb, ylim_(r.th*180/pi, 0));
plot(t, r.th*180/pi, 'b-', 'LineWidth', 1.5);
grid on; xlabel('时间 (s)'); ylabel('姿态角 (°)');
title('卫星姿态误差');
subplot(2,3,3);
shade(tb, ylim_(r.tau, 0));
plot(t, r.tau, 'b-', 'LineWidth', 1.5);
grid on; xlabel('时间 (s)'); ylabel('力矩 (N·m)');
title('推力对新质心的力矩');
subplot(2,3,4);
shade(tb, ylim_(r.thr*180/pi.*r.on, 0));
plot(t, r.thr*180/pi.*r.on, 'b-', 'LineWidth', 1.5);
grid on; xlabel('时间 (s)'); ylabel('推力方向 (°)');
title('推力方向偏离点火方向');
subplot(2,3,5);
shade(tb, ylim_(r.vz, r.vx*10));
h1 = plot(t, r.vz, 'b-', 'LineWidth', 1.5);
h2 = plot(t, r.vx*10, 'r-', 'LineWidth', 1.5);
grid on; xlabel('时间 (s)'); ylabel('速度 (m/s)');
legend([h1 h2], '沿点火方向 V_z', '横向 V_x ×10', 'Location', 'northwest');
title(sprintf('轨道机动：\\DeltaV = %.2f m/s', r.vz(end)));
subplot(2,3,6);
h1 = plot(r.x, r.z, 'b-', 'LineWidth', 1.5); hold on;
h2 = plot(r.xc, r.zc, 'm-', 'LineWidth', 1.5);
plot(r.x(1), r.z(1), 'ko', r.xc(1), r.zc(1), 'ko');
grid on; xlim([-9 4]); ylim([-1 16]);
xlabel('X (m)'); ylabel('Z (m)');
legend([h1 h2], '卫星质心', '圆柱体', 'Location', 'northwest');
title('惯性系轨迹');
print(f, '-dpng', '-r150', fullfile(od, 'tvc_sep_curves.png'));
close(f);


function crv2(ra, rb, c, od)
% 对比曲线图：6 幅
f = fig(1400, 900, 'w');
t = ra.t; tb = [c.tig c.tig + c.tb];
subplot(2,3,1);
shade(tb, ylim_(ra.th*180/pi, rb.th*180/pi));
h1 = plot(t, ra.th*180/pi, 'b-', 'LineWidth', 1.5);
h2 = plot(t, rb.th*180/pi, 'r-', 'LineWidth', 1.5);
grid on; xlabel('时间 (s)'); ylabel('姿态角 (°)');
legend([h1 h2], '方案 A：TVC', '方案 B：12 台姿控', 'Location', 'southwest');
title('姿态角对比（方案 B 翻滚为示意）');
subplot(2,3,2);
shade(tb, ylim_(ra.w*180/pi, rb.w*180/pi));
h1 = plot(t, ra.w*180/pi, 'b-', 'LineWidth', 1.5);
h2 = plot(t, rb.w*180/pi, 'r-', 'LineWidth', 1.5);
grid on; xlabel('时间 (s)'); ylabel('角速度 (°/s)');
legend([h1 h2], '方案 A：TVC', '方案 B：12 台姿控', 'Location', 'southwest');
title('角速度对比（方案 B 翻滚为示意）');
subplot(2,3,3);
shade(tb, ylim_(ra.dl*180/pi, ra.dq*180/pi));
h1 = plot(t, ra.dl*180/pi, 'b-', 'LineWidth', 1.5);
h2 = plot(t, ra.dq*180/pi, 'r--', 'LineWidth', 1.2);
plot([0 c.tf], [1 1]*c.glim*180/pi, 'k:');
grid on; xlabel('时间 (s)'); ylabel('发动机摆角 (°)');
legend([h1 h2], '发动机摆角', '穿过新质心所需摆角', 'Location', 'southeast');
title('方案 A：发动机摆角');
subplot(2,3,4);
yl = ylim_(rb.te, [rb.u; c.Tm; -c.Tm]);
shade(tb, yl);
h1 = plot(t, rb.te, 'r-', 'LineWidth', 1.5);
h2 = plot(t, rb.u, 'b-', 'LineWidth', 1.2);
h3 = plot([0 c.tf], [c.Tm c.Tm], 'k--', [0 c.tf], -[c.Tm c.Tm], 'k--');
grid on; xlabel('时间 (s)'); ylabel('力矩 (N·m)');
legend([h1 h2 h3(1)], '主发动机偏心力矩', '姿控发动机力矩', '姿控能力 ±60', 'Location', 'east');
title('方案 B：偏心力矩超过姿控能力');
subplot(2,3,5);
shade(tb, ylim_(ra.thr*180/pi.*ra.on, rb.thr*180/pi.*rb.on));
h1 = plot(t, ra.thr*180/pi.*ra.on, 'b-', 'LineWidth', 1.5);
h2 = plot(t, rb.thr*180/pi.*rb.on, 'r-', 'LineWidth', 1.5);
grid on; xlabel('时间 (s)'); ylabel('推力方向 (°)');
legend([h1 h2], '方案 A：TVC', '方案 B：12 台姿控', 'Location', 'northwest');
title('推力方向偏离点火方向');
subplot(2,3,6);
h1 = plot(ra.x, ra.z, 'b-', 'LineWidth', 1.5); hold on;
h2 = plot(rb.x, rb.z, 'r-', 'LineWidth', 1.5);
grid on; xlabel('X (m)'); ylabel('Z (m)');
legend([h1 h2], '方案 A：TVC', '方案 B：12 台姿控', 'Location', 'northwest');
title('惯性系质心轨迹');
print(f, '-dpng', '-r150', fullfile(od, 'cmp_curves.png'));
close(f);


function vid(ra, rb, c, od, nm, md)
% 视频：md = 1 演示一（左场景 + 右 3 条曲线）；md = 2 对比（两个场景并排 + 右 4 条曲线）。
% 演示一的质心偏移和角度放大 5 倍显示；对比演示角度按传入数据画（方案 B 传入的是翻滚示意数据）；
% 对比演示质心偏移放大 3 倍。
fps = 25;
oc = exist('OCTAVE_VERSION', 'builtin') ~= 0;
if md == 1
    fdir = fullfile(od, 'frames');
else
    fdir = fullfile(od, 'frames_cmp');
end
if ~exist(fdir, 'dir')
    mkdir(fdir);
end
step = round(1/(fps*c.dt));
ks = 1:step:numel(ra.t);
tmp = fullfile(od, 'frame_tmp.png');
if ~oc
    vw = VideoWriter(fullfile(od, [nm '.mp4']), 'MPEG-4');
    vw.FrameRate = fps; vw.Quality = 95;
    open(vw);
end
f = fig(1280, 720, 'k');
[sx, sz] = stars();
kt = [2 4.5 6.6 8 11 15.5 20];
kd = false(size(kt));
for j = 1:numel(ks)
    k = ks(j);
    set(0, 'CurrentFigure', f); clf(f);
    if md == 1
        scene(ra, c, k, 5, 5, sx, sz, [0 0 0.36 1], '', phs(ra.t(k), c, 1), 1);
        panels(ra, c, k);
    else
        cA = c; cA.mode = 'tvc'; cB = c; cB.mode = 'rcs';
        scene(ra, cA, k, 1, 3, sx, sz, [0 0 0.30 1], '方案 A：推力矢量控制', phs(ra.t(k), cA, 2), 2);
        scene(rb, cB, k, 1, 3, sx, sz, [0.30 0 0.30 1], '方案 B：固定发动机 + 12 台姿控', phs(rb.t(k), cB, 2), 2);
        pancmp(ra, rb, c, k);
    end
    print(f, '-dpng', '-r150', tmp);           % 1920 x 1080
    if ~oc
        im = imread(tmp);
        if mod(size(im, 1), 2) == 1
            im = im([1:end end], :, :);    % MPEG-4 要求偶数高度
        end
        writeVideo(vw, im);
    else
        copyfile(tmp, fullfile(fdir, sprintf('f%04d.png', j)));
    end
    i = find(~kd & ra.t(k) >= kt, 1);
    if ~isempty(i)
        kd(i) = true;
        if md == 1
            kn = 'tvc_sep_key';
        else
            kn = 'cmp_key';
        end
        copyfile(tmp, fullfile(od, sprintf('%s_%02d_t%04.1fs.png', kn, i, ra.t(k))));
    end
    if mod(j, 50) == 0
        fprintf('%s 视频帧 %d / %d\n', nm, j, numel(ks));
    end
end
close(f);
delete(tmp);
if ~oc
    close(vw);
    rmdir(fdir);
    fprintf('视频：%s\n', fullfile(od, [nm '.mp4']));
else
    fprintf('Octave 无 VideoWriter：帧序列在 %s，用 ffmpeg 合成：\n', fdir);
    fprintf('  ffmpeg -framerate %d -i f%%04d.png -c:v libx264 -pix_fmt yuv420p %s.mp4\n', fps, nm);
end


function scene(r, c, k, ka, kx, sx, sz, pos, ttl, txt, md)
% 场景：画面范围按坐标轴像素尺寸取等比例，横向不留白。
ax = axes('Position', pos);
hold(ax, 'on');
set(ax, 'Color', 'k', 'XColor', 'k', 'YColor', 'k', 'XTick', [], 'YTick', []);
yl = [-6.8 20.5];
wp = pos(3)*1280; hp = pos(4)*720;
xr = diff(yl)*wp/hp;
if md == 1
    xl = -1.2 + [-0.5 0.5]*xr;
else
    xl = -0.6 + [-0.5 0.5]*xr;
end
plot(sx*(diff(xl)/16) + xl(1) + 10*diff(xl)/16, sz, '.', 'Color', [0.55 0.55 0.6], 'MarkerSize', 4);
t = r.t(k); th = ka*r.th(k); dl = ka*r.dl(k);
sp = t >= c.tsep;
R = [cos(th) -sin(th); sin(th) cos(th)];
% 原质心点（体系原点）的绘制位置。分离后新质心按放大偏移画在 x+(kx-1)s，
% 使分离瞬间星体图形不跳动；圆柱体按真实位置画。
if sp
    P = [r.x(k) + (kx - 1)*r.s; r.z(k)] - R*[kx*r.s; 0];
else
    P = [r.x(k) - r.s; r.z(k)];
end
% 新质心轨迹（分离后）
kk = find(r.t(1:k) >= c.tsep);
if numel(kk) > 1
    plot(r.x(kk) + (kx - 1)*r.s, r.z(kk), ':', 'Color', [0.4 0.7 1.0], 'LineWidth', 1.2);
end
% 第三轴 Y（垂直纸面）按斜投影画：远离观察者的 -Y 方向画向左上，近侧 +Y 画向右下。
% 俯仰转动绕 Y 轴，故帆板展开方向在屏幕上不变，只有板面内的 X 方向随姿态转动。
ev = 0.42*[cos(130*pi/180); sin(130*pi/180)];
% 远侧太阳帆板（-Y，被星体遮挡，先画）
wing(P, R, ev, -1);
% 星体
bp(P, R, [-1 1 1 -1; -1.8 -1.8 1.6 1.6], [0.80 0.72 0.45]);
% 顶部相控阵天线：支架 + 平板阵面，顶面画出辐射单元阵列
ln(P, R, [0 0; 1.6 1.95], [0.75 0.75 0.75], 3);
pa(P, R, ev);
ln(P, R, [1 3.4; 0.8 0.8], [0.6 0.6 0.6], 1.5);   % 磁强计杆（示意）
% 发动机支架与喷管（绕摆心转 dl）
G = [0; -c.La];
ln(P, R, [-0.5 0; -1.8 -c.La], [0.7 0.7 0.7], 1.5);
ln(P, R, [0.5 0; -1.8 -c.La], [0.7 0.7 0.7], 1.5);
Rd = [cos(-dl) -sin(-dl); sin(-dl) cos(-dl)];
nz = Rd*[-0.15 0.15 0.45 -0.45; 0 0 -0.9 -0.9] + repmat(G, 1, 4);
bp(P, R, nz, [0.55 0.55 0.6]);
% 羽流
if r.on(k)
    L = 2.6 + 0.35*sin(37*t) + 0.2*sin(61*t);
    pl = Rd*[-0.45 0.45 0.1 0 -0.1; -0.9 -0.9 -0.9-L -1.0-L -0.9-L] + repmat(G, 1, 5);
    bp(P, R, pl, [1.0 0.55 0.1]);
    pl2 = Rd*[-0.25 0.25 0; -0.9 -0.9 -0.9-0.6*L] + repmat(G, 1, 3);
    bp(P, R, pl2, [1.0 0.95 0.5]);
end
% 圆柱体（立放，轴线沿 Z，与星体等高）
zm = -0.1; zb = zm - c.Lc/2; zt = zm + c.Lc/2;
ae = linspace(0, 2*pi, 40);
cbt = [-c.rc + c.Rc*cos(ae); zb + 0.10*sin(ae)];                          % 底面椭圆
cy  = [-c.rc-c.Rc -c.rc+c.Rc -c.rc+c.Rc -c.rc-c.Rc; zb zb zt zt];        % 侧面
csh = [-c.rc-c.Rc -c.rc-0.4*c.Rc -c.rc-0.4*c.Rc -c.rc-c.Rc; zb zb zt zt]; % 左侧阴影
ctp = [-c.rc + c.Rc*cos(ae); zt + 0.10*sin(ae)];                          % 顶面椭圆
if sp
    Pc = [r.xc(k) + c.rc; r.zc(k)]; Rr = eye(2);    % 分离后按真实位置平移，不随星体转动
else
    Pc = P; Rr = R;
end
bp(Pc, Rr, cbt, [0.45 0.75 0.95]);
bp(Pc, Rr, cy,  [0.45 0.75 0.95]);
bp(Pc, Rr, csh, [0.32 0.58 0.82]);
bp(Pc, Rr, ctp, [0.70 0.88 1.00]);
if sp && t < c.tsep + 2.5
    % 分离方向箭头
    x0 = r.xc(k) - c.Rc - 0.3; z0 = r.zc(k) + zm;
    plot([x0, x0 - 1.0], [z0, z0], '-', 'Color', [0.45 0.75 0.95], 'LineWidth', 2);
    fill([x0 - 1.0, x0 - 1.4, x0 - 1.0], [z0 + 0.2, z0, z0 - 0.2], [0.45 0.75 0.95], 'EdgeColor', 'none');
    text(x0 - 1.6, z0 + 0.7, '0.35 m/s', 'Color', [0.45 0.75 0.95], 'FontSize', 10);
end
% 近侧太阳帆板（+Y，最后画，位于星体之前）
wing(P, R, ev, 1);
% 姿控发动机：四角各 3 台（共 12 台），点火时画出小火焰
rcsd(P, R, r.u(k), t);
% 推力作用线、质心
if r.on(k)
    g = P + R*G; u = [sin(dl - th); cos(dl - th)];
    plot([g(1), g(1) + 7*u(1)], [g(2), g(2) + 7*u(2)], '--', 'Color', [1 0.4 0.2], 'LineWidth', 1.2);
end
plot(P(1), P(2), 'x', 'Color', [0.7 0.7 0.7], 'MarkerSize', 10, 'LineWidth', 2);
if sp
    pn = P + R*[kx*r.s; 0];
    plot(pn(1), pn(2), 'o', 'Color', [1 0.2 0.2], 'MarkerSize', 9, 'LineWidth', 2.5);
    plot(pn(1), pn(2), '+', 'Color', [1 0.2 0.2], 'MarkerSize', 9, 'LineWidth', 2);
end
set(ax, 'DataAspectRatio', [1 1 1]);
xlim(ax, xl); ylim(ax, yl);
if md == 1
    text(0.04, 0.945, sprintf('t = %5.2f s', t), 'Units', 'normalized', 'Color', 'w', 'FontSize', 14, 'FontWeight', 'bold');
    text(0.04, 0.910, txt, 'Units', 'normalized', 'Color', [1 0.85 0.3], 'FontSize', 10, 'VerticalAlignment', 'top');
    text(0.04, 0.050, '×  原质心      ○  新质心      - -  推力作用线', 'Units', 'normalized', 'Color', [0.8 0.8 0.8], 'FontSize', 10);
    text(0.04, 0.020, sprintf('质心偏移 %.3f m', r.s), 'Units', 'normalized', ...
        'Color', [0.8 0.8 0.8], 'FontSize', 10);
else
    text(0.04, 0.950, ttl, 'Units', 'normalized', 'Color', 'w', 'FontSize', 11, 'FontWeight', 'bold');
    text(0.04, 0.912, sprintf('t = %5.2f s', t), 'Units', 'normalized', 'Color', 'w', 'FontSize', 10);
    text(0.04, 0.885, txt, 'Units', 'normalized', 'Color', [1 0.85 0.3], 'FontSize', 9, 'VerticalAlignment', 'top');
    text(0.04, 0.050, '×  原质心    ○  新质心    - -  推力线', 'Units', 'normalized', 'Color', [0.8 0.8 0.8], 'FontSize', 9);
    text(0.04, 0.020, sprintf('质心偏移 %.3f m', r.s), 'Units', 'normalized', ...
        'Color', [0.8 0.8 0.8], 'FontSize', 9);
end
if md == 2
    % 两个场景之间的分隔线
    plot([xl(2) xl(2)], yl, '-', 'Color', [0.35 0.35 0.4], 'LineWidth', 1);
end


function rcsd(P, R, u, t)
% 12 台姿控发动机：星体四角各一组 3 台（灰色方块）。俯仰力矩 u>0（逆时针）时
% 右上组向 +X 喷、左下组向 -X 喷；u<0 时左上组向 -X 喷、右下组向 +X 喷。点火时画闪烁小火焰。
cn = [1 1.6; -1 1.6; 1 -1.8; -1 -1.8];
for i = 1:4
    bp(P, R, [cn(i,1)-0.12 cn(i,1)+0.12 cn(i,1)+0.12 cn(i,1)-0.12; cn(i,2)-0.12 cn(i,2)-0.12 cn(i,2)+0.12 cn(i,2)+0.12], ...
        [0.55 0.55 0.6]);
end
if u > 0
    fr = [1 1; 4 -1];
elseif u < 0
    fr = [2 -1; 3 1];
else
    fr = zeros(0, 2);
end
for i = 1:size(fr, 1)
    q = cn(fr(i,1), :); sg = fr(i,2);
    x0 = q(1) + sg*0.12;
    L = 0.9 + 0.25*sin(47*t + 2*i) + 0.12*sin(83*t + i);    % 火焰长度闪烁
    bp(P, R, [x0, x0 + sg*0.6*L, x0 + sg*L, x0 + sg*0.6*L, x0; ...
              q(2)+0.16, q(2)+0.12, q(2), q(2)-0.12, q(2)-0.16], [1.0 0.50 0.10]);   % 外焰
    bp(P, R, [x0, x0 + sg*0.55*L, x0; q(2)+0.08, q(2), q(2)-0.08], [1.0 0.95 0.55]);  % 内焰
end


function panels(r, c, k)
t = r.t; tn = t(k);
yy = {r.dl*180/pi, r.th*180/pi, r.vz};
lb = {'摆角 (°)', '姿态误差 (°)', '速度 (m/s)'};
tl = {'TVC 发动机摆角', '卫星姿态', '轨道机动 \DeltaV（沿点火方向）'};
for i = 1:3
    ax = dax([0.43 0.71 - 0.31*(i-1) 0.54 0.22]);
    y = yy{i};
    lo = min(y); hi = max(y);
    if i == 1
        lo = min(lo, min(r.dq*180/pi)); hi = max(hi, max(r.dq*180/pi));
    end
    pd = 0.15*(hi - lo) + 1e-3;
    lo = lo - pd; hi = hi + pd;
    fill([c.tig c.tig+c.tb c.tig+c.tb c.tig], [lo lo hi hi], [0.35 0.2 0.05], 'EdgeColor', 'none');
    if i == 1
        plot(t, r.dq*180/pi, '--', 'Color', [1 0.4 0.4], 'LineWidth', 1.2);
    end
    plot(t(1:k), y(1:k), '-', 'Color', [0.3 0.8 1], 'LineWidth', 2);
    plot([tn tn], [lo hi], '-', 'Color', [0.9 0.9 0.9]);
    xlim(ax, [0 c.tf]); ylim(ax, [lo hi]);
    ylabel(lb{i}, 'Color', 'w');
    title(tl{i}, 'Color', 'w');
    if i == 1
        text(0.5, lo + 0.35*(hi - lo), '红色虚线：推力穿过新质心所需摆角', 'Color', [1 0.5 0.5], 'FontSize', 10);
    end
    if i == 3
        xlabel('时间 (s)', 'Color', 'w');
    end
end


function pancmp(ra, rb, c, k)
% 对比视频右侧 4 条曲线：蓝 = 方案 A（TVC），红 = 方案 B（12 台姿控）
t = ra.t; tn = t(k);
ca = [0.3 0.8 1]; cr = [1 0.4 0.35];
tl = {'姿态角（蓝 A：TVC，红 B：姿控）', '方案 A：发动机摆角', '方案 B：力矩（红 偏心，蓝 姿控）', '推力方向偏离（蓝 A，红 B）'};
lb = {'姿态 (°)', '摆角 (°)', '力矩 (N·m)', '方向 (°)'};
for i = 1:4
    ax = dax([0.665 0.765 - 0.235*(i-1) 0.32 0.155]);
    switch i
        case 1
            y1 = ra.th*180/pi; y2 = rb.th*180/pi; ex = [];
        case 2
            y1 = ra.dl*180/pi; y2 = []; ex = ra.dq*180/pi;
        case 3
            y1 = rb.u; y2 = rb.te; ex = [c.Tm; -c.Tm];
        case 4
            y1 = ra.thr*180/pi.*ra.on; y2 = rb.thr*180/pi.*rb.on; ex = [];
    end
    v = [y1; y2; ex];
    lo = min(v); hi = max(v);
    pd = 0.12*(hi - lo) + 1e-3;
    lo = lo - pd; hi = hi + pd;
    fill([c.tig c.tig+c.tb c.tig+c.tb c.tig], [lo lo hi hi], [0.35 0.2 0.05], 'EdgeColor', 'none');
    if i == 2
        plot(t, ex, '--', 'Color', cr, 'LineWidth', 1.2);
    end
    if i == 3
        plot([0 c.tf], [c.Tm c.Tm], '--', 'Color', [0.8 0.8 0.8]);
        plot([0 c.tf], -[c.Tm c.Tm], '--', 'Color', [0.8 0.8 0.8]);
        text(0.3, c.Tm + 0.06*(hi - lo), '姿控能力 ±60 N·m', 'Color', [0.85 0.85 0.85], 'FontSize', 8);
    end
    plot(t(1:k), y1(1:k), '-', 'Color', ca, 'LineWidth', 2);
    if ~isempty(y2)
        plot(t(1:k), y2(1:k), '-', 'Color', cr, 'LineWidth', 2);
    end
    plot([tn tn], [lo hi], '-', 'Color', [0.9 0.9 0.9]);
    xlim(ax, [0 c.tf]); ylim(ax, [lo hi]);
    ylabel(lb{i}, 'Color', 'w', 'FontSize', 9);
    title(tl{i}, 'Color', 'w', 'FontSize', 9);
    if i == 4
        xlabel('时间 (s)', 'Color', 'w');
    else
        set(ax, 'XTickLabel', {});     % 只在最下一幅标时间刻度，避免与下一幅标题重叠
    end
end


function ax = dax(pos)
ax = axes('Position', pos);
hold(ax, 'on');
set(ax, 'Color', [0.08 0.08 0.1], 'XColor', 'w', 'YColor', 'w');
grid(ax, 'on'); box(ax, 'on');


function s = phs(t, c, md)
if strcmp(c.mode, 'rcs')
    if t < c.tsep
        s = '滑行，保持姿态';
    elseif t < c.tig
        s = {'圆柱体分离，质心右移', '发动机固定，无法对准新质心'};
    elseif t < c.tig + c.tb
        s = {sprintf('偏心力矩 %.0f N·m > 姿控能力 %.0f N·m', c.F*c.mc*c.rc/(c.ms0 - c.mc), c.Tm), '姿控发动机满推力也压不住：姿态失控'};
    else
        s = {'姿态翻滚失控', '推力方向已偏，机动失败'};
    end
    return;
end
if t < c.tsep
    s = '滑行，保持姿态';
elseif t < c.tig
    if md == 1
        s = '左侧圆柱体以 0.35 m/s 分离，质心右移';
    else
        s = '圆柱体分离，质心右移';
    end
elseif t < c.tig + c.tb
    if md == 1
        s = {'主发动机点火 10 s：TVC 来回摆动发动机，', '使推力穿过新质心'};
    else
        s = {'主发动机点火：发动机来回摆动，', '推力穿过新质心，姿态稳定'};
    end
else
    s = '点火结束，轨道机动完成';
end


function bp(P, R, xy, col)
q = R*xy + repmat(P, 1, size(xy, 2));
fill(q(1,:), q(2,:), col, 'EdgeColor', 'none');


function bp3(P, R, xz, yv, ev, col, ec)
% 斜投影多边形：yv 为沿远离观察者方向（-Y）的距离，屏幕坐标 P + R*[x; z] + yv*ev
q = R*xz + repmat(P, 1, size(xz, 2)) + ev*yv;
fill(q(1,:), q(2,:), col, 'EdgeColor', ec);


function wing(P, R, ev, sg)
% 太阳帆板沿 Y 轴（sg = +1 近侧 / -1 远侧）展开：连接杆 + 4 块电池板
zr = 0.2; hw = 0.7;
q0 = R*[0; zr] + P + ev*(sg*1.0)*(-1);
q1 = R*[0; zr] + P + ev*(sg*1.7)*(-1);
plot([q0(1) q1(1)], [q0(2) q1(2)], '-', 'Color', [0.75 0.75 0.75], 'LineWidth', 2.5);
for j = 0:3
    y0 = 1.7 + j*1.05; y1 = y0 + 1.0;
    yv = -sg*[y0 y0 y1 y1];
    bp3(P, R, [-hw hw hw -hw; zr zr zr zr], yv, ev, [0.10 0.18 0.48], [0.55 0.65 0.85]);
    xs = linspace(-hw, hw, 4);
    for i = 2:3
        q = R*[xs(i) xs(i); zr zr] + repmat(P, 1, 2) + ev*(-sg*[y0 y1]);
        plot(q(1,:), q(2,:), '-', 'Color', [0.35 0.45 0.70], 'LineWidth', 0.5);
    end
end


function pa(P, R, ev)
% 相控阵天线：3.0 m x 3.0 m 平板，厚 0.15 m，顶面 6x6 辐射单元
hx = 1.5; hy = 1.5; z0 = 1.95; z1 = 2.10;
bp3(P, R, [-hx hx hx -hx; z1 z1 z1 z1], [hy hy -hy -hy]*(-1), ev, [0.62 0.64 0.68], [0.85 0.85 0.88]);
bp3(P, R, [-hx hx hx -hx; z0 z0 z1 z1], -[hy hy hy hy], ev, [0.45 0.47 0.52], [0.85 0.85 0.88]);
n = 6; dx = 2*hx/n; dy = 2*hy/n; e = 0.28;
for i = 1:n
    for j = 1:n
        xc = -hx + (i - 0.5)*dx; yc = -hy + (j - 0.5)*dy;
        bp3(P, R, [xc-e*dx xc+e*dx xc+e*dx xc-e*dx; z1 z1 z1 z1], -[yc-e*dy yc-e*dy yc+e*dy yc+e*dy], ev, ...
            [0.85 0.65 0.25], 'none');
    end
end


function ln(P, R, xy, col, lw)
q = R*xy + repmat(P, 1, size(xy, 2));
plot(q(1,:), q(2,:), '-', 'Color', col, 'LineWidth', lw);


function [x, z] = stars()
u = rnd_n(400, 777);
x = -10 + 16*(0.5 + 0.5*tanh(u(1:200)));
z = -6.8 + 27.3*(0.5 + 0.5*tanh(u(201:400)));


function shade(tb, yl)
% 点火时段底色（先画，曲线画在其上）
fill([tb(1) tb(2) tb(2) tb(1)], [yl(1) yl(1) yl(2) yl(2)], [1 0.9 0.75], 'EdgeColor', 'none');
hold on;
ylim(yl);


function yl = ylim_(a, b)
lo = min([a(:); b(:)]); hi = max([a(:); b(:)]);
pd = 0.1*(hi - lo) + 1e-6;
yl = [lo - pd, hi + pd];


function v = vis()
v = 'off';
if ~isempty(getenv('CAS_FIG_VISIBLE'))
    v = 'on';
end
