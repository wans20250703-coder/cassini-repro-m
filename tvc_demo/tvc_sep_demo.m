function r = tvc_sep_demo(mkv)
% TVC_SEP_DEMO 演示：大卫星左侧分离一个圆柱体后质心偏移，主发动机点火 10 s，
% 推力矢量控制（TVC）来回摆动发动机，使推力重新通过新质心，完成轨道机动。
% 用法（在本文件夹或仓库根目录下）：
%   tvc_sep_demo        仿真 + 曲线图 + 关键帧 + 视频
%   tvc_sep_demo(0)     只仿真和出曲线图，不做视频
% 输出（tvc_demo/out/）：
%   tvc_sep.csv            时间历程
%   tvc_sep_curves.png     曲线图（6 幅）
%   tvc_sep_key_*.png      视频关键帧（便于直接放入 PPT）
%   tvc_sep.mp4            视频（MATLAB 用 VideoWriter 生成；Octave 只输出帧序列 frames/，由 ffmpeg 合成）
%   summary.txt            主要数值
% 与平台的关系：只调用仓库根目录的 cas_prm、lp_dsn、lp_eval、lp_mrg、csv_w（只读），
% 不修改任何原有文件。TVC 补偿器即 Stage 2 按论文 III.D 指标重建的设计
% （0.23 Hz / GM 9 dB / PM>=30 deg，含 0.3 Hz 滚降与 0.036 s EGA 滞后），离散方法同 s3_tlc（Tustin）。
% 演示参数（[D] 为本演示的假设，非论文数据）：
%   分离前质量取 SOI 后 3673.7 kg、俯仰惯量 Iyy=8157.3（式 1），推力 441.9 N（式 30）；
%   圆柱体 320 kg [D]（与 Huygens 探测器同量级），质心距星体轴 1.3 m [D]，分离速度 0.35 m/s [D]；
%   发动机摆心在原质心下方 2.5 m [D]，摆角限幅 ±6 deg [D]；
%   分离后不更新控制器参数（控制器不知道质心已变），只靠 TVC 闭环自动找到新质心。
if nargin < 1
    mkv = 1;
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
c.Rc = 0.5; c.Lc = 0.6;
c.tsep = 3; c.tig = 6; c.tb = 10; c.tf = 22; c.dt = 0.02;
fprintf('设计 TVC 补偿器（lp_dsn，与 Stage 2 相同）...\n');
d = lp_dsn('tvc', p.tvc_bw, p.tvc_gm, p.tvc_pm);
fprintf('TVC：BW %.3f Hz，GM %.2f dB，PM %.1f deg\n', d.bw, d.gm, d.pm);
r = sim1(c, d, p);
r.c = c; r.d = d;
% 主要数值
ib = r.t >= c.tig & r.t < c.tig + c.tb;
dv = [r.vx(end) - r.vx(find(r.t >= c.tig, 1)), r.vz(end) - r.vz(find(r.t >= c.tig, 1))];
k1 = find(ib, 1, 'last');
fid = fopen(fullfile(od, 'summary.txt'), 'w');
for f0 = [1 fid]
    fprintf(f0, 'TVC design: BW %.3f Hz, GM %.2f dB, PM %.1f deg\n', d.bw, d.gm, d.pm);
    fprintf(f0, 'Mass before/after separation: %.1f / %.1f kg\n', c.ms0, c.ms0 - c.mc);
    fprintf(f0, 'CoM shift: %.3f m to +X; required gimbal angle atan(s/La) = %.3f deg\n', r.s, r.dreq*180/pi);
    fprintf(f0, 'Pitch inertia before/after: %.1f / %.1f kg.m^2\n', c.Iy0, r.Iy);
    fprintf(f0, 'Disturbance torque at ignition: %.1f N.m\n', r.tau(find(r.t >= c.tig, 1)));
    fprintf(f0, 'Peak gimbal angle: %.2f deg (limit %.1f deg)\n', max(abs(r.dl))*180/pi, c.glim*180/pi);
    fprintf(f0, 'Gimbal at burn end: %.3f deg (required %.3f deg)\n', r.dl(k1)*180/pi, r.dreq*180/pi);
    fprintf(f0, 'Peak attitude error: %.3f deg; at burn end %.3f deg\n', max(abs(r.th))*180/pi, r.th(k1)*180/pi);
    fprintf(f0, 'Burn dV: %.3f m/s (along burn axis %.3f, lateral %.3f)\n', norm(dv), dv(2), dv(1));
    fprintf(f0, 'Thrust direction at burn end: %.2f deg from burn axis\n', r.thr(k1)*180/pi);
end
fclose(fid);
csv_w(fullfile(od, 'tvc_sep.csv'), {'time_s','theta_deg','gimbal_deg','gimbal_req_deg','thrust_dir_deg', ...
    'torque_Nm','x_m','z_m','vx_mps','vz_mps','xc_m','zc_m','burn'}, ...
    [r.t, r.th*180/pi, r.dl*180/pi, r.dq*180/pi, r.thr*180/pi, r.tau, r.x, r.z, r.vx, r.vz, r.xc, r.zc, r.on]);
crv(r, c, od);
if mkv
    vid(r, c, od);
end


function r = sim1(c, d, p)
% 平面（俯仰）刚体 + 万向摆动发动机。θ 逆时针为正，δ 为发动机摆角（推力在体系内偏向 +X 为正）。
% 推力对质心力矩：τ = F (La sin δ - s cos δ)，s 为新质心相对原质心沿 +X 的偏移；
% 惯性系推力方向（自 +Z 向 +X 量）= δ - θ。
ms = c.ms0 - c.mc;
s = c.mc*c.rc/ms;
Ic = c.mc*(3*c.Rc^2 + c.Lc^2)/12;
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
o = zeros(n, 13);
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
    if on
        e = 0 - th;
        v1n = a1*v1 + b0*e + b1*up; up = e;
        v2 = a1*v2 + b0*v1n + b1*v1; v1 = v1n;
        dc = Kc*v2;
        r2 = r2 + dt*(wr^2*(dc - r1) - 2*zr*wr*r2);
        r1 = r1 + dt*r2;
        gc = ea*gc + eb*(r1 + rp); rp = r1;
        Fm = c.F;
    else
        Fm = 0;
    end
    dl = max(min(gc, c.glim), -c.glim);
    tau = Fm*(c.La*sin(dl) - sh*cos(dl));
    an = dl - th;
    o(k,:) = [t, th, dl, atan2(sh, c.La), an, tau, x, z, vx, vz, xc, zc, on];
    w = w + dt*tau/I; th = th + dt*w;
    vx = vx + dt*Fm*sin(an)/m; vz = vz + dt*Fm*cos(an)/m;
    x = x + dt*vx; z = z + dt*vz;
    if sp
        xc = xc + dt*vxc;
    end
end
r.t = o(:,1); r.th = o(:,2); r.dl = o(:,3); r.dq = o(:,4); r.thr = o(:,5); r.tau = o(:,6);
r.x = o(:,7); r.z = o(:,8); r.vx = o(:,9); r.vz = o(:,10); r.xc = o(:,11); r.zc = o(:,12); r.on = o(:,13);
r.s = s; r.Iy = Iy; r.dreq = atan2(s, c.La);


function crv(r, c, od)
% 曲线图：6 幅
f = figure('Visible', vis(), 'Color', 'w', 'Units', 'pixels', 'Position', [50 50 1344 864], ...
    'PaperUnits', 'inches', 'PaperPosition', [0 0 14 9], 'PaperPositionMode', 'manual');
t = r.t; tb = [c.tig c.tig + c.tb];
subplot(2,3,1);
shade(tb, ylim_(r.dl*180/pi, r.dq*180/pi));
h1 = plot(t, r.dl*180/pi, 'b-', 'LineWidth', 1.5);
h2 = plot(t, r.dq*180/pi, 'r--', 'LineWidth', 1.2);
grid on; xlabel('Time (s)'); ylabel('Gimbal angle (deg)');
legend([h1 h2], 'Engine gimbal angle', 'Required atan(s/L_a)', 'Location', 'southeast');
title('Engine gimbal swings to the new CoM');
subplot(2,3,2);
shade(tb, ylim_(r.th*180/pi, 0));
plot(t, r.th*180/pi, 'b-', 'LineWidth', 1.5);
grid on; xlabel('Time (s)'); ylabel('Attitude (deg)');
title('Spacecraft attitude error');
subplot(2,3,3);
shade(tb, ylim_(r.tau, 0));
plot(t, r.tau, 'b-', 'LineWidth', 1.5);
grid on; xlabel('Time (s)'); ylabel('Torque about CoM (N.m)');
title('Thrust torque about the new CoM');
subplot(2,3,4);
shade(tb, ylim_(r.thr*180/pi.*r.on, 0));
plot(t, r.thr*180/pi.*r.on, 'b-', 'LineWidth', 1.5);
grid on; xlabel('Time (s)'); ylabel('Thrust direction (deg)');
title('Thrust direction from burn axis');
subplot(2,3,5);
shade(tb, ylim_(r.vz, r.vx*10));
h1 = plot(t, r.vz, 'b-', 'LineWidth', 1.5);
h2 = plot(t, r.vx*10, 'r-', 'LineWidth', 1.5);
grid on; xlabel('Time (s)'); ylabel('Velocity (m/s)');
legend([h1 h2], 'V_z (burn axis)', 'V_x x10 (lateral)', 'Location', 'northwest');
title(sprintf('Orbit maneuver: dV = %.2f m/s', r.vz(end)));
subplot(2,3,6);
h1 = plot(r.x, r.z, 'b-', 'LineWidth', 1.5); hold on;
h2 = plot(r.xc, r.zc, 'm-', 'LineWidth', 1.5);
plot(r.x(1), r.z(1), 'ko', r.xc(1), r.zc(1), 'ko');
grid on; xlim([-9 4]); ylim([-1 16]);
xlabel('X (m)'); ylabel('Z (m)');
legend([h1 h2], 'Spacecraft CoM', 'Cylinder', 'Location', 'northwest');
title('Trajectories (inertial)');
print(f, '-dpng', '-r96', fullfile(od, 'tvc_sep_curves.png'));
close(f);


function vid(r, c, od)
% 视频：左侧场景（星体、圆柱体、发动机、羽流、质心、推力线），右侧随时间推进的三条曲线。
% 质心偏移和角度放大 ka 倍显示（真实值很小，肉眼看不出），图中有注明。
ka = 5; fps = 25;
oc = exist('OCTAVE_VERSION', 'builtin') ~= 0;
fdir = fullfile(od, 'frames');
if ~exist(fdir, 'dir')
    mkdir(fdir);
end
step = round(1/(fps*c.dt));
ks = 1:step:numel(r.t);
tmp = fullfile(od, 'frame_tmp.png');
vw = [];
if ~oc
    vw = VideoWriter(fullfile(od, 'tvc_sep.mp4'), 'MPEG-4');
    vw.FrameRate = fps; vw.Quality = 95;
    open(vw);
end
f = figure('Visible', vis(), 'Color', 'k', 'Units', 'pixels', 'Position', [20 20 1280 720], ...
    'PaperUnits', 'inches', 'PaperPosition', [0 0 12.8 7.2], 'PaperPositionMode', 'manual', ...
    'InvertHardcopy', 'off');
[sx, sz] = stars();
kt = [2 4.5 6.6 8 11 15.5 20];
kd = false(size(kt));
for j = 1:numel(ks)
    k = ks(j);
    set(0, 'CurrentFigure', f); clf(f);
    scene(r, c, k, ka, sx, sz);
    panels(r, c, k);
    print(f, '-dpng', '-r100', tmp);
    if ~oc
        im = imread(tmp);
        if mod(size(im, 1), 2) == 1
            im = im([1:end end], :, :);    % MPEG-4 要求偶数高度
        end
        writeVideo(vw, im);
    else
        copyfile(tmp, fullfile(fdir, sprintf('f%04d.png', j)));
    end
    i = find(~kd & r.t(k) >= kt, 1);
    if ~isempty(i)
        kd(i) = true;
        copyfile(tmp, fullfile(od, sprintf('tvc_sep_key_%02d_t%04.1fs.png', i, r.t(k))));
    end
    if mod(j, 50) == 0
        fprintf('视频帧 %d / %d\n', j, numel(ks));
    end
end
close(f);
delete(tmp);
if ~oc
    close(vw);
    rmdir(fdir);
    fprintf('视频：%s\n', fullfile(od, 'tvc_sep.mp4'));
else
    fprintf('Octave 无 VideoWriter：帧序列在 %s，用 ffmpeg 合成：\n', fdir);
    fprintf('  ffmpeg -framerate %d -i f%%04d.png -c:v libx264 -pix_fmt yuv420p tvc_sep.mp4\n', fps);
end


function scene(r, c, k, ka, sx, sz)
ax = axes('Position', [0.02 0.06 0.44 0.88]);
hold(ax, 'on');
set(ax, 'Color', 'k', 'XColor', 'k', 'YColor', 'k', 'XTick', [], 'YTick', []);
plot(sx, sz, '.', 'Color', [0.55 0.55 0.6], 'MarkerSize', 4);
t = r.t(k); th = ka*r.th(k); dl = ka*r.dl(k);
sp = t >= c.tsep;
R = [cos(th) -sin(th); sin(th) cos(th)];
% 原质心点（体系原点）的绘制位置。分离后新质心按放大偏移画在 x+(ka-1)s，
% 使分离瞬间星体图形不跳动；圆柱体按真实位置画。
if sp
    P = [r.x(k) + (ka - 1)*r.s; r.z(k)] - R*[ka*r.s; 0];
else
    P = [r.x(k) - r.s; r.z(k)];
end
% 新质心轨迹（分离后）
kk = find(r.t(1:k) >= c.tsep);
if numel(kk) > 1
    plot(r.x(kk) + (ka - 1)*r.s, r.z(kk), ':', 'Color', [0.4 0.7 1.0], 'LineWidth', 1.2);
end
% 第三轴 Y（垂直纸面）按斜投影画：远离观察者的 -Y 方向画向左上，近侧 +Y 画向右下。
% 俯仰转动绕 Y 轴，故帆板展开方向在屏幕上不变，只有板面内的 X 方向随姿态转动。
ev = 0.42*[cos(130*pi/180); sin(130*pi/180)];
% 远侧太阳帆板（-Y，被星体遮挡，先画）
wing(P, R, ev, -1);
% 星体
bp(P, R, [-1 1 1 -1; -1.8 -1.8 1.6 1.6], [0.80 0.72 0.45]);
% 顶部相控阵天线（替换原抛物面天线）：支架 + 平板阵面，顶面画出辐射单元阵列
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
% 圆柱体
cy = [-c.rc-c.Lc/2 -c.rc+c.Lc/2 -c.rc+c.Lc/2 -c.rc-c.Lc/2; -c.Rc -c.Rc c.Rc c.Rc];
ae = linspace(0, 2*pi, 30);
ce = [0.12*cos(ae) - c.rc - c.Lc/2; c.Rc*sin(ae)];   % 左端面椭圆，侧视呈圆柱
if ~sp
    bp(P, R, cy, [0.45 0.75 0.95]);
    bp(P, R, ce, [0.30 0.55 0.80]);
else
    Q = [r.xc(k); r.zc(k)];
    bp(Q - [-c.rc; 0], eye(2), cy, [0.45 0.75 0.95]);
    bp(Q - [-c.rc; 0], eye(2), ce, [0.30 0.55 0.80]);
    if t < c.tsep + 2.5
        % 分离方向箭头（直线 + 三角形箭头，避免 quiver 在不同环境下箭头比例不一致）
        x0 = Q(1) - c.Lc/2 - 0.3;
        plot([x0, x0 - 1.0], [Q(2), Q(2)], '-', 'Color', [0.45 0.75 0.95], 'LineWidth', 2);
        fill([x0 - 1.0, x0 - 1.4, x0 - 1.0], [Q(2) + 0.2, Q(2), Q(2) - 0.2], [0.45 0.75 0.95], 'EdgeColor', 'none');
        text(x0 - 1.6, Q(2) + 0.6, '0.35 m/s', 'Color', [0.45 0.75 0.95], 'FontSize', 10);
    end
end
% 近侧太阳帆板（+Y，最后画，位于星体之前）
wing(P, R, ev, 1);
% 推力作用线、质心
if r.on(k)
    g = P + R*G; u = [sin(dl - th); cos(dl - th)];
    plot([g(1), g(1) + 7*u(1)], [g(2), g(2) + 7*u(2)], '--', 'Color', [1 0.4 0.2], 'LineWidth', 1.2);
end
po = P;
plot(po(1), po(2), 'x', 'Color', [0.7 0.7 0.7], 'MarkerSize', 10, 'LineWidth', 2);
if sp
    pn = P + R*[ka*r.s; 0];
    plot(pn(1), pn(2), 'o', 'Color', [1 0.2 0.2], 'MarkerSize', 9, 'LineWidth', 2.5);
    plot(pn(1), pn(2), '+', 'Color', [1 0.2 0.2], 'MarkerSize', 9, 'LineWidth', 2);
end
axis(ax, 'equal');
xlim(ax, [-10 6]); ylim(ax, [-6 17]);
text(-9.6, 16.0, sprintf('t = %5.2f s', t), 'Color', 'w', 'FontSize', 14, 'FontWeight', 'bold');
text(-9.6, 14.8, phs(t, c), 'Color', [1 0.85 0.3], 'FontSize', 11);
text(-9.6, -5.2, 'x  old CoM     o  new CoM     - -  thrust line', 'Color', [0.8 0.8 0.8], 'FontSize', 9);
text(-9.6, -5.9, sprintf('CoM shift and angles drawn x%d (true shift %.3f m)', ka, r.s), 'Color', [0.8 0.8 0.8], 'FontSize', 9);


function panels(r, c, k)
t = r.t; tn = t(k);
yy = {r.dl*180/pi, r.th*180/pi, r.vz};
lb = {'Gimbal angle (deg)', 'Attitude error (deg)', 'Velocity along burn axis (m/s)'};
tl = {'TVC engine gimbal', 'Spacecraft attitude', 'Orbit maneuver \DeltaV'};
for i = 1:3
    ax = axes('Position', [0.55 0.71 - 0.31*(i-1) 0.42 0.22]);
    hold(ax, 'on');
    set(ax, 'Color', [0.08 0.08 0.1], 'XColor', 'w', 'YColor', 'w');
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
    grid(ax, 'on'); box(ax, 'on');
    xlim(ax, [0 c.tf]); ylim(ax, [lo hi]);
    ylabel(lb{i}, 'Color', 'w');
    title(tl{i}, 'Color', 'w');
    if i == 1
        text(0.5, lo + 0.35*(hi - lo), 'red dashed: angle through new CoM', 'Color', [1 0.5 0.5], 'FontSize', 9);
    end
    if i == 3
        xlabel('Time (s)', 'Color', 'w');
    end
end


function s = phs(t, c)
if t < c.tsep
    s = 'Coasting, attitude held';
elseif t < c.tig
    s = 'Cylinder separated to the left (0.35 m/s): CoM shifts right';
elseif t < c.tig + c.tb
    s = 'Main engine burn 10 s: TVC swings engine to thrust through new CoM';
else
    s = 'Burn complete: orbit maneuver done';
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
z = -6 + 23*(0.5 + 0.5*tanh(u(201:400)));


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
