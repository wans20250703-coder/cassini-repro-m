function o = s3_tlc()
% S3_TLC SOI 主发动机点火期间 TVC 稳定极限环（论文 IV.C2~C3，图 14~18，式 15）。
% 论文机理：EGA 软支座的柔度与间隙、推进剂管路等非线性 + TVC 算法与制导回路 + 星体挠性
% 的稳定相互作用；式 (15) G(jw)C(jw) = -1/N(γC) 的交点给出振荡频率与幅值。
% 本模型（[R] 为论文未给数值、由论文观测反推的参数）：
%   C(s)：按论文 TVC 指标重建的双超前补偿（lp_dsn）× 0.3 Hz/ζ0.5 滚降 × 0.036 s EGA 滞后，
%         串联制导回路积分 (1+wi/s)；wi 由“低频 -180 deg 穿越 = 论文观测 0.033 Hz”求出；
%   N(A)：软支座“柔度 + 间隙”描述函数（df_sm，实数），软支座相对刚度 n0 [R]、间隙 d [R]；
%         制导积分使回路条件稳定，降低增益会失稳，故 -1/N 与 G C 在负实轴的交点是稳定极限环；
%   GSC ：刚体 + 0.058/0.065/0.074 Hz 晃动、0.13 Hz RPWS、0.18 Hz 二阶晃动弱耦合模态（图 18）。
% 间隙 d 按图 14 角速度振幅、作动器力臂按图 17 LVDT 振幅确定。
p = cas_prm();
I = p.I(1,1);
F = p.F_me; La = 0.90;                 % R：沿用 Python 版发动机摆心至质心距离
d = lp_dsn('tvc', p.tvc_bw, p.tvc_gm, p.tvc_pm);
o.d0 = d;
f0 = 0.033;
% 扫描 wi 找 f0 处开环相位穿越 -180 deg 的点（|L|>1 的低频穿越），再二分细化。
wg = 2*pi*logspace(-3, log10(0.3), 400)';
eg = zeros(size(wg));
for k = 1:numel(wg)
    eg(k) = lph(d, wg(k), f0);
end
kk = find(sign(eg(1:end-1)) ~= sign(eg(2:end)) & abs(eg(1:end-1)) < pi/2 & abs(eg(2:end)) < pi/2);
if isempty(kk)
    [~, kk] = min(abs(eg));
    d.wi = wg(kk);
    o.wi_ok = 0;
else
    kk = kk(1);
    a = wg(kk); b = wg(kk+1); ea = eg(kk);
    for it = 1:50
        c = sqrt(a*b); ec = lph(d, c, f0);
        if sign(ec) == sign(ea)
            a = c; ea = ec;
        else
            b = c;
        end
    end
    d.wi = sqrt(a*b);
    o.wi_ok = 1;
end
m = lp_mrg(d, p.tvc_bw);
d.bw = m.bw; d.gm = m.gm; d.pm = m.pm;
o.d = d;
fs = logspace(log10(0.005), log10(p.tvc_bw), 4000)';
Ls = lp_eval(d, fs);
ph = unwrap(angle(Ls));
ea = angle(-Ls);
k = find(sign(ea(1:end-1)) ~= sign(ea(2:end)) & abs(ea(1:end-1)) < pi/2 & abs(Ls(1:end-1)) > 1, 1);
if isempty(k)
    [~, k] = min(abs(ea) + 10*(abs(Ls) <= 1));
    o.fdf = fs(k); o.Lx = Ls(k);
else
    % 相邻两点线性插值求 -180 deg 穿越
    r = ea(k)/(ea(k) - ea(k+1));
    o.fdf = 10^(log10(fs(k)) + r*(log10(fs(k+1)) - log10(fs(k))));
    o.Lx = lp_eval(d, o.fdf);
end
o.lgm = 20*log10(abs(o.Lx));
n0 = 0.05;                            % R：软支座相对刚度
Ns = 1/abs(o.Lx);
rr = logspace(0, 3, 6000)';
Nr = df_sm(rr, n0);
o.rA = interp1(Nr, rr, Ns);
o.n0 = n0; o.Ns = Ns;
fn = logspace(log10(0.005), log10(0.5), 1500)';
o.fn = fn; o.Ln = lp_eval(d, fn);
o.Nc = -1./df_sm(logspace(0, 2, 400)', n0);
% 时域仿真
dt = 0.02; tf = p.t_soi;
n = round(tf/dt) + 1;
ge1 = 3.67e-4;                        % R：发动机摆角基波幅值（对应图 14 角速度振幅约 0.8e-4 rad/s）
A = ge1/Ns;                           % 作动器（软支座输入）幅值
dd = A/o.rA;                          % 间隙
ra = 0.035e-3/A;                      % R：作动器 LVDT 每弧度位移（使图 17 振幅约 0.035 mm）
fm = [0.058 0.065 0.074 0.13 0.18];   % P：图 18 观测到的晃动与 RPWS 频率
zm = [0.02 0.02 0.02 0.005 0.02];     % R
cm = [1.0 0.8 1.6 0.3 0.5]*10;        % R：模态反作用系数（使图 18 晃动/RPWS 谱峰可见）
qf = [1 2 2 5 5]'*1e-4;               % R：推力脉动对各模态的随机激励
km = [0.10 0.10 0.10 0.02 0.05];      % R：基础加速度耦合
wm = 2*pi*fm;
q = zeros(5,1); qd = zeros(5,1);
th = 0; w = 0; zi = 0; r1 = 0; r2 = 0; gc = 0;
nd = max(round(d.tau/dt), 0);
bf = zeros(nd + 1, 1);
% 超前环节与 EGA 滞后用双线性（Tustin）离散：超前极点约 37 Hz 高于 50 Hz 仿真的奈奎斯特频率，
% 一阶前向离散会使 0.23 Hz 处增益减半、相位多滞后约 35 deg 并导致发散；Tustin 在 0.03~0.23 Hz
% 与 lp_eval 的连续频响相差 <1 deg（低频）~4 deg（穿越频率）。
cc = 2/dt;
b0 = (d.wp/d.wz)*(cc + d.wz)/(cc + d.wp);
b1 = (d.wp/d.wz)*(d.wz - cc)/(cc + d.wp);
a1 = (cc - d.wp)/(cc + d.wp);
we = 1/p.ega_tau;
ea = (cc - we)/(cc + we); eb = we/(cc + we);
up = 0; v1 = 0; v2 = 0; rp = 0;
wr = 2*pi*p.tvc_rf; zr = p.tvc_rz;
z = rnd_n(6*n, 2005);
z = reshape(z, 6, n);
dc = 25;
ns = floor((n-1)/dc) + 1;
o.t = zeros(ns,1); o.w = zeros(ns,1); o.g = zeros(ns,1); o.lv = zeros(ns,1); o.e = zeros(ns,1);
js = 0;
for k = 1:n
    tk = (k-1)*dt;
    e = p.steer*tk - th;
    if gc > dd
        ge = n0*gc + (1 - n0)*(gc - dd);
    elseif gc < -dd
        ge = n0*gc + (1 - n0)*(gc + dd);
    else
        ge = n0*gc;
    end
    if mod(k-1, dc) == 0
        js = js + 1;
        o.t(js) = tk; o.w(js) = w; o.g(js) = ge; o.lv(js) = -3.6 + gc*ra*1e3; o.e(js) = e;
    end
    zi = zi + e*dt;
    u0 = e + d.wi*zi;
    v1n = a1*v1 + b0*u0 + b1*up; up = u0;
    v2 = a1*v2 + b0*v1n + b1*v1; v1 = v1n;
    gcmd = Kc(d, I, F, La)*v2;
    bf = [gcmd; bf(1:end-1)];
    gd = bf(end);
    r2 = r2 + dt*(wr^2*(gd - r1) - 2*zr*wr*r2);
    r1 = r1 + dt*r2;
    gc = ea*gc + eb*(r1 + rp); rp = r1;
    ar = (F*La*ge - sum(cm(:).*q))/I + 2e-8*z(6,k);
    qdd = -2*zm(:).*wm(:).*qd - wm(:).^2.*q - km(:)*ar + qf.*z(1:5,k);
    qd = qd + dt*qdd;
    q = q + dt*qd;
    w = w + dt*ar;
    th = th + dt*w;
end
o.dd = dd; o.ra = ra; o.A = A;
% 末段（图 14：5100~5760 s）基波频率与幅值
ts = dc*dt;
ie = o.t >= 5100;
x = o.w(ie) - mean(o.w(ie));
nx = numel(x);
X = abs(fft(x.*hann_w(nx)));
fq = (0:nx-1)'/(nx*ts);
sb = fq > 0.015 & fq < 0.06;
[~, kx] = max(X.*sb);
o.flc = fq(kx);
o.wamp = max(abs(bp(o.w(ie), ts, o.flc)));
o.wmean = mean(o.w(ie));
o.lamp = max(abs(bp(o.lv(ie), ts, o.flc)));
i1 = o.t >= 600 & o.t <= 1200;
o.wamp1 = max(abs(bp(o.w(i1), ts, o.flc)));
% 全程功率谱（图 18，Welch 平均）
[o.pf, o.ps] = wpsd(o.w - mean(o.w), ts, 1024);
o.fq = [0.033 fm];
o.pk = zeros(size(o.fq));
for k = 1:numel(o.fq)
    m = o.pf >= o.fq(k) - 0.006 & o.pf <= o.fq(k) + 0.006;
    ff = o.pf(m); pp = o.ps(m);
    [~, j] = max(pp);
    o.pk(k) = ff(j);
end


function k = Kc(d, I, F, La)
k = d.K*I/(F*La);


function e = lph(d, wi, f0)
% 制导积分频率为 wi 时，f0 处开环相位与 -180 deg 之差（rad）。
% 以 -180 deg 为零点的折叠相位差，取值 (-pi, pi]。
d.wi = wi;
e = angle(-lp_eval(d, f0));


function w = hann_w(n)
w = 0.5 - 0.5*cos(2*pi*(0:n-1)'/(n-1));


function y = bp(x, ts, f0)
% 以 f0 为中心、±30% 带宽的 FFT 带通，取出基波分量。
x = x(:) - mean(x);
n = numel(x);
X = fft(x);
f = (0:n-1)'/(n*ts);
f = min(f, 1/ts - f);
X(abs(f - f0) > 0.3*f0) = 0;
y = real(ifft(X));


function [f, P] = wpsd(x, ts, nw)
% Welch 平均周期图（汉宁窗、50% 重叠），单边功率谱密度。
x = x(:);
w = hann_w(nw);
st = nw/2;
nseg = floor((numel(x) - nw)/st) + 1;
P = zeros(nw, 1);
for k = 1:nseg
    s = x((k-1)*st + (1:nw)).*w;
    P = P + abs(fft(s)).^2;
end
P = P/(nseg*sum(w.^2))*ts*2;
f = (0:nw-1)'/(nw*ts);
P = P(1:nw/2+1); f = f(1:nw/2+1);
