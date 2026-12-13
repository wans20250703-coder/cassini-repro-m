function o = s3_tlc()
% S3_TLC SOI 主发动机点火期间 TVC 稳定极限环（论文 IV.C2~C3，图 14~18，式 15）。
% 回路：双超前滞后补偿 × 等效延迟 × 0.3 Hz/ζ0.5 滚降 × EGA 一阶滞后 0.036 s
%       × 软支座/推进剂管路间隙（描述函数 N(A)）× 刚体 + 晃动/天线模态。
% 补偿器参数由 lp_dsn 同时满足论文三项指标求得：TVC 0.23 Hz/9 dB/30 deg，
% 以及式 (15) 的极限环频率 0.033 Hz（IV.C2 观测值）。
% 间隙宽度按图 14 的角速度振幅、作动器力臂按图 17 的 LVDT 振幅确定（均为 [R]）。
p = cas_prm();
I = p.I(1,1);
F = p.F_me; La = 0.90;                 % R：沿用 Python 版发动机摆心至质心距离
d = lp_dsn('tvc', p.tvc_bw, p.tvc_gm, p.tvc_pm, 0.033);
Kc = d.K*I/(F*La);
rA = d.rlc;
o.d = d; o.rA = rA;
fn = logspace(log10(0.005), log10(0.5), 800)';
o.fn = fn;
o.Ln = lp_eval(d, fn);
rg = logspace(log10(1.0005), 3, 2000)';
o.Nc = -1./df_bl(rg);
o.Lx = lp_eval(d, d.flc);
% 时域仿真
dt = 0.02; tf = p.t_soi;
n = round(tf/dt) + 1;
ga = 3.6e-4;                          % R：EGA 输出基波幅值（使图 14 角速度振幅约 0.8e-4 rad/s）
b = ga/rA;                            % 单侧间隙
ra = 0.035e-3/ga;                     % R：作动器力臂，使 LVDT 振幅为图 17 的约 0.035 mm
fm = [0.058 0.065 0.074 0.13 0.18];   % P：图 18 观测到的晃动与 RPWS 频率
zm = [0.02 0.02 0.02 0.005 0.02];     % R
cm = [1.0 0.8 1.6 0.3 0.5]*1e-2;      % R：模态反作用系数
km = [0.10 0.10 0.10 0.02 0.05];      % R：基础加速度耦合
wm = 2*pi*fm;
q = zeros(5,1); qd = zeros(5,1);
th = 0; w = 0; y1 = 0; y2 = 0; r1 = 0; r2 = 0; gc = 0; ge = 0;
nd = max(round(d.tau/dt), 0);
bf = zeros(nd + 1, 1);
aw = 1 - exp(-d.wp*dt);
ae = 1 - exp(-dt/p.ega_tau);
wr = 2*pi*p.tvc_rf; zr = p.tvc_rz;
c1 = d.wp/d.wz; c2 = 1 - c1;
z = rnd_n(6*n, 2005);
z = reshape(z, 6, n);
dc = 25;
ns = floor((n-1)/dc) + 1;
o.t = zeros(ns,1); o.w = zeros(ns,1); o.g = zeros(ns,1); o.lv = zeros(ns,1); o.e = zeros(ns,1);
js = 0;
for k = 1:n
    tk = (k-1)*dt;
    e = p.steer*tk - th;
    if mod(k-1, dc) == 0
        js = js + 1;
        o.t(js) = tk; o.w(js) = w; o.g(js) = ge; o.lv(js) = -3.6 + gc*ra*1e3; o.e(js) = e;
    end
    y1 = y1 + aw*(e - y1);
    u1 = c1*e + c2*y1;
    y2 = y2 + aw*(u1 - y2);
    gcmd = Kc*(c1*u1 + c2*y2);
    bf = [gcmd; bf(1:end-1)];
    gd = bf(end);
    r2 = r2 + dt*(wr^2*(gd - r1) - 2*zr*wr*r2);
    r1 = r1 + dt*r2;
    gc = gc + ae*(r1 - gc);
    if gc - ge > b
        ge = gc - b;
    elseif gc - ge < -b
        ge = gc + b;
    end
    ra_ = (F*La*ge - sum(cm(:).*q))/I + 2e-8*z(6,k);
    qdd = -2*zm(:).*wm(:).*qd - wm(:).^2.*q - km(:)*ra_ + 3e-6*z(1:5,k);
    qd = qd + dt*qdd;
    q = q + dt*qd;
    w = w + dt*ra_;
    th = th + dt*w;
end
o.b = b; o.ra = ra; o.ga = ga;
% 末段（图 14：5100~5760 s）基波频率与幅值
ts = dc*dt;
ie = o.t >= 5100;
x = o.w(ie) - mean(o.w(ie));
nx = numel(x);
X = abs(fft(x.*hann_w(nx)));
fx = (0:nx-1)'/(nx*ts);
sb = fx > 0.015 & fx < 0.06;
[~, kx] = max(X.*sb);
o.flc = fx(kx);
o.wamp = max(abs(bp(o.w(ie), ts, o.flc)));
o.wmean = mean(o.w(ie));
o.lamp = max(abs(bp(o.lv(ie), ts, o.flc)));
o.gamp = max(abs(bp(o.g(ie), ts, o.flc)));
% 全程功率谱（图 18，Welch 平均）
[o.pf, o.ps] = wpsd(o.w - mean(o.w), ts, 1024);
fq = [0.033 fm];
o.pk = zeros(size(fq));
for k = 1:numel(fq)
    m = o.pf >= fq(k) - 0.006 & o.pf <= fq(k) + 0.006;
    ff = o.pf(m); pp = o.ps(m);
    [~, j] = max(pp);
    o.pk(k) = ff(j);
end
o.fq = fq;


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
