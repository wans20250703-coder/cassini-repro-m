function o = s3_tlc()
% S3_TLC SOI 主发动机点火期间 TVC 稳定极限环（论文 IV.C2~C3，图 14~18，式 15）。
% 论文机理：EGA/发动机软支座间隙等非线性 + TVC 算法 + 星体挠性动力学的稳定相互作用。
% 本模型：
%   C(s)  ：按论文 TVC 指标（0.23 Hz、9 dB、30 deg）重建的双超前补偿 + 延迟
%           + 0.3 Hz/ζ0.5 滚降 + 0.036 s EGA 滞后（lp_dsn/lp_eval）
%   N(A)  ：软支座间隙描述函数（df_bl）
%   GSC(s)：刚体 1/(I s^2) × 一阶高 g 晃动的零极点对（摆模型：反共振 fz、共振 fp）
%           fp = 0.058 Hz 取图 18 的晃动峰；fz、阻尼为 [R]，由式 (15) 极限环频率 0.033 Hz 定出
%   其余晃动 0.065/0.074 Hz、RPWS 0.13 Hz、二阶晃动 0.18 Hz 以弱耦合模态加入（图 18 谱峰）。
% 时域仿真验证描述函数预测的振荡是稳定且持续的（不是会在 2 min 内衰减的晃动）。
p = cas_prm();
I = p.I(1,1);
F = p.F_me; La = 0.90;                 % R：沿用 Python 版发动机摆心至质心距离
d = lp_dsn('tvc', p.tvc_bw, p.tvc_gm, p.tvc_pm);
Kc = d.K*I/(F*La);
fz = 0.0331; zz = 0.02; fp = 0.058; zp = 0.05;     % fz、zz、zp 为 [R]
Hs = @(f) slh(f, fz, zz, fp, zp);
Lf = @(f) lp_eval(d, f).*Hs(f);
[fx, rx] = df_x(Lf, 0.01, 0.2);
o.d = d; o.fdf = fx(1); o.rA = rx(1); o.fz = fz; o.fp = fp;
fn = logspace(log10(0.01), log10(0.5), 1500)';
o.fn = fn; o.Ln = Lf(fn);
rg = logspace(log10(1.0005), 3, 2000)';
o.Nc = -1./df_bl(rg);
o.Lx = Lf(o.fdf);
% 时域仿真
dt = 0.02; tf = p.t_soi;
n = round(tf/dt) + 1;
ga = 2.0e-4;                          % R：间隙输入基波幅值（按图 14 角速度振幅取）
b = ga/o.rA;                          % 单侧间隙
ra = 0.035e-3/ga;                     % R：作动器力臂（使 LVDT 振幅为图 17 的约 0.035 mm）
wz = 2*pi*fz; wp = 2*pi*fp;
ha = wp^2/wz^2;
hb1 = 2*ha*(zz*wz - zp*wp); hb0 = wp^2*(1 - ha);
fm = [0.065 0.074 0.13 0.18];         % P：图 18 其余谱峰频率
zm = [0.02 0.02 0.005 0.02];          % R
cm = [0.8 1.2 0.3 0.5]*1e-2;          % R：模态反作用系数
km = [0.10 0.10 0.02 0.05];           % R：基础加速度耦合
wm = 2*pi*fm;
q = zeros(4,1); qd = zeros(4,1);
th = 0; w = 0; y1 = 0; y2 = 0; r1 = 0; r2 = 0; gc = 0; ge = 0; s1 = 0; s2 = 0;
nd = max(round(d.tau/dt), 0);
bf = zeros(nd + 1, 1);
aw = 1 - exp(-d.wp*dt);
ae = 1 - exp(-dt/p.ega_tau);
wr = 2*pi*p.tvc_rf; zr = p.tvc_rz;
c1 = d.wp/d.wz; c2 = 1 - c1;
z = rnd_n(5*n, 2005);
z = reshape(z, 5, n);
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
    u = F*La*ge/I + 2e-8*z(5,k);
    s2 = s2 + dt*(u - 2*zp*wp*s2 - wp^2*s1);
    s1 = s1 + dt*s2;
    ar = ha*u + hb0*s1 + hb1*s2 - sum(cm(:).*q)/I;
    qdd = -2*zm(:).*wm(:).*qd - wm(:).^2.*q - km(:)*ar + 3e-6*z(1:4,k);
    qd = qd + dt*qdd;
    q = q + dt*qd;
    w = w + dt*ar;
    th = th + dt*w;
end
o.b = b; o.ra = ra; o.ga = ga;
% 末段（图 14：5100~5760 s）基波频率与幅值
ts = dc*dt;
ie = o.t >= 5100;
x = o.w(ie) - mean(o.w(ie));
nx = numel(x);
X = abs(fft(x.*hann_w(nx)));
fq = (0:nx-1)'/(nx*ts);
sb = fq > 0.015 & fq < 0.05;
[~, kx] = max(X.*sb);
o.flc = fq(kx);
o.wamp = max(abs(bp(o.w(ie), ts, o.flc)));
o.wmean = mean(o.w(ie));
o.lamp = max(abs(bp(o.lv(ie), ts, o.flc)));
% 振荡持续性：前段（600~1200 s）与末段振幅之比
i1 = o.t >= 600 & o.t <= 1200;
o.wamp1 = max(abs(bp(o.w(i1), ts, o.flc)));
% 全程功率谱（图 18，Welch 平均）
[o.pf, o.ps] = wpsd(o.w - mean(o.w), ts, 1024);
o.fq = [0.033 0.058 fm];
o.pk = zeros(size(o.fq));
for k = 1:numel(o.fq)
    m = o.pf >= o.fq(k) - 0.006 & o.pf <= o.fq(k) + 0.006;
    ff = o.pf(m); pp = o.ps(m);
    [~, j] = max(pp);
    o.pk(k) = ff(j);
end


function H = slh(f, fz, zz, fp, zp)
% 晃动摆模型的零极点对（静增益 1）。
s = 1i*2*pi*f(:);
wz = 2*pi*fz; wp = 2*pi*fp;
H = (s.^2/wz^2 + 2*zz*s/wz + 1)./(s.^2/wp^2 + 2*zp*s/wp + 1);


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
