function r = s3_tvc()
% S3_TVC 主发动机推力矢量控制：EGA 一阶滞后 + 0.09 Hz 晃动 + 0.70 Hz 挠性，
% 定步长 RK4，dt=0.002 s，200 s（移植 run_stage5.sim_tvc）。
p = cas_prm();
dt = 0.002; N = 100001;
t = (0:N-1)'*dt;
c.Iyy = p.I(2,2); c.F = 445; c.La = 0.90; c.ta = 0.036; c.gl = 2.0*pi/180;
c.sw = 2*pi*0.09; c.sz = 0.10; c.fw = 2*pi*0.70; c.fz = 0.025;
c.kp = 0.075; c.kd = 0.55;
st = zeros(7,1); st(1) = 0.35e-3;
hs = zeros(N,7); ch = zeros(N,1); qh = zeros(N,1);
fh = @(tt, x) tdrv(x, c);
for i = 1:N
    hs(i,:) = st';
    sn = st(1) + 0.035*st(4) + 0.015*st(6);
    ch(i) = min(max(-c.kp*sn - c.kd*st(2), -c.gl), c.gl);
    qh(i) = c.F*c.La*st(3);
    if i == N
        break;
    end
    st = rk4s(fh, t(i), st, dt);
    if t(i) >= 2.0 && t(i) < 2.08
        st(5) = st(5) + 2.0e-6;
        st(7) = st(7) + 1.0e-6;
    end
end
th = hs(:,1); gm = hs(:,3); sl = hs(:,4); fx = hs(:,6);
r.t = t; r.th = th; r.rt = hs(:,2); r.gm = gm; r.sl = sl; r.fx = fx; r.cmd = ch; r.tq = qh;
r.fin_pk = max(abs(th(t >= 120)));
r.max_g = max(abs(gm));
r.max_r = max(abs(hs(:,2)));
ts = (0:150)'*dt;
ys = 1 - exp(-ts/c.ta);
r.ts = ts; r.ys = ys;
r.tau = ts(find(ys >= 1 - exp(-1), 1));
mk = t >= 20;
n = sum(mk);
ff = (0:floor(n/2))'/(n*dt);
xs = sl(mk) - mean(sl(mk));
xf = fx(mk) - mean(fx(mk));
Ss = abs(fft(xs)); Ss = Ss(1:floor(n/2)+1);
Sf = abs(fft(xf)); Sf = Sf(1:floor(n/2)+1);
sb = ff >= 0.04 & ff <= 0.18 & ff > 0;
fb = ff >= 0.40 & ff <= 1.00 & ff > 0;
fs = ff(sb); [~, k] = max(Ss(sb)); r.slosh_pk = fs(k);
fq = ff(fb); [~, k] = max(Sf(fb)); r.flex_pk = fq(k);


function xd = tdrv(x, c)
sn = x(1) + 0.035*x(4) + 0.015*x(6);
cm = min(max(-c.kp*sn - c.kd*x(2), -c.gl), c.gl);
gr = (cm - x(3))/c.ta;
ra = (c.F*c.La*x(3) - 1.2*x(4) - 0.35*x(6))/c.Iyy;
sa = -2*c.sz*c.sw*x(5) - c.sw^2*x(4) - 0.10*ra;
fa = -2*c.fz*c.fw*x(7) - c.fw^2*x(6) - 0.018*ra;
xd = [x(2); ra; gr; x(5); sa; x(7); fa];
