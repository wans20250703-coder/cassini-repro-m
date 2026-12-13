function r = s4_ttn()
% S4_TTN 由气动力矩反演 Titan 大气密度（移植 run_stage8 + run_stage9 尺度修正）。
% 剖面为指数型替代模型，绝对尺度按论文 Titan-5 最近点 6.8e-10 kg/m^3 校准。
t = (-900:0.5:900)';
h = 1025 + 0.00155*t.^2;
v = max(6000 - 0.08*abs(t), 5850);
cd = 2.10; A = 20.0; L = 1.85;
sc = 6.8e-10/3.453075400e-11;
rho = 2.2e-11*exp(-(h - 1050)/56)*sc;
fd = 0.5*rho.*v.^2*cd*A;
tt = fd*L;
md = 1 + 0.008*sin(2*pi*t/210) + 0.004*cos(2*pi*t/95);
to = tt.*md;
rr = 2*to./(v.^2*cd*A*L);
tr = 0.5*rr.*v.^2*cd*A*L;
de = (rr - rho)./rho;
tc = (tr - to)./max(abs(to), 1e-30);
[pk, ip] = max(rr);
r.t = t; r.h = h; r.v = v; r.rho = rho; r.rr = rr; r.tt = tt; r.to = to; r.tr = tr; r.de = de;
r.cd = cd;
r.pos = mean(rr > 0);
r.drms = sqrt(mean(de.^2));
r.trms = sqrt(mean(tc.^2));
r.sym = max(abs(rr - flipud(rr)))/max(rr);
r.tpk = t(ip);
r.pk = pk;
r.vmin = min(v);
r.vmax = max(v);
