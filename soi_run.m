function o = soi_run(dt)
% SOI_RUN 土星入轨点火变质量重建：论文 M0=4522 kg、T=5780.5 s、Isp=2987.1 N.s/kg，
% 推力取式 (30) 的重建值 441.9 N（恒推力、恒秒耗量）。
p = cas_prm();
n = round(p.t_soi/dt) + 1;
t = zeros(n,1); m = zeros(n,1); dv = zeros(n,1);
m(1) = p.m0_soi;
for k = 2:n
    t(k) = (k-1)*dt;
    mo = m(k-1);
    mn = mo - p.mdot_me*dt;
    if mn <= 0
        error('cas:soimass', 'SOI 质量变为非正值。');
    end
    dv(k) = dv(k-1) + p.ve_me*log(mo/mn);
    m(k) = mn;
end
o.t = t; o.m = m; o.dv = dv;
o.mp = m(1) - m(end);
o.dv_end = dv(end);
o.isp = p.isp_me;
o.m0 = p.m0_soi;
mm = p.m0_soi - p.F_me*p.t_soi/(2*p.ve_me);
o.amid = p.F_me*cos(p.th_soi)/mm;                 % 式 29 左端
o.F29 = p.a_soi*p.m0_soi/(cos(p.th_soi) + p.a_soi*p.t_soi/(2*p.ve_me));
o.F30 = p.F_me;
