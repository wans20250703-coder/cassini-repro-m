function o = soi_run(dt)
% SOI_RUN 土星入轨点火的变质量速度增量重建（恒推力、恒秒耗量）。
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
