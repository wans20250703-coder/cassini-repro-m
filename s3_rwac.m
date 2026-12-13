function r = s3_rwac()
% S3_RWAC 三轴四元数静止到静止机动，五次多项式参考轨迹 + PD + 前馈，
% 逐轮 0.098 N.m 限幅（移植 run_stage6.simulate_rwac_fixed）。
p = cas_prm();
I = p.I;
dt = 0.05; tt = 420; tm = 300;
N = round(tt/dt) + 1;
t = lsp(0, tt, N);
trv = [0.12; -0.08; 0.18];
tg = norm(trv);
ax = trv/tg;
q = zeros(N,4); w = zeros(N,3);
bt = zeros(N,3); wt = zeros(N,3); wm = zeros(N,3); rr = zeros(N,3);
ea = zeros(N,1); qe = zeros(N,1);
q(1,:) = [0 0 0 1];
G = rw_geo();
Tw = G.T;
Ti = inv(Tw);
wn = 0.055; zt = 1.10;
qt = q_rv(trv);
for i = 1:N-1
    [s, sd, sdd] = qprf(t(i), tm);
    qr = q_rv(ax*tg*s);
    wr = ax*tg*sd;
    ar = ax*tg*sdd;
    rr(i,:) = wr';
    qi = q(i,:)';
    wi = w(i,:)';
    e = q_err(qr, qi);
    re = 2*e(1:3);
    we = wr - wi;
    ad = ar + wn^2*re + 2*zt*wn*we;
    tb = I*ad + cross(wi, I*wi);
    tw = -(Ti*tb);
    lg = max(abs(tw));
    if lg > 0.098
        tw = tw*(0.098/lg);
    end
    wt(i,:) = tw';
    ta = -(Tw*tw);
    bt(i,:) = ta';
    x = rk4s(@(tq, xx) sdrv(xx, ta, I), t(i), [qi; wi], dt);
    q(i+1,:) = q_nrm(x(1:4))';
    w(i+1,:) = x(5:7)';
    wm(i+1,:) = wm(i,:) + wt(i,:)*dt;
    ea(i) = q_ang(qt, qi);
    qe(i) = abs(norm(qi) - 1);
end
rr(N,:) = rr(N-1,:); bt(N,:) = bt(N-1,:); wt(N,:) = wt(N-1,:);
ea(N) = q_ang(qt, q(N,:)');
qe(N) = abs(norm(q(N,:)) - 1);
r.t = t; r.q = q; r.w = w; r.tau = bt; r.ea = ea; r.wht = wt; r.whm = wm;
r.final_err = ea(N);
r.max_rate = max(sqrt(sum(w.^2, 2)));
r.max_ref = max(sqrt(sum(rr.^2, 2)));
r.max_bt = max(abs(bt(:)));
r.max_wt = max(abs(wt(:)));
r.max_wm = max(abs(wm(:)));
r.max_qe = max(qe);
r.stab = sqrt(mean(ea(t >= 360).^2));
thr = 30e-6;
r.sett = Inf;
i0 = round(tm/dt) + 1;
for i = i0:N
    if ea(i) <= thr && all(ea(i:end) <= thr)
        r.sett = t(i);
        break;
    end
end


function [s, sd, sdd] = qprf(t, d)
% 五次多项式静止到静止轨迹。
if t <= 0
    s = 0; sd = 0; sdd = 0; return;
end
if t >= d
    s = 1; sd = 0; sdd = 0; return;
end
u = t/d;
s = 10*u^3 - 15*u^4 + 6*u^5;
sd = (30*u^2 - 60*u^3 + 30*u^4)/d;
sdd = (60*u - 180*u^2 + 120*u^3)/(d^2);


function xd = sdrv(x, ta, I)
qn = q_nrm(x(1:4));
wn = x(5:7);
wd = I\(ta - cross(wn, I*wn));
xd = [q_dot(qn, wn); wd];
