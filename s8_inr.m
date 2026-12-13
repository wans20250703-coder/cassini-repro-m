function r = s8_inr()
% S8_INR 用角动量守恒在轨估计航天器惯量张量（论文 IV.A3，式 2~8）。
% 真实惯量取式 (8)，星上控制器使用式 (1)；反作用轮带 GWE-1 偏置转速，
% 依次绕 X、Y、Z 单轴机动 30 deg（IV.A1 限幅），外力矩 15 uN.m（论文 2000-03-15 值）。
% 遥测：角速度（1e-7 rad/s 噪声）、轮转速（0.05 rpm）、四元数；按式 (6)~(7) 最小二乘。
p = cas_prm();
It = p.I8; Ik = p.I; Iti = inv(It);
G = rw_geo(); T = G.T; J = p.rw_j;
dt = 0.125;
rho = [-1028; -900; -1330]*2*pi/60;
q = [0; 0; 0; 1]; w = zeros(3,1);
te = [15e-6; 0; 0];
r.Ie = zeros(3,3); Pe = zeros(3,3,3);
z = rnd_n(6e5, 5151); iz = 0;
for ax = 1:3
    th = 30*pi/180;
    [~, ~, Ts] = trp(th, p.rw_rate(ax), p.rw_acc(ax), 0);
    n = round((Ts + 120)/dt);
    q0 = q; rho0 = rho;
    P0 = q_dcm(q0);
    om = zeros(n,1); Qm = zeros(n,3);
    e = zeros(3,1); qr0 = q;
    for k = 1:n
        tk = (k-1)*dt;
        [wr, ar] = trp(th, p.rw_rate(ax), p.rw_acc(ax), tk);
        wc = zeros(3,1); wc(ax) = wr; ac = zeros(3,1); ac(ax) = ar;
        h = T*(J*rho);
        tb = Ik*(ac + 0.1*(wc - w) + 2e-3*e) + cross(w, Ik*w + h);
        tw = -(T\tb);
        tw = min(max(tw, -p.rw_tmax), p.rw_tmax);
        wd = Iti*(te - T*tw - cross(w, It*w + T*(J*rho)));
        w = w + dt*wd;
        rho = rho + dt*tw/J;
        q = rk4_q(q, w, dt);
        e = e + dt*(wc - w);
        wm = w + 1e-7*z(iz+(1:3)); iz = iz + 3;
        rm = rho + 0.05*2*pi/60*z(iz+(1:3)); iz = iz + 3;
        P = q_dcm(q);
        Qm(k,:) = (P*(P0'*(T*(J*rho0))) - T*(J*rm))';   % 式 (6) 右端
        om(k) = wm(ax);
    end
    for i = 1:3
        Pe(i, ax, ax) = (om'*om)\(om'*Qm(:,i));             % 式 (7)
    end
end
Ie = zeros(3,3);
for i = 1:3
    for j = 1:3
        Ie(i,j) = Pe(i, j, j);
    end
end
Ie = 0.5*(Ie + Ie');                                       % 两次积估计取平均（IV.A3）
r.Ie = Ie; r.It = It; r.Ik = Ik;
r.emoi = max(abs(diag(Ie) - diag(It))./diag(It));
od = Ie - diag(diag(Ie)); ot = It - diag(diag(It));
r.epoi = max(abs(od(:) - ot(:)));
r.low = (diag(Ik) - diag(Ie))./diag(Ik)*100;
