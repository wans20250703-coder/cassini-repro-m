function r = s3_bob()
% S3_BOB RCS Bang-Off-Bang 单轴死区控制与极限环（移植 run_stage5.sim_bob）。
% 运动学欧拉积分：rate 前向欧拉，theta 含 0.5*dt^2*acc 项。
p = cas_prm();
Ixx = p.I(1,1);
db = 2.0e-3;          % 论文表 5：±2 mrad
rb = 0.72*db;
tau = 0.12;
dst = 1.8e-5;
rg = 8.0e-6;
dt = 0.05;
N = 36001;
t = (0:N-1)'*dt;
th = zeros(N,1); rt = zeros(N,1); cm = zeros(N,1); fr = zeros(N,1);
th(1) = 2.15e-3;
rs = -1;
for i = 1:N-1
    a = th(i); w = rt(i);
    sd = 0.5*w*abs(w)*Ixx/tau;
    pr = a + sd;
    if rs == 0
        if pr > db
            rs = -1;
        elseif pr < -db
            rs = 1;
        end
    else
        if abs(a) <= rb && rs*w > 0
            rs = 0;
        elseif abs(w) > rg && a*w < 0
            rs = 0;
        end
    end
    tc = rs*tau;
    cm(i) = tc;
    fr(i) = double(rs ~= 0);
    ac = (tc + dst)/Ixx;
    rt(i+1) = w + dt*ac;
    th(i+1) = a + dt*w + 0.5*dt*dt*ac;
end
cm(N) = cm(N-1); fr(N) = fr(N-1);
ss = t >= 300;
r.t = t; r.th = th; r.rt = rt; r.cm = cm; r.fr = fr; r.db = db;
r.peak = max(abs(th(ss)));
r.rms = sqrt(mean(th(ss).^2));
r.mrt = max(abs(rt));
r.duty = mean(fr(ss));
r.nsw = sum(abs(diff(cm)) > 0.5*tau);
