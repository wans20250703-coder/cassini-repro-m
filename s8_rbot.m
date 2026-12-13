function r = s8_rbot()
% S8_RBOT 反作用轮偏置优化工具 RBOT（论文 IV.A5，式 13）。
% 给定两次偏置之间的科学机动姿态/角速度时间历程与环境力矩，按惯性系总角动量守恒
% 求三轮转速，代价 J = Σ∫ W(ω_i) ω_i dt（式 13），W 在 ±300 rpm 内很大（趋近 0 rpm 时急剧增大），
% 300 rpm 处小，随转速缓慢增大，超过 1850 rpm 后极大；用 Nelder-Mead 单纯形法求最优偏置（论文方法）。
% 科学机动序列为 [R] 合成：7 天、每 6 h 一次“基准姿态 -> 目标（绕随机轴 20~40 deg）-> 停留 -> 返回基准”，
% 环境力矩取 GWE-1 量级 [2.37 -0.49 2.03] uN.m。原版随机游走姿态累计遍历全天球，任何偏置都会让某个轮
% 长时间处于低速区，不代表按基准姿态组织的科学序列。
p = cas_prm();
I = p.I; G = rw_geo(); T = G.T; J = p.rw_j;
dt = 120; tf = 7*86400;
t = (0:dt:tf)';
N = numel(t);
z = rnd_n(3*40, 1313);
q = [0; 0; 0; 1];
Qs = zeros(N, 4); Hb = zeros(N, 3);
j = 1;
for k = 1:N
    seg = floor(t(k)/21600) + 1;
    tl = t(k) - (seg - 1)*21600;
    ax = z(3*(seg-1)+(1:3)); ax = ax/norm(ax);
    th = (20 + 20*abs(z(3*seg)))*pi/180;
    if tl < 10800
        ws = trp(th, 2.0e-3, 12e-6, tl);
    else
        ws = -trp(th, 2.0e-3, 12e-6, tl - 10800);
    end
    wv = ax*ws;
    Hb(k,:) = (I*wv)';
    Qs(k,:) = q';
    q = q_nrm(q + dt*q_dot(q, wv));
end
te = [2.37; -0.49; 2.03]*1e-6;
Hi = zeros(N, 3); Hacc = zeros(3,1);
for k = 1:N
    P = q_dcm(Qs(k,:)');
    Hi(k,:) = Hacc';
    Hacc = Hacc + dt*(P'*te);
end
Ti = inv(T);
Pm = zeros(N, 9); Cc = zeros(N, 3);
for k = 1:N
    P = q_dcm(Qs(k,:)');
    Pm(k,:) = reshape(P', 1, 9);
    Cc(k,:) = (P*Hi(k,:)')' - Hb(k,:);
end
fh = @(hb) cst(hb, Pm, Cc, Ti, J, dt);
h0 = [0; 0; 0];
op = optimset('TolX', 1e-6, 'TolFun', 1e-6, 'MaxIter', 3000, 'MaxFunEvals', 6000, 'Display', 'off');
best = Inf;
st = [T*(J*[1000; -1000; 1000]*2*pi/60), T*(J*[-1000; 1000; -1000]*2*pi/60), T*(J*[1000; 1000; -1000]*2*pi/60)];
for i = 1:size(st,2)
    hj = fminsearch(fh, st(:,i), op);
    cj = fh(hj);
    if cj < best
        best = cj; hb = hj;
    end
end
[r.J0, r.lo0, r.mx0] = cst(h0, Pm, Cc, Ti, J, dt);
[r.J1, r.lo1, r.mx1, rpm] = cst(hb, Pm, Cc, Ti, J, dt);
r.t = t; r.rpm = rpm; r.hb = hb;
r.dpd = r.lo1/7;                     % 每轮每天低速区小时数（三轮最大）
r.rev = sum(abs(rpm), 1)*dt/60/1e6;  % 百万转


function [c, lo, mx, rpm] = cst(hb, Pm, Cc, Ti, J, dt)
hw = [Pm(:,1)*hb(1) + Pm(:,2)*hb(2) + Pm(:,3)*hb(3), ...
      Pm(:,4)*hb(1) + Pm(:,5)*hb(2) + Pm(:,6)*hb(3), ...
      Pm(:,7)*hb(1) + Pm(:,8)*hb(2) + Pm(:,9)*hb(3)] + Cc;
rpm = hw*Ti'/J*60/(2*pi);
a = abs(rpm);
W = zeros(size(a));
m1 = a < 300;
% 低速区权重须使被积函数 W*|ω| 高于工作区（<=1.52*1850 rpm），否则优化反而偏好 100~300 rpm
W(m1) = 10*(1 + (300./max(a(m1), 1)).^2);
m2 = a >= 300 & a <= 1850;
W(m2) = 1 + (a(m2) - 300)/3000;
m3 = a > 1850;
W(m3) = 1.52 + ((a(m3) - 1850)/20).^2;
c = sum(sum(W.*a))*dt/3600/1e3;
lo = max(sum(m1, 1))*dt/3600;
mx = max(a(:));
