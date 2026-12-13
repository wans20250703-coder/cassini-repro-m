function r = s4_ttn()
% S4_TTN Titan-5 低空飞越大气密度反演（论文 IV.J，式 32~34，图 36）。
% 修改 Fable5.2 版的理由：原模型高度剖面用 1025+0.00155t^2（无依据），密度剖面标高
% 56 km 使 1150 km 处密度约 7e-11，比图 36 的约 1.25e-10 小一半，且不经过论文
% 的“欧拉方程 -> 角动量 R(t) -> 求导 -> 式 34 反演”流程。
% 本版：
%   1) 双曲线飞越近似为直线：r(t)=sqrt(rp^2+(V t)^2)，rp = 2575+1027 km，V = 6 km/s；
%   2) 真实密度取图 36 数字化曲线（对数插值，[P-数字化]）；
%   3) 气动力矩 T = 0.5*CD*rho*V^2*A*L（式 34），CD = 2.1（式 35），A、L 沿用 Python 版 [R]；
%   4) 航天器 Y 轴在 RCS 控制下（表 5 Titan-5：Y 死区 5 mrad），推力器 0.69 N；
%   5) 遥测：角速度（125 ms）与推力器累计冲量（125 ms），按式 (33) 重建 R(t)；
%      方法一：星上超前滞后滤波求导（125 ms）；方法二：地面 1 s 遥测、±15 s 最小二乘斜率；
%   6) 由式 (34) 反演密度，与真值比较。
hk = [1027 1035 1045 1055 1065 1075 1085 1095 1105 1115 1125 1135 1145 1150];
rk = [6.8 5.9 5.0 4.3 3.7 3.2 2.85 2.55 2.3 2.1 1.85 1.6 1.35 1.25]*1e-10;
p = cas_prm();
Iy = p.I(2,2);
Rt = 2575e3; hp = 1027e3; V = 6000;
cd = 2.1; A = 20.0; La = 1.85;
Fth = p.thr_f(3); arm = 1.3;           % R：推力器力臂
Tc = 2*Fth*arm;
db = 5e-3;
dt = 0.125; t0 = -400; t1 = 400;
N = round((t1 - t0)/dt) + 1;
t = t0 + (0:N-1)'*dt;
h = (sqrt((Rt + hp)^2 + (V*t).^2) - Rt)/1e3;
rho = exp(interp1(hk, log(rk), min(h, 1150), 'linear', 'extrap'));
ih = h > 1150;
rho(ih) = rk(end)*exp(-(h(ih) - 1150)/60);
Ta = 0.5*cd*rho.*V^2*A*La;
th = zeros(N,1); w = zeros(N,1); ip = zeros(N,1); u = zeros(N,1);
z = rnd_n(N, 3636);
for k = 1:N-1
    s = th(k) + 20*w(k);
    if abs(s) > db
        u(k) = -sign(s)*Tc;
    end
    ip(k+1) = ip(k) + u(k)*dt;
    acc = (Ta(k) + u(k))/Iy;
    w(k+1) = w(k) + dt*acc;
    th(k+1) = th(k) + dt*w(k) + 0.5*dt^2*acc;
end
wm = w + 2e-7*z;                        % 估计器角速度噪声 [R]
R = Iy*(wm - wm(1)) - ip;               % 式 (33)：ISC*dw - ∫T_PMS（ω×(Iω+H) 项量级 1e-8，忽略）
% 方法一：星上一阶超前滞后求导 s/(tau s + 1)
tau = 8.0;
T1 = zeros(N,1); x = R(1);
for k = 2:N
    x = x + (dt/tau)*(R(k) - x);
    T1(k) = (R(k) - x)/tau;
end
T1 = [T1(round(tau/dt)+1:end); nan(round(tau/dt), 1)];   % 补偿约 tau 的滤波延迟
% 方法二：地面 1 s 遥测，±15 s 窗口最小二乘斜率
ig = 1:round(1/dt):N;
tg = t(ig); Rg = R(ig);
T2g = nan(size(tg));
hw = 15;
for k = 1:numel(tg)
    m = abs(tg - tg(k)) <= hw;
    if sum(m) > 10
        c = [ones(sum(m),1), tg(m) - tg(k)]\Rg(m);
        T2g(k) = c(2);
    end
end
T2 = interp1(tg, T2g, t);
r1 = 2*T1./(cd*V^2*A*La);
r2 = 2*T2./(cd*V^2*A*La);
[~, ic] = min(h);
r.t = t; r.h = h; r.v = V*ones(N,1); r.rho = rho; r.r1 = r1; r.r2 = r2;
r.Ta = Ta; r.T1 = T1; r.T2 = T2; r.th = th; r.u = u;
r.cd = cd; r.V = V; r.hmin = h(ic);
r.rtca = rho(ic); r.r1tca = r1(ic); r.r2tca = r2(ic);
r.r1150 = exp(interp1(hk, log(rk), 1150));
r.Tmax = max(Ta); r.Tc = Tc;
m = h <= 1150 & isfinite(r2) & isfinite(r1);
r.e1 = sqrt(mean(((r1(m) - rho(m))./rho(m)).^2));
r.e2 = sqrt(mean(((r2(m) - rho(m))./rho(m)).^2));
r.thmax = max(abs(th));
r.tgg = 1.5*8.9782e12*(7400 - 3720)/(Rt + hp)^3;
r.hk = hk; r.rk = rk;
