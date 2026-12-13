function r = s4_spn()
% S4_SPN 星识别暂停期间绕 Z 轴自旋的陀螺外推误差（论文 IV.D2，式 16，图 20、21）。
% 2005-074：Z 轴滑行角速度 3.89 mrad/s，转角 56548.7 mrad（约 9 圈），SID 暂停 4.483 h。
% 误差来源（式 16）：标度因数误差（Z 轴 0.061%，论文实测 35/56548.7）、残余失准
% （体轴常值角速度误差随自旋在 Y 轴表现为正弦，图 20），零偏估计误差。
% SID 恢复后估计值跳变 35 mrad，RWAC 消除该误差（图 21）。
p = cas_prm();
dt = 1; T = 5*3600;
N = round(T/dt) + 1;
t = (0:N-1)'*dt;
wc = 3.89e-3; ac = p.rw_acc2(3);
th = 56.5487;
ts = 300;
[~, ~, Tm] = trp(th, wc, ac, 0);
tsid = 4.483*3600;
sfe = 35/56548.7;                     % P：实测标度因数误差
dm = 6e-6;                            % R：残余失准（按图 20 正弦幅值）
bz = 0.002e-6;                        % R：Z 轴零偏估计误差
wz = zeros(N,1);
for k = 1:N
    wz(k) = trp(th, wc, ac, t(k) - ts);
end
ph = cumsum(wz)*dt;
eI = zeros(N,2); eB = zeros(N,2); ez = zeros(N,1);
for k = 2:N
    b = [dm*wz(k-1); 0];
    c = cos(ph(k-1)); s = sin(ph(k-1));
    eI(k,:) = eI(k-1,:) + dt*([c -s; s c]*b)';
    c = cos(ph(k)); s = sin(ph(k));
    eB(k,:) = ([c s; -s c]*eI(k,:)')';
    ez(k) = ez(k-1) + dt*(sfe*wz(k-1) + bz);
end
z = rnd_n(N, 7474);
ey = eB(:,2) + 2.5e-6*z;              % 图 20 控制误差中的估计噪声 [R]
% 图 21：SID 恢复时 Z 估计跳变，RWAC（ωn=0.055 rad/s、ζ=1.1，Python 版参数）消除
cz = zeros(N,1);
i0 = find(t >= tsid, 1);
wn = 0.055; zt = 1.10;
x = [ez(i0); 0];
A = [0 1; -wn^2 -2*zt*wn];
for k = i0:N
    cz(k) = x(1);
    x = x + dt*(A*x);
end
r.t = t; r.wz = wz; r.ey = ey; r.ez = ez; r.cz = cz;
r.ang = ph(end); r.Tm = Tm; r.tsid = tsid;
r.ezs = ez(i0);
r.ratio = r.ezs/r.ang;
iw = t > ts + 600 & t < ts + Tm - 600;
% 惯性系误差 dm*(sin φ, 1-cos φ) 在体系 Y 上为 dm*(cos φ - 1)：正弦幅值 dm、均值 -dm，
% 故幅值取峰峰值之半，周期数按去均值后的上穿零点计数。
yy = eB(iw,2);
r.yamp = (max(yy) - min(yy))/2;
yy = yy - mean(yy);
r.ncy = sum(yy(1:end-1) < 0 & yy(2:end) >= 0);
% 式 (16) 方差预算（论文代表值；N_walk、N_stability 论文未给值，取 0）
Ts = tsid;
r.v16 = sqrt((0.012e-3)^2 + (0.1e-6*Ts)^2 + (0.0006*th)^2 + (2*0.15e-3)^2);
r.czf = max(abs(cz(t > tsid + 600)));
