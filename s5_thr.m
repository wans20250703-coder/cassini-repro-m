function r = s5_thr()
% S5_THR 由反作用轮偏置事件在轨标定推力器推力（论文 IV.E8，式 22~28）及加速度计法。
% 场景（IV.E8）：航天器对地、推力器控制，死区 [2 2 2] mrad；三个反作用轮由电机加速到偏置转速
% （GWE-1 的 -1028/-900/-1330 rpm），电机反作用力矩由推力器抵消，全程 <20 min。
% 遥测：角速度（估计器噪声）、轮转速、各推力器累计开机时间（125 ms）。
% 估计：式 (26)~(28) 最小二乘。Y 向推力器总是成对点火，UZ 秩为 2（论文结论），
% 只能估计成对平均值或四台平均值；8 台平均值用 UXYZ。
% 推力器几何、质心偏移和个体推力差异为 [R]（论文未给数值），真推力均值取 0.69 N（2005 年）。
p = cas_prm();
I = p.I; Ii = inv(I);
G = rw_geo(); T = G.T; J = p.rw_j;
Lx = 1.3; Ly = 1.3; Lzz = 2.0; Lzy = 2.0; ex = 0.01; ey = 0.02; ez = 1.6;
Q = [-(Ly-ey) -(Ly-ey) +(Ly+ey) +(Ly+ey) +(Lzy-ez) +(Lzy-ez) -(Lzy-ez) -(Lzy-ez);
     +(Lx-ex) -(Lx+ex) -(Lx+ex) +(Lx-ex) 0 0 0 0;
     0 0 0 0 -(Lx-ex) +(Lx+ex) -(Lx+ex) +(Lx-ex)];
Ft = 0.69*(1 + [0.02 -0.01 0.015 -0.02 0.01 -0.015 0.02 -0.005]');
dt = 0.125; tf = 1200; N = round(tf/dt);
rf = [-1028; -900; -1330]*2*pi/60;
tm = 0.03;                                 % R：电机加速力矩
db = 2e-3;
th = zeros(3,1); w = zeros(3,1); rho = zeros(3,1);
tau = zeros(8,1);
ns = 80; ks = round(linspace(1, N, ns + 1));
S.w = zeros(ns+1, 3); S.H = zeros(ns+1, 3); S.tau = zeros(ns+1, 8); S.G = zeros(ns+1, 3);
Gi = zeros(3,1);
z = rnd_n(3*(N+1), 8282);
js = 1;
S.w(1,:) = w'; S.H(1,:) = (T*(J*rho))'; S.tau(1,:) = tau'; S.G(1,:) = Gi';
for k = 1:N
    ud = sign(rf - rho).*(abs(rf - rho) > 1e-3)*tm;
    sx = th + 10*w;
    f = zeros(8,1);
    cx = (abs(sx(1)) > db)*(-sign(sx(1)));
    cy = (abs(sx(2)) > db)*(-sign(sx(2)));
    cz = (abs(sx(3)) > db)*(-sign(sx(3)));
    if cx ~= 0 && cy ~= 0
        f(zsel(cx, cy)) = 1;
    elseif cx > 0
        f([3 4]) = 1;
    elseif cx < 0
        f([1 2]) = 1;
    elseif cy > 0
        f([1 4]) = 1;
    elseif cy < 0
        f([2 3]) = 1;
    end
    if cz > 0
        f([6 8]) = 1;
    elseif cz < 0
        f([5 7]) = 1;
    end
    tq = Q*(Ft.*f);
    tau = tau + f*dt;
    H = T*(J*rho);
    Hd = T*ud;
    gy = cross(w, I*w + H);
    wd = Ii*(tq - gy - Hd);
    Gi = Gi + gy*dt;
    th = th + dt*w + 0.5*dt^2*wd;
    w = w + dt*wd;
    rho = rho + dt*ud/J;
    if k == ks(js+1)
        js = js + 1;
        S.w(js,:) = (w + 1e-7*z(3*k+(1:3)))';
        S.H(js,:) = (T*(J*(rho + 1e-3*z(3*k+(1:3)))))';
        S.tau(js,:) = (round(tau/0.001)*0.001)';
        S.G(js,:) = Gi';
    end
end
dW = S.w(2:end,:) - repmat(S.w(1,:), ns, 1);
V = (I*dW')' + S.H(2:end,:) - repmat(S.H(1,:), ns, 1) + S.G(2:end,:) - repmat(S.G(1,:), ns, 1);
dTa = S.tau(2:end,:) - repmat(S.tau(1,:), ns, 1);
Vxy = reshape(V(:,1:2)', [], 1);
Uxy = zeros(2*ns, 4);
for j = 1:ns
    Uxy(2*j-1,:) = Q(1,1:4).*dTa(j,1:4);
    Uxy(2*j,:)   = Q(2,1:4).*dTa(j,1:4);
end
Vz = V(:,3);
Uz = repmat(Q(3,5:8), ns, 1).*dTa(:,5:8);
Uzz = [Uz(:,1) + Uz(:,3), Uz(:,2) + Uz(:,4)];
Uzzz = sum(Uz, 2);
Vxyz = reshape(V', [], 1);
Uxyz = zeros(3*ns, 1);
for j = 1:ns
    Uxyz(3*j-2) = Q(1,:)*dTa(j,:)';
    Uxyz(3*j-1) = Q(2,1:4)*dTa(j,1:4)';
    Uxyz(3*j)   = Q(3,5:8)*dTa(j,5:8)';
end
r.Pz = Uxy\Vxy;
r.Pzz = Uzz\Vz;
r.Pzzz = Uzzz\Vz;
r.Pm = Uxyz\Vxyz;
r.rk_xy = rank(Uxy);
r.cxy = cond(Uxy);
r.rk_z = rank(Uz, 1e-6*norm(Uz));
r.Ft = Ft;
r.ePz = max(abs(r.Pz - Ft(1:4))./Ft(1:4));
r.ePzz = max(abs(r.Pzz - [mean(Ft([5 7])); mean(Ft([6 8]))])./[mean(Ft([5 7])); mean(Ft([6 8]))]);
r.ePzzz = abs(r.Pzzz - mean(Ft(5:8)))/mean(Ft(5:8));
r.ePm = abs(r.Pm - mean(Ft))/mean(Ft);
r.thm = max(abs(th));
r.tbias = max(abs(rf))*J/tm;
% 加速度计法（IV.E8 末段）：OTM-9 量级推力器 ΔV
M = 2500; dv = 15.9e-3;                    % R：航天器质量
tz = M*dv/(4*mean(Ft(1:4)))*ones(4,1).*(1 + 0.002*[1 -1 1 -1]');
dva = sum(Ft(1:4).*tz)/M + 0.05e-3*rnd_n(1, 99);
r.Facc = M*dva/sum(tz);
r.eacc = abs(r.Facc - mean(Ft(1:4)))/mean(Ft(1:4));
r.mis = 1 - cos(1*pi/180);


function i = zsel(cx, cy)
% X、Y 同时需要力矩时选单台 Z 向推力器：Z1(-X,+Y) Z2(-X,-Y) Z3(+X,-Y) Z4(+X,+Y)。
if cx < 0 && cy > 0
    i = 1;
elseif cx < 0 && cy < 0
    i = 2;
elseif cx > 0 && cy < 0
    i = 3;
else
    i = 4;
end
