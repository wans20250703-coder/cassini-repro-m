function r = s4_est()
% S4_EST 姿态估计器 1-sigma 不确定度包络（静止 -> 3.89 mrad/s 自旋 -> 停旋）。
% 文献锚点：静止 [12 3 3] urad，自旋 [120 30 30] urad，停旋后 Z 由 30 降至 5 urad。
ur = 1e-6;
dt = 0.05; N = 18001;
t = (0:N-1)'*dt;
sg = zeros(N,3); ns = zeros(N,1); sp = zeros(N,1); ui = zeros(N,1);
qt = [12 3 3]*ur; st = [120 30 30]*ur; pt = [20 5 5]*ur;
sg(1,:) = [45 18 18]*ur;
for i = 1:N-1
    if t(i) < 250
        tg = qt; tc = 24; ns(i) = 5; sp(i) = 0; ui(i) = 2;
    elseif t(i) < 600
        tg = st; tc = 18; ns(i) = 4; sp(i) = 3.89e-3; ui(i) = 5;
    else
        tg = pt; tc = 22; ns(i) = 5; sp(i) = 0; ui(i) = 2;
    end
    sg(i+1,:) = max(sg(i,:) + dt*((tg - sg(i,:))/tc), 0.25*ur);
end
ns(N) = ns(N-1); sp(N) = sp(N-1); ui(N) = ui(N-1);
r.t = t; r.sg = sg; r.ns = ns; r.sp = sp; r.ui = ui;
r.qs = mean(sg(t >= 180 & t <= 240, :), 1);
r.ss = mean(sg(t >= 520 & t <= 590, :), 1);
r.ps = mean(sg(t >= 820, :), 1);
r.cmin = min(sg(:).^2);
r.hrg = 0.25*ur;
r.fov = 7.5*pi/180;
