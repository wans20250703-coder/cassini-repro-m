function x = rk4s(fh, t, x, dt)
% RK4S 通用定步长四阶龙格-库塔一步：fh(t,x) 返回导数列向量。
k1 = fh(t, x);
k2 = fh(t + 0.5*dt, x + 0.5*dt*k1);
k3 = fh(t + 0.5*dt, x + 0.5*dt*k2);
k4 = fh(t + dt, x + dt*k3);
x = x + dt*(k1 + 2*k2 + 2*k3 + k4)/6;
