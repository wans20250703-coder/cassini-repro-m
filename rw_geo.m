function g = rw_geo()
% RW_GEO 三个主反作用轮安装矩阵（列为轮轴在本体系的单位矢量）及包络。
p = cas_prm();
a = p.rw_ang;
az = p.rw_az;
T = zeros(3,3);
for k = 1:3
    T(:,k) = [sin(a)*cos(az(k)); sin(a)*sin(az(k)); cos(a)];
end
g.T = T;
g.ang_deg = a*180/pi;
g.h_z  = 3*p.rw_hmax*cos(a);
g.h_xy = 2*p.rw_hmax*sin(a);
g.t_z  = 3*p.rw_tmax*cos(a);
g.t_xy = 2*p.rw_tmax*sin(a);
