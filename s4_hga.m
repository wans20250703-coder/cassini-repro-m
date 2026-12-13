function r = s4_hga()
% S4_HGA HGA 电轴标定：21x21 栅格扫描 + 二次型方向图最小二乘拟合（论文式 20 的推广）。
mr = 1e-3;
gv = lsp(-2.5, 2.5, 21);
[GX, GY] = meshgrid(gv, gv);
x = reshape(GX.', [], 1)*mr;
y = reshape(GY.', [], 1)*mr;
tc = [0.42; -0.31]*mr;
dx = x - tc(1); dy = y - tc(2);
id = -84.0 - 2.8e5*dx.^2 - 2.2e5*dy.^2 - 0.24e5*dx.*dy;
rp = 0.010*sin(1700*x + 900*y) + 0.006*cos(1100*x - 1300*y);
ms = id + rp;
D = [ones(size(x)), x, y, x.^2, x.*y, y.^2];
c = D\ms;
H = [2*c(4), c(5); c(5), 2*c(6)];
fc = -(H\[c(2); c(3)]);
fs = D*c;
rs = fs - ms;
r.GX = GX; r.GY = GY; r.x = x; r.y = y; r.id = id; r.ms = ms; r.fs = fs;
r.tc = tc; r.fc = fc;
r.ce = fc - tc;
r.cen = norm(r.ce);
r.rms = sqrt(mean(rs.^2));
r.mx = max(abs(rs));
r.rk = rank(D);
r.ev = max(eig(H));
r.pk = c(1) + c(2)*fc(1) + c(3)*fc(2) + c(4)*fc(1)^2 + c(5)*fc(1)*fc(2) + c(6)*fc(2)^2;
r.sp = max(ms) - min(ms);
