function r = s4_hgx(bt, hp, sg, sd)
% S4_HGX HGA 电轴十字扫描标定，按论文式 (20)、(21) 的梯度下降法求解（IV.E6）。
% 输入：bt 真实电轴偏移 [bX bY] (rad)，hp 半功率波束宽度 (rad)，sg AGC 噪声 (dB)，sd 种子。
% 扫描：反作用轮绕 X、Y 轴做 ±0.5 deg 十字扫描（end-to-end 约 1.5 倍 X 波段 HPBW）。
% 模型：H = -k((θX-bX)^2 + (θY-bY)^2) + P，k = 3/(HPBW/2)^2（-3 dB 处为半功率点）。
% 只使用信号高于峰值 -12 dB 的点（窄波束 Ka 波段在 ±0.5 deg 边缘已无信号）。
n = 201;
a = (-0.5:1/(n-1):0.5)'*pi/180;
tx = [a; zeros(n,1)];
ty = [zeros(n,1); a];
k0 = 3/(hp/2)^2;
P0 = -150;
H = -k0*((tx - bt(1)).^2 + (ty - bt(2)).^2) + P0 + sg*rnd_n(2*n, sd);
m = H > max(H) - 12;
tx = tx(m); ty = ty(m); H = H(m);
% 归一化参数 u = [P, bX/1e-3, bY/1e-3, k/k0]；步长 Kstep 按各参数方向的曲率取（对角缩放的最速下降）
u = [max(H); 0; 0; 0.8];
sc = [1; 1e-3; 1e-3; k0];
nm = numel(H);
J = zeros(nm, 4);
it = 0; gn = Inf;
while it < 20000 && gn > 1e-10
    it = it + 1;
    U = u.*sc;
    dx = tx - U(2); dy = ty - U(3);
    q = dx.^2 + dy.^2;
    R = H + U(4)*q - U(1);                          % 式 (21) 残差
    J(:,1) = -1; J(:,2) = -2*U(4)*dx; J(:,3) = -2*U(4)*dy; J(:,4) = q;
    gr = (J'*R).*sc/nm;                             % d(sum(R^2)/2)/du
    Hd = sum((J.*repmat(sc', nm, 1)).^2, 1)'/nm;
    st = 0.5./Hd;
    u = u - st.*gr;
    gn = norm(gr);
end
U = u.*sc;
r.b = U(2:3); r.P = U(1); r.k = U(4); r.k0 = k0; r.P0 = P0;
r.it = it; r.gn = gn; r.n = nm;
r.err = norm(r.b(:) - bt(:));
r.tx = tx; r.ty = ty; r.H = H;
