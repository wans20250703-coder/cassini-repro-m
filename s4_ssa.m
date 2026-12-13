function r = s4_ssa()
% S4_SSA 两台太阳敏感器在轨比对（论文 IV.E7，图 28）。
% 2005-047T18:17 ~ 048T08:15 环面穿越前后，太阳在 SSA 视场 ±32 deg 内的轨迹（按图 28 取三段 [R]），
% SSA-A、SSA-B 各自含：机械失准（约 1 deg 量级，[R]）、0.5 deg 分辨率量化、0.3 deg 位跃迁误差、
% 0.15 deg 随机噪声（论文给定）；IVP 太阳矢量为真值。
% 坐标：[U1;U2] = [-1/√2 -1/√2; -1/√2 1/√2][X;Y]（论文给定）。
seg = [-31 28.5 -9 30.5; -30 12 -6 27; 4 -3 34 34];
np = [25 40 45];
U = zeros(0,2);
for k = 1:3
    s = (0:np(k)-1)'/(np(k)-1);
    U = [U; [seg(k,1) + s*(seg(k,3) - seg(k,1)), seg(k,2) + s*(seg(k,4) - seg(k,2))]];
end
n = size(U,1);
z = rnd_n(6*n, 9090);
ma = [0.35 -0.30]; mb = [-0.35 0.30];
qa = @(x) 0.5*round(x/0.5);
bt = @(x, zz) 0.3*(abs(x - 0.5*round(x/0.5)) > 0.2).*sign(zz);
A = qa(U + repmat(ma, n, 1) + 0.15*reshape(z(1:2*n), n, 2)) + bt(U, reshape(z(2*n+1:4*n), n, 2));
Bm = qa(U + repmat(mb, n, 1) + 0.15*reshape(z(4*n+1:6*n), n, 2));
in = all(abs(U) <= 32, 2) & all(abs(A) <= 32, 2) & all(abs(Bm) <= 32, 2);
r.U = U(in,:); r.A = A(in,:); r.B = Bm(in,:);
r.dab = max(abs(r.A - r.B), [], 1);
r.dai = max(abs(r.A - r.U), [], 1);
r.dbi = max(abs(r.B - r.U), [], 1);
T = [-1 -1; -1 1]/sqrt(2);
r.Tdet = det(T); r.Torth = max(max(abs(T*T' - eye(2))));
