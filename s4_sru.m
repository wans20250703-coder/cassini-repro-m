function r = s4_sru()
% S4_SRU 星敏感器在轨标定（论文 IV.E4，图 27）。
% CCD 1024x1024，像元 12 um、255.6 urad/像元；焦距随视场半径由中心 45.7 mm 变至边缘 43.6 mm。
% 一次 7SID_SPOT_LIST 取 25 颗最亮星；地面按标称参数预测星位并画箭头残差图。
% 真实焦距相对 FSW 标称值偏差 df（[R]，<9 um），叠加 0.1 像元质心噪声；
% 由径向残差最小二乘估计 df，修正后残差应在 1 个像元（255.6 urad）以内、多数 <100 urad。
pix = 12e-6; ifv = 255.6e-6; n = 25;
z = rnd_n(4*n, 2581);
u = (z(1:n) - min(z(1:n)))/(max(z(1:n)) - min(z(1:n)));
v = (z(n+1:2*n) - min(z(n+1:2*n)))/(max(z(n+1:2*n)) - min(z(n+1:2*n)));
rp = 480*sqrt(0.05 + 0.95*u);
az = 2*pi*v;
x0 = 512 + rp.*cos(az); y0 = 512 + rp.*sin(az);
fn = @(rr) 45.7e-3 - 2.1e-3*(rr/512).^2;
df = 5e-6;
ang = atan(rp*pix./fn(rp));
rt = zeros(n,1);
for k = 1:n
    rr = rp(k);
    for it = 1:20
        rr = (fn(rr) + df)*tan(ang(k))/pix;
    end
    rt(k) = rr;
end
xm = 512 + rt.*cos(az) + 0.1*z(2*n+1:3*n);
ym = 512 + rt.*sin(az) + 0.1*z(3*n+1:4*n);
ex = (xm - x0)*ifv; ey = (ym - y0)*ifv;
er = sqrt(ex.^2 + ey.^2);
ra = ((xm - 512).*cos(az) + (ym - 512).*sin(az) - rp)*pix;
% 焦距随半径变化，线性近似 ra = rp*df/f 有偏；按同一正向模型做高斯-牛顿迭代估计 df。
rm = (xm - 512).*cos(az) + (ym - 512).*sin(az);
dfe = (rp*pix./fn(rp))\ra;
for gn = 1:8
    rc = fwd(rp, ang, fn, dfe, pix);
% 估计的理论 1 sigma：0.1 像元质心噪声 / sqrt(sum J^2)
r.sig = 0.1/sqrt(sum(J.^2));
    J = (fwd(rp, ang, fn, dfe + 1e-8, pix) - rc)/1e-8;
    dfe = dfe + J\(rm - rc);
end
rc = fwd(rp, ang, fn, dfe, pix);
% 估计的理论 1 sigma：0.1 像元质心噪声 / sqrt(sum J^2)
r.sig = 0.1/sqrt(sum(J.^2));
ex2 = (xm - (512 + rc.*cos(az)))*ifv; ey2 = (ym - (512 + rc.*sin(az)))*ifv;
er2 = sqrt(ex2.^2 + ey2.^2);
r.x0 = x0; r.y0 = y0; r.ex = ex; r.ey = ey; r.er = er; r.er2 = er2;
r.df = df; r.dfe = dfe; r.ifv = ifv;
r.fov = 1024*ifv*180/pi;


function rc = fwd(rp, ang, fn, df, pix)
% 焦距偏差 df 下各星的成像半径（像元），不动点迭代。
rc = zeros(numel(rp),1);
for k = 1:numel(rp)
    rr = rp(k);
    for it = 1:20
        rr = (fn(rr) + df)*tan(ang(k))/pix;
    end
    rc(k) = rr;
end
