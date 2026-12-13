function o = lp_rsp(bw)
% LP_RSP 理想积分型开环 L = wc/s 的频率响应（Stage 2 低阶基线）。
% 说明：该基线只能核对穿越频率；相位裕度恒为 90 度、增益裕度为无穷大，
%       并不复现论文给出的 GM/PM（见 stg7 差异清单）。
f = logspace(log10(bw) - 2, log10(bw) + 2, 2001)';
w = 2*pi*f;
wc = 2*pi*bw;
L = wc./(1i*w);
mg = abs(L);
ph = angle(L)*180/pi;
[~, ix] = min(abs(20*log10(mg)));
o.f = f;
o.L = L;
o.mag_db = 20*log10(mg);
o.ph_deg = ph;
o.bw = f(ix);
o.pm = 180 + ph(ix);
o.gm = Inf;
