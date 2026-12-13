function m = lp_mrg(d, bw)
% LP_MRG 数值求重建回路的穿越频率、相位裕度和增益裕度。
f = logspace(log10(bw) - 3, log10(bw) + 2, 5001)';
L = lp_eval(d, f);
mg = 20*log10(abs(L));
ph = unwrap(angle(L))*180/pi;
ic = find(mg(1:end-1) > 0 & mg(2:end) <= 0, 1);
if isempty(ic)
    m.bw = NaN; m.pm = NaN; m.gm = NaN; return;
end
r = mg(ic)/(mg(ic) - mg(ic+1));
lf = log10(f(ic)) + r*(log10(f(ic+1)) - log10(f(ic)));
m.bw = 10^lf;
% 含制导积分时低频相位约 -270 deg，angle 折叠后 unwrap 会整体偏移 360 deg；
% 平移 360 deg 的整数倍，使穿越频率处相位落在 (-360, 0] deg。
ph = ph - 360*ceil(ph(ic)/360);
m.pm = 180 + (ph(ic) + r*(ph(ic+1) - ph(ic)));
k = find(ph(ic:end-1) > -180 & ph(ic+1:end) <= -180, 1);
if isempty(k)
    m.gm = Inf; m.f180 = NaN;
else
    j = ic + k - 1;
    r = (ph(j) + 180)/(ph(j) - ph(j+1));
    m.gm = -(mg(j) + r*(mg(j+1) - mg(j)));
    m.f180 = 10^(log10(f(j)) + r*(log10(f(j+1)) - log10(f(j))));
end
