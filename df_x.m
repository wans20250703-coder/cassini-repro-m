function [fx, rx] = df_x(d, fl, fh)
% DF_X 求式 (15) G(jw)C(jw) = -1/N(A) 的交点（间隙描述函数），频率在 [fl, fh] 内。
% 输出：fx 交点频率 [Hz]，rx = A/b。无交点时返回 NaN。
f = logspace(log10(fl), log10(fh), 3000)';
L = lp_eval(d, f);
rg = logspace(log10(1.0002), 4, 6000)';
Nc = -1./df_bl(rg);
mN = abs(Nc); aN = unwrap(angle(Nc));
mL = abs(L);  aL = unwrap(angle(L));
aL = aL - 2*pi*round((aL(end) - aN(1))/(2*pi));
ok = mL >= min(mN) & mL <= max(mN);
ph = nan(size(f)); rr = nan(size(f));
lm = log(mN(end:-1:1)); la = aN(end:-1:1); lr = rg(end:-1:1);
ph(ok) = aL(ok) - interp1(lm, la, log(mL(ok)));
rr(ok) = interp1(lm, lr, log(mL(ok)));
k = find(ph(1:end-1).*ph(2:end) <= 0 & isfinite(ph(1:end-1)) & isfinite(ph(2:end)), 1);
if isempty(k)
    fx = NaN; rx = NaN; return;
end
c = ph(k)/(ph(k) - ph(k+1));
fx = 10^(log10(f(k)) + c*(log10(f(k+1)) - log10(f(k))));
rx = rr(k) + c*(rr(k+1) - rr(k));
