function [fx, rx] = df_x(Lf, fl, fh)
% DF_X 求式 (15) G(jw)C(jw) = -1/N(A) 的交点（间隙描述函数），频率在 [fl, fh] 内。
% Lf 为函数句柄 Lf(f) 返回开环频响列向量。输出：全部交点频率 fx [Hz] 及 rx = A/b。
f = logspace(log10(fl), log10(fh), 4000)';
L = Lf(f);
rg = logspace(log10(1.0002), 4, 6000)';
Nc = -1./df_bl(rg);
mN = abs(Nc);
mL = abs(L);
ok = mL >= min(mN) & mL <= max(mN);
lm = log(mN(end:-1:1)); lr = rg(end:-1:1);
rr = nan(size(f)); dp = nan(size(f));
rr(ok) = interp1(lm, lr, log(mL(ok)));
Nn = -1./df_bl(rr(ok));
dp(ok) = angle(L(ok)./Nn);
k = find(dp(1:end-1).*dp(2:end) <= 0 & abs(dp(1:end-1)) < 1 & isfinite(dp(1:end-1)) & isfinite(dp(2:end)));
fx = zeros(numel(k), 1); rx = fx;
for j = 1:numel(k)
    i = k(j);
    c = dp(i)/(dp(i) - dp(i+1));
    fx(j) = 10^(log10(f(i)) + c*(log10(f(i+1)) - log10(f(i))));
    rx(j) = rr(i) + c*(rr(i+1) - rr(i));
end
if isempty(fx)
    fx = NaN; rx = NaN;
end
