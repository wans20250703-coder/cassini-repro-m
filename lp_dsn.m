function d = lp_dsn(typ, bw, gm, pm)
% LP_DSN 按论文给出的带宽 bw[Hz]、增益裕度 gm[dB]、相位裕度 pm[deg] 重建补偿器。
% 论文只给指标不给补偿器参数，这里在 lp_eval 的结构内用 Nelder-Mead
% 求超前零点 wz、超前极点 wp 和等效纯延迟 tau，K 由 |L(j*2*pi*bw)|=1 确定。
% 说明：TVC 回路含论文规定的 0.3 Hz/ζ0.5 滚降和 0.036 s EGA 滞后，超前极点/零点比限制在 200 以内。
% 在该结构内 PM 与 GM 同增同减（超前零点下移时两者同时增大，proto/tvcf.py 网格扫描：
% PM 30 deg 时 GM 最多约 6.5 dB，GM 9 dB 时 PM 约 36~39 deg），30 deg/9 dB 不能同时精确达到。
% 因此把论文数值视为设计下限：GM 精确取 9 dB，PM 在 >=30 deg 的前提下尽量接近 30 deg，实际值写入报告。
x0 = [log(2*pi*bw/3); log(10); log(0.05)];
fh = @(x) cst(x, typ, bw, gm, pm);
op = optimset('TolX', 1e-10, 'TolFun', 1e-12, 'MaxIter', 6000, 'MaxFunEvals', 12000, 'Display', 'off');
c0 = Inf;
st = [x0, [log(2*pi*bw*2); log(30); log(1e-3)], [log(2*pi*bw/10); log(3); log(0.02)], [log(2*pi*0.19); 6; log(1e-3)]];
for j = 1:size(st, 2)
    xj = fminsearch(fh, st(:,j), op);
    xj = fminsearch(fh, xj, op);
    cj = fh(xj);
    if cj < c0
        c0 = cj; x = xj;
    end
end
d = mk(x, typ, bw);
m = lp_mrg(d, bw);
d.bw = m.bw; d.gm = m.gm; d.pm = m.pm;


function d = mk(x, typ, bw)
d.typ = typ;
d.wz = exp(x(1));
if strcmp(typ, 'tvc')
    d.wp = d.wz*(1 + 199/(1 + exp(-x(2))));
else
    d.wp = d.wz*(1 + exp(x(2)));
end
d.tau = exp(x(3));
d.K = 1;
d.K = 1/abs(lp_eval(d, bw));


function c = cst(x, typ, bw, gm, pm)
d = mk(x, typ, bw);
m = lp_mrg(d, bw);
if ~isfinite(m.gm) || ~isfinite(m.pm)
    c = 1e6 + abs(x(3));
    return;
end
if strcmp(typ, 'tvc')
    c = ((m.gm - gm)/0.05)^2 + ((m.pm - pm)/3)^2 + 1e3*max(pm - m.pm, 0)^2;
else
    c = ((m.pm - pm)/0.1)^2 + ((m.gm - gm)/0.02)^2 + 1e-4*(x(2) - log(9))^2;
end
