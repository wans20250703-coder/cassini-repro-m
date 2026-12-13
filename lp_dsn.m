function d = lp_dsn(typ, bw, gm, pm, flc)
% LP_DSN 按论文给出的带宽 bw[Hz]、增益裕度 gm[dB]、相位裕度 pm[deg] 重建补偿器。
% 论文只给指标不给补偿器参数，这里在 lp_eval 的结构内用 Nelder-Mead
% 求超前零点 wz、滞后极点 wp 和等效纯延迟 tau，K 由 |L(j*2*pi*bw)|=1 确定。
% 对 TVC 另给第 5 个参数 flc：同时要求式 (15) 间隙描述函数交点频率等于 flc（论文 0.033 Hz）。
if nargin < 5
    flc = [];
end
x0 = [log(2*pi*bw/3); log(10); log(0.05)];
if ~isempty(flc)
    x0 = [log(2*pi*flc/2); log(30); log(0.05)];
end
fh = @(x) cst(x, typ, bw, gm, pm, flc);
op = optimset('TolX', 1e-10, 'TolFun', 1e-12, 'MaxIter', 6000, 'MaxFunEvals', 12000, 'Display', 'off');
x = fminsearch(fh, x0, op);
x = fminsearch(fh, x, op);
d = mk(x, typ, bw);
m = lp_mrg(d, bw);
d.bw = m.bw; d.gm = m.gm; d.pm = m.pm;
d.flc = NaN; d.rlc = NaN;
if ~isempty(flc)
    [d.flc, d.rlc] = df_x(d, 0.003, bw);
end


function d = mk(x, typ, bw)
d.typ = typ;
d.wz = exp(x(1));
d.wp = d.wz*(1 + exp(x(2)));
d.tau = exp(x(3));
d.K = 1;
d.K = 1/abs(lp_eval(d, bw));


function c = cst(x, typ, bw, gm, pm, flc)
d = mk(x, typ, bw);
m = lp_mrg(d, bw);
if ~isfinite(m.gm) || ~isfinite(m.pm)
    c = 1e6 + abs(x(3));
    return;
end
c = ((m.pm - pm)/0.1)^2 + ((m.gm - gm)/0.02)^2 + 1e-4*(x(2) - log(9))^2;
if ~isempty(flc)
    fx = df_x(d, 0.003, bw);
    if ~isfinite(fx)
        c = c + 1e4;
    else
        c = c + ((fx - flc)/2e-4)^2;
    end
end
