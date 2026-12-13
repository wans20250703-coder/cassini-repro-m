function r = s8_drg()
% S8_DRG 反作用轮轴承阻力矩在轨辨识（论文 IV.E3，式 18~19，图 23~26）。
% 滑行（run-down）试验：电机力矩为零，J dω/dt = -c ω - T_Dahl sgn(ω)（式 18），解为式 (19)。
% 真值取论文地面试验值：c = [11.7 10.8 10.0 9.5]e-5 N.m.s/rad，T_Dahl = [3.4 6.7 3.0 4.8]e-4 N.m；
% 在轨按 [+Ω0 +Ω0 -Ω0 -Ω0]（Ω0=900 rpm）及反向各做一次，转速计 1 s 采样、0.05 rpm 噪声；
% 用 Nelder-Mead 单纯形法拟合 (c, T_Dahl)（论文方法）。
% 另给出图 23、24 数字化的粘性系数趋势和图 25/26 摩擦尖峰持续时间统计（尖峰为 [R] 合成）。
J = 0.16;
cv = [11.7 10.8 10.0 9.5]*1e-5;
td = [3.4 6.7 3.0 4.8]*1e-4;
O0 = 900*2*pi/60;
sg = [1 1 -1 -1];
t = (0:1:1800)';
op = optimset('TolX', 1e-10, 'TolFun', 1e-12, 'MaxIter', 4000, 'MaxFunEvals', 8000, 'Display', 'off');
r.ce = zeros(2,4); r.te = zeros(2,4);
for dr = 1:2
    for k = 1:4
        s0 = sg(k)*(3 - 2*dr);
        w = dcy(t, s0*O0, cv(k), td(k), J) + 0.05*2*pi/60*rnd_n(numel(t), 100*dr + k);
        fh = @(x) sum((dcy(t, w(1), exp(x(1)), exp(x(2)), J) - w).^2);
        x = fminsearch(fh, [log(1e-4); log(5e-4)], op);
        r.ce(dr,k) = exp(x(1)); r.te(dr,k) = exp(x(2));
        if dr == 1 && k == 2
            r.t2 = t; r.w2 = w;
        end
    end
end
r.cv = cv; r.td = td;
r.ec = max(max(abs(r.ce - repmat(cv, 2, 1))./repmat(cv, 2, 1)));
r.et = max(max(abs(r.te - repmat(td, 2, 1))./repmat(td, 2, 1)));
r.tau = J./cv;
% 图 23、24：粘性系数随时间（数字化，单位 1e-4 N.m.s/rad）
r.d2 = [150 270 360 545 555 740 760 765 825 905 930 1025 1110 1120 1175 1235 1345 1450];
r.v2 = [0.83 0.86 0.66 0.86 0.85 0.88 0.88 0.93 0.82 1.06 1.25 1.00 0.93 1.07 1.09 1.00 1.16 1.17];
r.d3 = [140 270 375 555 565 745 755 765 825 915 930 1025 1110 1120 1180 1235 1345 1450];
r.v3 = [0.97 1.16 0.91 0.83 0.92 1.28 1.05 1.12 1.05 1.16 1.12 1.08 1.13 1.35 1.40 1.36 1.11 1.16];
c2 = [ones(18,1), r.d2']\r.v2'; c3 = [ones(18,1), r.d3']\r.v3';
r.s2 = c2(2); r.s3 = c3(2);
% 图 25：270 rpm 下摩擦力矩遥测（1e-5 N.m/DN），名义 2.8~3.1e-3 N.m，叠加尖峰
ts = (0:1:8*3600)';
base = -(285 + 10*sin(2*pi*ts/9000));
sp = [1100 -140 300; 4100 -50 200; 7700 -95 400; 11500 -70 250; 14500 -25 150; 23400 -60 350];
fr = base;
for k = 1:size(sp,1)
    m = ts >= sp(k,1) & ts < sp(k,1) + sp(k,3);
    fr(m) = fr(m) + sp(k,2)*exp(-(ts(m) - sp(k,1))/(sp(k,3)/4));
end
fr = fr + 2*rnd_n(numel(ts), 2525);
% 检测前做 21 s 滑动平均，阈值 -15 DN；否则尖峰指数尾部叠加 2 DN 噪声会反复穿越阈值
dv = conv(fr - base, ones(21,1)/21, 'same');
on = dv < -15;
st = find(on(2:end) & ~on(1:end-1)) + 1;
en = find(~on(2:end) & on(1:end-1)) + 1;
n = min(numel(st), numel(en));
r.nsp = n; r.dur = (ts(en(1:n)) - ts(st(1:n)))/3600;
r.amp = max(abs(fr - base))*1e-5;
r.ts = ts; r.fr = fr;
r.nom = [min(-base) max(-base)]*1e-5;


function w = dcy(t, w0, c, T, J)
% 式 (19)：转速过零后停止。
s = sign(w0);
w = -T/c*s + (w0 + T/c*s)*exp(-t*c/J);
w(s*w < 0) = 0;
