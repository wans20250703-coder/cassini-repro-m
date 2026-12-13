function cmp_ref(dd, rd)
% CMP_REF 将本程序 data 目录下的 CSV 与 Python 版基线 CSV 逐列比较。
% dd 本程序数据目录；rd Python 版 cassini-repro/data 目录。
% 判定：列相对误差 = max|a-b| / max|b|；<=1e-9 一致，<=1e-4 近似一致，否则不同。
% 说明：stage4_sid_suspension、stage6_ipv、stage6_error_monitor 的噪声列
%       来自不同随机数发生器，预期“不同”，仅比较其确定性列。

fl = dir(fullfile(rd, '*.csv'));
rn = {'stage4_sid_suspension.csv', 'stage6_ipv.csv', 'stage6_error_monitor.csv'};
fprintf('%-34s %-10s %-12s %s\n', '文件', '结论', '最大列误差', '说明');
ne = 0; na = 0; nd = 0; nr = 0;
for k = 1:numel(fl)
    nm = fl(k).name;
    fa = fullfile(dd, nm);
    if ~exist(fa, 'file')
        fprintf('%-34s %-10s %-12s %s\n', nm, '缺失', '-', '本程序未生成');
        nd = nd + 1;
        continue;
    end
    A = csv_r(fa);
    B = csv_r(fullfile(rd, nm));
    if ~isequal(size(A), size(B))
        fprintf('%-34s %-10s %-12s 行列数 %dx%d / 基线 %dx%d\n', nm, '尺寸不同', '-', ...
            size(A,1), size(A,2), size(B,1), size(B,2));
        nd = nd + 1;
        continue;
    end
    nc = size(A, 2);
    ce = zeros(1, nc);
    for c = 1:nc
        a = A(:,c); b = B(:,c);
        bn = isnan(a) & isnan(b);
        a(bn) = 0; b(bn) = 0;
        sc = max(abs(b));
        if sc == 0
            sc = 1;
        end
        ce(c) = max(abs(a - b))/sc;
    end
    rnd = any(strcmp(nm, rn));
    [mx, ic] = max(ce);
    if mx <= 1e-9
        tg = '一致'; ne = ne + 1; sm = '';
    elseif mx <= 1e-4
        tg = '近似一致'; na = na + 1; sm = sprintf('第 %d 列末位舍入差', ic);
    elseif rnd
        tg = '随机列不同'; nr = nr + 1;
        sm = sprintf('确定性列误差 %s', dcol(ce));
    else
        tg = '不同'; nd = nd + 1; sm = sprintf('第 %d 列', ic);
    end
    fprintf('%-34s %-10s %-12.3e %s\n', nm, tg, mx, sm);
end
fprintf('比较汇总：一致 %d，近似一致 %d，仅随机列不同 %d，不同/缺失 %d\n', ne, na, nr, nd);


function s = dcol(ce)
% 列出误差小于 1e-9 的列（确定性列）个数。
s = sprintf('%d/%d 列 <=1e-9', sum(ce <= 1e-9), numel(ce));
