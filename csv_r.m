function [M, hdr] = csv_r(fn)
% CSV_R 读数值 CSV（可带或不带表头，支持 nan/NaN）。
fid = fopen(fn, 'r');
if fid < 0
    error('cas:csv', '无法读取文件：%s', fn);
end
ln = fgetl(fid);
nc = numel(strfind(ln, ',')) + 1;
c1 = ln(1);
hdr = {};
if any(c1 == 'abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ_')
    hdr = strsplit(ln, ',');
else
    frewind(fid);
end
C = textscan(fid, repmat('%f', 1, nc), 'Delimiter', ',', 'CollectOutput', 1);
fclose(fid);
M = C{1};
