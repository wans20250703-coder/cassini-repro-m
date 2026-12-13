function csv_w(fn, hdr, M)
% CSV_W 写 CSV：首行表头（元胞数组，可为空），数值统一 %.12e，与 Python 版格式一致。
fid = fopen(fn, 'w');
if fid < 0
    error('cas:csv', '无法写入文件：%s', fn);
end
if ~isempty(hdr)
    fprintf(fid, '%s\n', strjoin(hdr, ','));
end
nc = size(M, 2);
fmt = [repmat('%.12e,', 1, nc-1) '%.12e\n'];
fprintf(fid, fmt, M.');
fclose(fid);
