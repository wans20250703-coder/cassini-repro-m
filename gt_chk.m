function g = gt_chk(g, id, ds, v, lo, hi)
% GT_CHK 记录并打印一条门禁：通过条件为 v 有限且 lo <= v <= hi。
% 只有上限时 lo 取 -Inf；只有下限时 hi 取 Inf；等值判定时 lo = hi。
v = double(v);
ok = isfinite(v) && v >= lo && v <= hi;
n = numel(g.id) + 1;
g.id{n} = id;
g.ds{n} = ds;
g.v(n)  = v;
g.lo(n) = lo;
g.hi(n) = hi;
g.ok(n) = ok;
if ok
    tg = 'PASS';
else
    tg = 'FAIL';
end
fprintf('[%s] %-8s %-34s 值=% .6e  范围=[% .4e, % .4e]\n', tg, id, ds, v, lo, hi);
