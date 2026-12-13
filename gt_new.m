function g = gt_new(stg)
% GT_NEW 新建门禁记录表。stg 为阶段名，例如 'STAGE3'。
g.stg = stg;
g.id = {};
g.ds = {};
g.v  = [];
g.lo = [];
g.hi = [];
g.ok = false(0, 1);
