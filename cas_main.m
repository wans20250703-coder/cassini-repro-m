function ok = cas_main(rd)
% CAS_MAIN 卡西尼 AACS 文献复现（AIAA 2005-6269）MATLAB 版总入口。
% 用法：
%   cas_main                    运行 Stage 1~7，生成 data/、figures/、reports/
%   cas_main('D:\cassini-repro\data')   另外与 Python 版基线 CSV 逐列比较
% 适用：MATLAB R2015a 及以上（不需要任何工具箱），GNU Octave 6 及以上。
% 输出：ok 为逻辑值，全部门禁通过时为 true。

rt = fileparts(mfilename('fullpath'));
addpath(rt);
dd = fullfile(rt, 'data');
fd = fullfile(rt, 'figures');
rp = fullfile(rt, 'reports');
mk(dd); mk(fd); mk(rp);
fl = fullfile(rp, 'latest.txt');
if exist(fl, 'file')
    delete(fl);
end
diary(fl);
diary on;
t0 = clock;
oc = exist('OCTAVE_VERSION', 'builtin') ~= 0;
ln = repmat('=', 1, 78);
fprintf('%s\n卡西尼 AACS 文献复现 MATLAB 版（AIAA 2005-6269）\n%s\n', ln, ln);
if oc
    fprintf('运行环境：GNU Octave %s\n', OCTAVE_VERSION);
else
    fprintf('运行环境：MATLAB %s\n', version);
end
fprintf('开始时间：%s\n', datestr(t0, 'yyyy-mm-dd HH:MM:SS'));
fprintf('数据目录：%s\n图形目录：%s\n', dd, fd);

fs = {@stg1, @stg2, @stg3, @stg4, @stg5, @stg6};
nm = {'Stage 1 物理不变量', 'Stage 2 SOI/回路/模态', 'Stage 3 非线性控制场景', ...
      'Stage 4 估计器/Titan/HGA', 'Stage 5 力矩/消耗/辐射/温度', 'Stage 6 故障保护与约束监视'};
G = cell(1, 7);
for k = 1:6
    fprintf('\n%s\n%s\n%s\n', ln, nm{k}, ln);
    tk = clock;
    try
        G{k} = fs{k}(dd, fd);
    catch e
        fprintf('[FAIL] 阶段异常：%s\n', e.message);
        for j = 1:min(5, numel(e.stack))
            fprintf('       位置：%s 第 %d 行\n', e.stack(j).name, e.stack(j).line);
        end
        G{k} = gt_chk(gt_new(sprintf('STAGE%d', k)), sprintf('S%d-EXC', k), '阶段运行异常', NaN, 0, 0);
    end
    fprintf('耗时 %.1f s\n', etime(clock, tk));
end
fprintf('\n%s\nStage 7 文献公式与表格复算核对\n%s\n', ln, ln);
dl = {};
try
    [G{7}, dl] = stg7();
catch e
    fprintf('[FAIL] 阶段异常：%s\n', e.message);
    G{7} = gt_chk(gt_new('STAGE7'), 'S7-EXC', '阶段运行异常', NaN, 0, 0);
end

fprintf('\n%s\n文件检查\n%s\n', ln, ln);
gf = gt_new('FILES');
ef = {'stage1_invariants', 'stage2_soi', 'stage2_rwac_bode', 'stage2_bob_bode', 'stage2_tvc_bode', ...
      'stage2_rcsdv_bode', 'stage2_modes', 'stage3_bob', 'stage3_rwac', 'stage3_tvc', ...
      'stage3_tvc_actuator_step', 'stage3_probe_release', 'stage4_estimator', 'stage4_sid_suspension', ...
      'stage4_titan_density', 'stage4_hga_calibration', 'stage5_gwe_torque', 'stage5_radiation_torque', ...
      'stage5_consumables', 'stage5_radiation_set', 'stage5_thermal', 'stage6_ipv', 'stage6_cmt_dynamic', ...
      'stage6_cmt_smoothness', 'stage6_cmt_geometric', 'stage6_error_monitor'};
ep = {'stage1_invariants', 'stage2_soi', 'stage2_loop_baselines', 'stage2_modes', 'stage3_bob', ...
      'stage3_rwac', 'stage3_tvc', 'stage3_probe_release', 'stage4_estimator', 'stage4_sid_suspension', ...
      'stage4_titan_density', 'stage4_hga_calibration', 'stage5_gwe_torque', 'stage5_radiation_torque', ...
      'stage5_consumables', 'stage5_radiation_set', 'stage5_thermal', 'stage6_ipv', 'stage6_cmt_dynamic', ...
      'stage6_cmt_smoothness', 'stage6_cmt_geometric', 'stage6_error_monitor'};
for k = 1:numel(ef)
    gf = gt_chk(gf, sprintf('F-C%02d', k), [ef{k} '.csv'], fsz(fullfile(dd, [ef{k} '.csv'])), 100, Inf);
end
for k = 1:numel(ep)
    gf = gt_chk(gf, sprintf('F-P%02d', k), [ep{k} '.png'], fsz(fullfile(fd, [ep{k} '.png'])), 1000, Inf);
end

fprintf('\n%s\n与论文的差异清单（不计入门禁）\n%s\n', ln, ln);
for k = 1:numel(dl)
    fprintf('%2d. %s\n', k, dl{k});
end

fprintf('\n%s\n输出图与论文图的对应关系\n%s\n', ln, ln);
mp = {
 'stage3_bob.png',             '图 11（Probe 中继 ±2 mrad 死区极限环）、表 5', '模型复现'
 'stage3_rwac.png',            'IV.A1 RWAC ±40 urad、III.C 机动', '模型复现'
 'stage3_tvc.png',             'III.D TVC、IV.C3 晃动 0.05~0.14 Hz、磁强计杆 0.7 Hz', '部分复现（无图14极限环）'
 'stage3_probe_release.png',   '图 13（探测器释放角速度）、IV.B4', '模型复现'
 'stage4_estimator.png',       '图 19（自旋 Z 轴不确定度 30->5 urad）、IV.D1', '包络复现'
 'stage4_sid_suspension.png',  '图 20/21（SID 暂停）、式 16', '工况不同，标量见 S7-D'
 'stage4_titan_density.png',   '图 36（Titan 密度）、式 34', '替代剖面，仅最近点校准'
 'stage4_hga_calibration.png', '式 20/21（HGA 方向图拟合）、表 12', '方法复现（合成数据）'
 'stage5_gwe_torque.png',      '式 37（GWE-1 非引力力矩）', '数值复现'
 'stage5_radiation_torque.png','图 37、式 38、表 17', '数值复现'
 'stage5_consumables.png',     '表 13~15', '表格数据'
 'stage5_radiation_set.png',   '图 33（地球飞越 HRG SET）', '合成复现'
 'stage5_thermal.png',         '表 16', '表格数据'
 'stage6_ipv.png',             '式 31（IPV 奇偶校验）、IV.F2', '模型复现'
 'stage6_cmt_dynamic.png',     'IV.G2 停止距离 24.6/22.9 deg', '数值复现'
 'stage6_cmt_smoothness.png',  'IV.G1 平滑性误报 5 次', '确定性示意'
 'stage6_cmt_geometric.png',   '飞行规则 (l)、图 31（POSX_SUN 83 deg）', '几何复现'
 'stage6_error_monitor.png',   '图 29（HWM）、IV.F1', '合成示意'
 '（未建模）',                  '图 1~9 示意图；图 10、14、16~18、22~28、30、32、34、35', '仅标量核对或未覆盖'
};
for k = 1:size(mp, 1)
    fprintf('%-28s %-48s %s\n', mp{k,1}, mp{k,2}, mp{k,3});
end

if nargin > 0 && ~isempty(rd)
    fprintf('\n%s\n与 Python 版基线 CSV 比较（%s）\n%s\n', ln, rd, ln);
    if exist(rd, 'dir')
        try
            cmp_ref(dd, rd);
        catch e
            fprintf('比较异常：%s\n', e.message);
        end
    else
        fprintf('未找到基线目录，跳过比较。\n');
    end
end

G{8} = gf;
fprintf('\n%s\n汇总\n%s\n', ln, ln);
np = 0; nt = 0;
gfn = fullfile(rp, 'gates.csv');
fid = fopen(gfn, 'w');
fprintf(fid, 'stage,id,description,value,low,high,pass\n');
for k = 1:numel(G)
    g = G{k};
    p = sum(g.ok); n = numel(g.ok);
    np = np + p; nt = nt + n;
    fprintf('%-8s 通过 %3d / %3d\n', g.stg, p, n);
    for j = 1:n
        fprintf(fid, '%s,%s,%s,%.12e,%.12e,%.12e,%d\n', g.stg, g.id{j}, g.ds{j}, g.v(j), g.lo(j), g.hi(j), g.ok(j));
    end
    if p < n
        for j = find(~g.ok(:)')
            fprintf('         未通过：%s %s 值=%.6e\n', g.id{j}, g.ds{j}, g.v(j));
        end
    end
end
fclose(fid);
ok = (np == nt);
fprintf('总耗时 %.1f s\n', etime(clock, t0));
if ok
    fprintf('RESULT: PASS\n');
else
    fprintf('RESULT: FAIL\n');
end
fprintf('GATES_PASSED: %d/%d\n', np, nt);
diary off;


function mk(d)
if ~exist(d, 'dir')
    mkdir(d);
end


function s = fsz(fn)
d = dir(fn);
if isempty(d)
    s = 0;
else
    s = d(1).bytes;
end
