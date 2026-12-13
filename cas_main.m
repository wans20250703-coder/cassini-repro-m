function ok = cas_main(rd)
% CAS_MAIN 卡西尼 AACS 文献复现（AIAA 2005-6269）MATLAB 版总入口。
% 用法：
%   cas_main                    运行 Stage 1~8，生成 data/、figures/、reports/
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

fs = {@stg1, @stg2, @stg3, @stg4, @stg5, @stg6, @stg8};
si = [1 2 3 4 5 6 8];
nm = {'Stage 1 物理不变量', 'Stage 2 SOI/回路/模态', 'Stage 3 非线性控制场景', ...
      'Stage 4 估计器/Titan/HGA/标定', 'Stage 5 力矩/消耗/辐射/温度/推力器', 'Stage 6 故障保护与约束监视', ...
      'Stage 8 惯量/RWA-4/RBOT/大气阻力'};
G = cell(1, 9);
for k = 1:numel(fs)
    fprintf('\n%s\n%s\n%s\n', ln, nm{k}, ln);
    tk = clock;
    try
        G{k} = fs{k}(dd, fd);
    catch e
        fprintf('[FAIL] 阶段异常：%s\n', e.message);
        for j = 1:min(5, numel(e.stack))
            fprintf('       位置：%s 第 %d 行\n', e.stack(j).name, e.stack(j).line);
        end
        G{k} = gt_chk(gt_new(sprintf('STAGE%d', si(k))), sprintf('S%d-EXC', si(k)), '阶段运行异常', NaN, 0, 0);
    end
    fprintf('耗时 %.1f s\n', etime(clock, tk));
end
fprintf('\n%s\nStage 7 文献公式与表格复算核对\n%s\n', ln, ln);
dl = {};
try
    [G{8}, dl] = stg7();
catch e
    fprintf('[FAIL] 阶段异常：%s\n', e.message);
    for j = 1:min(5, numel(e.stack))
        fprintf('       位置：%s 第 %d 行\n', e.stack(j).name, e.stack(j).line);
    end
    G{8} = gt_chk(gt_new('STAGE7'), 'S7-EXC', '阶段运行异常', NaN, 0, 0);
end

fprintf('\n%s\n文件检查\n%s\n', ln, ln);
gf = gt_new('FILES');
ef = {'stage1_invariants', 'stage2_soi', 'stage2_rwac_bode', 'stage2_bob_bode', 'stage2_tvc_bode', ...
      'stage2_rcsdv_bode', 'stage2_modes', 'stage3_bob', 'stage3_rwac', 'stage3_tvc', ...
      'stage3_tvc_actuator_step', 'stage3_probe_release', 'stage4_estimator', 'stage4_sid_suspension', ...
      'stage4_titan_density', 'stage4_hga_calibration', 'stage5_gwe_torque', 'stage5_radiation_torque', ...
      'stage5_consumables', 'stage5_radiation_set', 'stage5_thermal', 'stage6_ipv', 'stage6_cmt_dynamic', ...
      'stage6_cmt_smoothness', 'stage6_cmt_geometric', 'stage6_error_monitor', ...
      'stage2_loops', 'stage3_relay', 'stage3_apwa', 'stage3_tvc_lc', 'stage3_tvc_psd', 'stage4_sid_spin', ...
      'stage4_hga_crossscan', 'stage4_iru_calibration', 'stage5_thruster_cal', 'stage5_fig37_fit', ...
      'stage6_cmt_evasive', 'stage8_inertia', 'stage8_rwa4_cal', 'stage8_rbot', 'stage8_drag'};
ep = {'stage1_invariants', 'stage2_soi', 'stage2_loop_baselines', 'stage2_modes', 'stage3_bob', ...
      'stage3_rwac', 'stage3_tvc', 'stage3_probe_release', 'stage4_estimator', 'stage4_sid_suspension', ...
      'stage4_titan_density', 'stage4_hga_calibration', 'stage5_gwe_torque', 'stage5_radiation_torque', ...
      'stage5_consumables', 'stage5_radiation_set', 'stage5_thermal', 'stage6_ipv', 'stage6_cmt_dynamic', ...
      'stage6_cmt_smoothness', 'stage6_cmt_geometric', 'stage6_error_monitor', ...
      'stage3_relay', 'stage3_tvc_lc', 'stage4_sid_spin', 'stage4_hga_crossscan', 'stage4_sru_calibration', ...
      'stage4_ssa_compare', 'stage5_fig37', 'stage6_cmt_evasive', 'stage8_rwa4_cal', 'stage8_rbot', 'stage8_drag'};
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
 'stage2_loop_baselines.png',  'III.A~D 回路 BW/GM/PM（重建补偿器）', '指标复现（TVC 见差异清单）'
 'stage3_bob.png',             '表 5、III.B Bang-Off-Bang（Python 版工况）', '模型复现'
 'stage3_relay.png',           '图 11（Probe 中继，WDS + APWA）、IV.B3', '模型复现'
 'stage3_rwac.png',            'IV.A1 RWAC ±40 urad、III.C 机动', '模型复现'
 'stage3_tvc.png',             'III.D TVC 阶跃、晃动 0.05~0.14 Hz、磁强计杆 0.7 Hz', '模型复现'
 'stage3_tvc_lc.png',          '图 14~18（SOI TVC 极限环、LVDT、功率谱）、式 15', '机理复现（[R] 参数）'
 'stage3_probe_release.png',   '图 13（探测器释放角速度）、IV.B4', '模型复现'
 'stage4_estimator.png',       '图 19（Z 轴不确定度 30->5 urad）、IV.D1', '包络复现'
 'stage4_sid_spin.png',        '图 20/21（SID 暂停 Z 自旋 35 mrad）、式 16', '模型复现'
 'stage4_sid_suspension.png',  'IV.D2（Python 版 360 s 工况）', '保留对照'
 'stage4_titan_density.png',   '图 36（Titan-5 密度）、式 32~36', '模型复现（密度取自图 36）'
 'stage4_hga_calibration.png', '式 20（HGA 方向图拟合）、表 12', '方法复现（合成数据）'
 'stage4_hga_crossscan.png',   '式 21 十字扫描梯度法、表 12', '方法复现（合成数据）'
 'stage4_sru_calibration.png', '图 27（SRU 标定）、IV.E4', '方法复现'
 'stage4_ssa_compare.png',     '图 28（SSA A/B 比对）、IV.E7', '方法复现'
 'stage5_gwe_torque.png',      '式 37（GWE-1 非引力力矩）', '数值复现'
 'stage5_radiation_torque.png','式 38、表 17', '数值复现'
 'stage5_fig37.png',           '图 37（X 轴力矩随 1/AU^2）、式 38', '拟合复现'
 'stage5_consumables.png',     '表 13~15', '表格数据'
 'stage5_radiation_set.png',   '图 33（地球飞越 HRG SET）', '合成复现'
 'stage5_thermal.png',         '表 16', '表格数据'
 'stage6_ipv.png',             '式 31（IPV 奇偶校验）、IV.F2', '模型复现'
 'stage6_cmt_dynamic.png',     'IV.G2 停止距离 24.6/22.9 deg', '数值复现'
 'stage6_cmt_smoothness.png',  'IV.G1 平滑性误报 5 次', '确定性示意'
 'stage6_cmt_geometric.png',   '飞行规则 (l)、POSX_SUN 83 deg', '几何复现'
 'stage6_cmt_evasive.png',     '图 30~32（CMT 规避机动）、IV.G2', '模型复现'
 'stage6_error_monitor.png',   '图 29（HWM）、IV.F1', '合成示意'
 'stage8_rwa4_cal.png',        '图 10（RWA-4 指向标定）、式 9~12', '方法复现'
 'stage8_rbot.png',            '式 13（RBOT 偏置优化）、IV.A5', '方法复现'
 'stage8_drag.png',            '图 23~26（轴承阻力矩）、式 18~19', '模型复现'
 '（仅 CSV）',                  '式 2~8 惯量估计、式 17/表 10/图 22 IRU 标定、式 22~28 推力器标定、图 35 映射', '数值复现'
 '（未建模）',                  '图 1~9 示意图；图 34、式 39~40', '论文未给参数'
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

G{9} = gf;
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
