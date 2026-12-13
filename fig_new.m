function f = fig_new(w, h)
% FIG_NEW 新建图窗，w、h 为英寸（与 Python 版 figsize 一致）。
% 默认不可见；设置环境变量 CAS_FIG_VISIBLE 后可见（无界面 Octave 在虚拟显示中打印需要）。
vs = 'off';
if ~isempty(getenv('CAS_FIG_VISIBLE'))
    vs = 'on';
end
f = figure('Visible', vs, 'Color', 'w', 'Units', 'pixels', ...
    'Position', [50 50 round(w*96) round(h*96)], ...
    'PaperUnits', 'inches', 'PaperPosition', [0 0 w h], ...
    'PaperPositionMode', 'manual');
