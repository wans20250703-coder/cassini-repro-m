function fig_sav(f, fn)
% FIG_SAV 以 200 dpi 保存 PNG 并关闭图窗。
print(f, '-dpng', '-r200', fn);
close(f);
