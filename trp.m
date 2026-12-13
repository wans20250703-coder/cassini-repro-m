function [w, a, T] = trp(th, wm, am, t)
% TRP 静止到静止机动的速率剖面（论文 IV.B1）：
% th < wm^2/am 为三角形，用时 2*sqrt(th/am)；否则为梯形，用时 th/wm + wm/am。
% 输入：转角 th、滑行角速度 wm、角加速度 am、时刻 t（自机动开始）。输出：角速度、角加速度、总时长。
if th < wm^2/am
    T = 2*sqrt(th/am); tc = T/2; wp = am*tc; tr = tc;
else
    T = th/wm + wm/am; tr = wm/am; wp = wm;
end
if t <= 0 || t >= T
    w = 0; a = 0;
elseif t < tr
    w = am*t; a = am;
elseif t <= T - tr
    w = wp; a = 0;
else
    w = am*(T - t); a = -am;
end
