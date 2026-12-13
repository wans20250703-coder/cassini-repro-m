function H = str_mode(f, fn, zt)
% STR_MODE 二阶结构/晃动模态传递函数 wn^2/(s^2+2*zeta*wn*s+wn^2)。
w = 2*pi*f;
wn = 2*pi*fn;
s = 1i*w;
H = wn^2./(s.^2 + 2*zt*wn*s + wn^2);
