function N = df_bl(r)
% DF_BL 间隙（backlash）非线性的描述函数，r = A/b（A 输入幅值，b 单侧间隙），r > 1。
% 参考 Atherton《Nonlinear Control Engineering》（论文文献 30）。
r = max(r, 1 + 1e-12);
q = 1 - 2./r;
Re = (pi/2 + asin(q) + 2*q.*sqrt((1./r).*(1 - 1./r)))/pi;
Im = -(4./(pi*r)).*(1 - 1./r);
N = Re + 1i*Im;
