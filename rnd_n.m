function [z, s] = rnd_n(n, s)
% RND_N 可移植正态随机数（Park-Miller 最小标准发生器 + Box-Muller）。
% 只用整数精确的双精度运算，MATLAB R2015a 与 GNU Octave 输出逐位一致。
% 输入：n 个数，s 为种子（1~2147483646）。输出：z 为 n x 1，s 为新种子。
% 说明：Python 版使用 numpy PCG64，MATLAB 无法复现其序列；
%       本发生器统计特性相同，门禁对噪声实现不敏感。
m = 2147483647;
a = 16807;
s = mod(s, m);
if s == 0
    s = 1;
end
nn = n + mod(n, 2);
u = zeros(nn, 1);
for k = 1:nn
    s = mod(a*s, m);
    u(k) = s/m;
end
u1 = u(1:2:end);
u2 = u(2:2:end);
r = sqrt(-2*log(u1));
z = zeros(nn, 1);
z(1:2:end) = r.*cos(2*pi*u2);
z(2:2:end) = r.*sin(2*pi*u2);
z = z(1:n);
