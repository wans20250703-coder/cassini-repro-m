function y = arng(a, st, n)
% ARNG 与 numpy.arange 逐位一致的序列（列向量）。
% numpy 先求 d=(a+st)-a，再按 a+i*d 填充，起点非零时 d 与 st 末位不同。
d = (a + st) - a;
y = a + (0:n-1)'*d;
