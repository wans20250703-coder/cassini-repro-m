function y = lsp(a, b, n)
% LSP 与 numpy.linspace 逐位一致的等分序列（列向量）。
% MATLAB 自带 linspace 的舍入方式与 numpy 不同，末位可能差 1 ulp。
if n == 1
    y = b;
    return;
end
st = (b - a)/(n - 1);
y = (0:n-1)'*st + a;
y(end) = b;
