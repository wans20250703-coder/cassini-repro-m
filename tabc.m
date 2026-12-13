function c = tabc(nm)
% TABC matplotlib tab10 配色（Python 版图中使用的颜色）。
switch nm
    case 'blue',   c = [0.1216 0.4667 0.7059];
    case 'orange', c = [1.0000 0.4980 0.0549];
    case 'green',  c = [0.1725 0.6275 0.1725];
    case 'red',    c = [0.8392 0.1529 0.1569];
    case 'purple', c = [0.5804 0.4039 0.7412];
    otherwise,     c = [0 0 0];
end
