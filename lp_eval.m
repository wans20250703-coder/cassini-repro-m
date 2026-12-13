function L = lp_eval(d, f)
% LP_EVAL 计算重建回路的开环频响 L(j2πf)。
% 'rwac'、'bob'、'rcs'：L = K(1+s/wz) / (s^2 (1+s/wp)) * X(s) * exp(-s*tau)
% 'tvc'             ：L = K(1+wi/s)(1+s/wz)^2 / (s^2 (1+s/wp)^2) * X(s) * exp(-s*tau)
%   1/s^2 为刚体（惯量已并入 K）；(1+wi/s) 为制导回路积分（d.wi 缺省为 0）；
%   X(s) 为论文给出的固定环节：
%   'tvc'：EGA 一阶滞后 τ=0.036 s × 0.3 Hz、ζ=0.5 二阶滚降（III.D）
%   'bob'、'rcs'：0.7 Hz 二阶陷波（III.B）
s = 1i*2*pi*f(:);
ld = (1 + s/d.wz)./(1 + s/d.wp);
if strcmp(d.typ, 'tvc')
    ld = ld.^2;
    if isfield(d, 'wi') && d.wi > 0
        ld = ld.*(1 + d.wi./s);
    end
end
L = d.K*ld./(s.^2).*exp(-s*d.tau);
switch d.typ
    case 'tvc'
        wn = 2*pi*0.3;
        L = L./(1 + 0.036*s).*(wn^2./(s.^2 + 2*0.5*wn*s + wn^2));
    case {'bob', 'rcs'}
        wn = 2*pi*0.7;
        L = L.*(s.^2 + 2*0.05*wn*s + wn^2)./(s.^2 + 2*0.5*wn*s + wn^2);
end
