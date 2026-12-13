function q = q_mul(a, b)
% Q_MUL 四元数乘法，标量在后：q = a (x) b。
a = a(:); b = b(:);
av = a(1:3); bv = b(1:3);
as = a(4);   bs = b(4);
q = [as*bv + bs*av + cross(av, bv); as*bs - dot(av, bv)];
