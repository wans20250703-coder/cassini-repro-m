function q = q_nrm(q)
% Q_NRM 四元数归一化（标量在后 [x;y;z;w]）。
n = sqrt(sum(q.*q));
if n <= eps
    error('cas:qzero', '四元数模长为零，无法归一化。');
end
q = q/n;
