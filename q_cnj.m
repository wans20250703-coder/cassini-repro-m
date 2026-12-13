function q = q_cnj(q)
% Q_CNJ 四元数共轭（标量在后）。
q = [-q(1); -q(2); -q(3); q(4)];
