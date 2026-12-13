function C = q_dcm(q)
% Q_DCM 由四元数求方向余弦矩阵（惯性系到本体系）。
q = q_nrm(q(:));
x = q(1); y = q(2); z = q(3); s = q(4);
C = zeros(3,3);
C(1,1) = x*x - y*y - z*z + s*s;
C(1,2) = 2*(x*y + z*s);
C(1,3) = 2*(x*z - y*s);
C(2,1) = 2*(x*y - z*s);
C(2,2) = -x*x + y*y - z*z + s*s;
C(2,3) = 2*(y*z + x*s);
C(3,1) = 2*(x*z + y*s);
C(3,2) = 2*(y*z - x*s);
C(3,3) = -x*x - y*y + z*z + s*s;
