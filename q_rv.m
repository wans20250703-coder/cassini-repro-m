function q = q_rv(rv)
% Q_RV 由旋转矢量求四元数（标量在后）。
rv = rv(:);
ang = sqrt(sum(rv.*rv));
if ang < 1.0e-15
    q = [0; 0; 0; 1];
    return;
end
ax = rv/ang;
q = [ax*sin(0.5*ang); cos(0.5*ang)];
