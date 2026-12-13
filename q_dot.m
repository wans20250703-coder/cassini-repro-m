function qd = q_dot(q, w)
% Q_DOT 四元数运动学方程 qdot = 0.5*Omega(w)*q。
wx = w(1); wy = w(2); wz = w(3);
Om = [  0,  wz, -wy,  wx;
      -wz,   0,  wx,  wy;
       wy, -wx,   0,  wz;
      -wx, -wy, -wz,   0];
qd = 0.5*(Om*q(:));
