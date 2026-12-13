function a = q_ang(qcmd, qnow)
% Q_ANG 两个姿态之间的转角 [rad]。
qe = q_err(qcmd, qnow);
a = 2*atan2(sqrt(sum(qe(1:3).^2)), max(0, qe(4)));
