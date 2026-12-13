function q = rk4_q(q, w, dt)
% RK4_Q 常角速度下四元数一步四阶龙格-库塔积分，结束后归一化。
k1 = q_dot(q, w);
k2 = q_dot(q + 0.5*dt*k1, w);
k3 = q_dot(q + 0.5*dt*k2, w);
k4 = q_dot(q + dt*k3, w);
q = q + (dt/6)*(k1 + 2*k2 + 2*k3 + k4);
q = q_nrm(q);
