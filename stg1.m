function g = stg1(dd, fd)
% STG1 Stage 1：物理不变量单元测试（四元数、轮系几何、刚体动量守恒、参数自洽）。
% 移植自 run_stage1.py。原 Python 文件在第 1193 行被截断，从未运行成功，
% 本移植修正了其中三处错误（见报告“Stage 1 修正说明”）。
% 输入：dd 数据目录，fd 图目录。输出：门禁表 g。

g = gt_new('STAGE1');
p = cas_prm();
G = rw_geo();
T = G.T;

fprintf('--- 1.1 四元数代数 ---\n');
q = q_nrm([0.1; -0.3; 0.2; 0.9]);
qi = [0; 0; 0; 1];
g = gt_chk(g, 'S1-Q01', '右乘单位四元数', max(abs(q_mul(q, qi) - q)), -Inf, 1e-15);
g = gt_chk(g, 'S1-Q02', '左乘单位四元数', max(abs(q_mul(qi, q) - q)), -Inf, 1e-15);
g = gt_chk(g, 'S1-Q03', '共轭即逆', max(abs(q_mul(q, q_cnj(q)) - qi)), -Inf, 1e-14);
C = q_dcm(q);
g = gt_chk(g, 'S1-Q04', 'DCM 正交性', max(max(abs(C*C' - eye(3)))), -Inf, 1e-13);
g = gt_chk(g, 'S1-Q05', 'DCM 行列式', abs(det(C) - 1), -Inf, 1e-13);
qz = [0; 0; sin(pi/4); cos(pi/4)];
Cz = q_dcm(qz);
g = gt_chk(g, 'S1-Q06', '绕 Z 轴 90 度', max(abs(Cz*[1;0;0] - [0;-1;0])), -Inf, 1e-14);
q45 = [0; 0; sin(pi/8); cos(pi/8)];
g = gt_chk(g, 'S1-Q07', '45+45 度合成', max(abs(abs(q_mul(q45, q45)) - abs(qz))), -Inf, 1e-14);
th = [1e-4; -2e-4; 3e-4];
dq = q_nrm([th/2; 1]);
qc = q_nrm([0.2; 0.1; -0.3; 0.9]);
qa = q_mul(qc, dq);
qe = q_mul(q_cnj(qc), qa);
sg = 1;
if qe(4) < 0
    sg = -1;
end
g = gt_chk(g, 'S1-Q08', '小角度误差提取', max(abs(2*sg*qe(1:3) - th)), -Inf, 1e-9);
wz = 0.01; dt = 0.125; tf = 100;
qk = qi;
for k = 1:round(tf/dt)
    qk = rk4_q(qk, [0; 0; wz], dt);
end
qx = [0; 0; sin(wz*tf/2); cos(wz*tf/2)];
g = gt_chk(g, 'S1-Q09', '运动学与解析解', max(abs(qk - qx)), -Inf, 1e-10);

fprintf('--- 1.2 反作用轮几何 ---\n');
nn = sqrt(sum(T.*T, 1));
g = gt_chk(g, 'S1-W01', '轮轴单位长度', max(abs(nn - 1)), -Inf, 1e-14);
cg = acos(T(3,:))*180/pi;
g = gt_chk(g, 'S1-W02', '锥角 54.7356 度', max(abs(cg - 54.7356)), -Inf, 1e-4);
g = gt_chk(g, 'S1-W03', '三轮轴两两正交', max(max(abs(T'*T - eye(3)))), -Inf, 1e-14);
g = gt_chk(g, 'S1-W04', '安装矩阵满秩', rank(T), 3, 3);
g = gt_chk(g, 'S1-W05', '条件数小于 10', cond(T), -Inf, 10);
sm = sum(T, 2);
g = gt_chk(g, 'S1-W06', '横向分量和为零', max(abs(sm(1:2))), -Inf, 1e-14);
g = gt_chk(g, 'S1-W07', 'Z 分量和 3/sqrt(3)', abs(sm(3) - 3/sqrt(3)), -Inf, 1e-14);
g = gt_chk(g, 'S1-W08', 'Z 向动量包络 58.89', abs(G.h_z - 3*34*cos(acos(1/sqrt(3)))), -Inf, 1e-2);
g = gt_chk(g, 'S1-W09', '横向动量包络 55.52', abs(G.h_xy - 2*34*sin(acos(1/sqrt(3)))), -Inf, 1e-2);
g = gt_chk(g, 'S1-W10', 'Z 向力矩包络 0.1732', abs(G.t_z - 0.17320), -Inf, 1e-5);
g = gt_chk(g, 'S1-W11', '横向力矩包络 0.1633', abs(G.t_xy - 0.16330), -Inf, 1e-5);
g = gt_chk(g, 'S1-W12', '轮转动惯量 0.16（式37）', abs(p.rw_j - 0.16), -Inf, 1e-12);
[tw, st] = rwa_alc([0.05; -0.04; 0.06], T, p.rw_tmax);
g = gt_chk(g, 'S1-W13', '包络内分配不饱和', double(~st), 1, 1);
g = gt_chk(g, 'S1-W14', '分配往返误差', max(abs(T*tw - [0.05; -0.04; 0.06])), -Inf, 1e-13);
[tw2, st2] = rwa_alc([1; 0; 0], T, p.rw_tmax);
g = gt_chk(g, 'S1-W15', '超包络置饱和标志', double(st2), 1, 1);
g = gt_chk(g, 'S1-W16', '饱和后限幅 0.1', max(abs(tw2)) - p.rw_tmax, -Inf, 1e-15);
h1 = p.rw_j*0.99*p.rw_wmax;
h2 = p.rw_j*1.01*p.rw_wmax;
g = gt_chk(g, 'S1-W17', '动量限 0.99 不误报', double(h1 <= p.rw_hmax), 1, 1);
g = gt_chk(g, 'S1-W18', '动量限 1.01 能检出', double(h2 > p.rw_hmax), 1, 1);
g = gt_chk(g, 'S1-W19', '饱和转速 2029 rpm（IV.F1）', abs(p.rw_wmax*60/(2*pi) - 2029), -Inf, 1e-9);
g = gt_chk(g, 'S1-W20', '动量容量 34 N.m.s（V 节）', p.rw_hmax, 33.9, 34.1);

fprintf('--- 1.3 刚体与轮系动量守恒 ---\n');
o1 = sim_s1(200, 0.125, [0.01; -0.02; 0.015], [0;0;0], [0;0;0]);
g = gt_chk(g, 'S1-R01', 'G10 无力矩四元数模长', max(o1.qe), -Inf, 1e-9);
g = gt_chk(g, 'S1-R02', 'G28 无力矩动量模长', max(abs(o1.Hm - o1.Hm(1)))/o1.Hm(1), -Inf, 1e-3);
dH = max(max(abs(o1.Hi - repmat(o1.Hi(1,:), size(o1.Hi,1), 1))));
g = gt_chk(g, 'S1-R03', 'G28 惯性系动量矢量', dH/o1.Hm(1), -Inf, 1e-3);
I = p.I;
e0 = 0.5*o1.w(1,:)*I*o1.w(1,:)';
e1 = 0.5*o1.w(end,:)*I*o1.w(end,:)';
g = gt_chk(g, 'S1-R04', '无力矩动能守恒', abs(e1 - e0)/e0, -Inf, 1e-6);
u = [0.02; -0.015; 0.01];
o2 = sim_s1(300, 0.125, [0;0;0], u, [0;0;0]);
g = gt_chk(g, 'S1-R05', 'G10 轮控四元数模长', max(o2.qe), -Inf, 1e-9);
g = gt_chk(g, 'S1-R06', 'G28 轮控总动量', max(abs(o2.Hm - o2.Hm(1)))/max(max(o2.Hm) + 1e-12, 1), -Inf, 1e-6);
Hb = I*o2.w(end,:)';
Hw = T*(p.rw_j*o2.wr(end,:)');
g = gt_chk(g, 'S1-R07', '星体与轮动量互换', norm(Hb + Hw)/max(norm(Hw), 1e-12), -Inf, 1e-6);
wr = u*300/p.rw_j;
g = gt_chk(g, 'S1-R08', '轮速积分', max(abs(o2.wr(end,:)' - wr))/max(abs(wr)), -Inf, 1e-9);
o3 = sim_s1(100, 0.125, [0;0;0], [0;0;0], [0;0;1e-3]);
g = gt_chk(g, 'S1-R09', '外力矩动量增长', abs(o3.Hm(end) - 0.1)/0.1, -Inf, 1e-3);
oa = sim_s1(50, 0.125, [0.01; -0.02; 0.015], [0;0;0], [0;0;0]);
ob = sim_s1(50, 0.0625, [0.01; -0.02; 0.015], [0;0;0], [0;0;0]);
g = gt_chk(g, 'S1-R10', 'RK4 步长收敛', max(abs(oa.q(end,:) - ob.q(end,:))), -Inf, 1e-10);

fprintf('--- 1.4 参数自洽（与论文核对） ---\n');
g = gt_chk(g, 'S1-P01', '论文锥角 54.735610', abs(p.rw_ang*180/pi - 54.735610), -Inf, 1e-5);
% 修正 1：论文 II 节“2442 kg 干重已含 320 kg 探测器和 9 kg 氦气”，
% 原 Python 版再加一次氦气，得 5583 kg，属重复计算。
mt = p.m_dry + p.m_bip + p.m_hyd;
g = gt_chk(g, 'S1-P02', '发射质量闭合 5574 kg', abs(mt - p.m_launch), -Inf, 1);
g = gt_chk(g, 'S1-P03', '双组元 1869+1131', abs(1869 + 1131 - p.m_bip), -Inf, 1e-9);
g = gt_chk(g, 'S1-P04', 'G9b 比冲 2987.1 N.s/kg 下限 [s]', p.isp_me, 300, Inf);
g = gt_chk(g, 'S1-P05', 'G9b 比冲上限 [s]', p.isp_me, -Inf, 310);
dvr = p.ve_me*log(p.m0_soi/p.m1_soi);
% 论文自身的 SOI 数据：按始末质量用火箭方程得 620.6 m/s，比 626.17 m/s 小 0.9%
g = gt_chk(g, 'S1-P06', 'G9 火箭方程与 626.17 相对差', abs(dvr - p.dv_soi)/p.dv_soi, -Inf, 0.01);
m0 = p.F_me*p.t_soi/p.ve_me/(1 - exp(-p.dv_soi/p.ve_me));
g = gt_chk(g, 'S1-P07', 'G9 由式 30 反推点火质量', m0, 4521.5, 4522.5);
g = gt_chk(g, 'S1-P08', '定质量模型误差 >50', abs(p.F_me*p.t_soi/p.m0_soi - p.dv_soi), 50, Inf);
g = gt_chk(g, 'S1-P09', '轮惯量自洽', abs(p.rw_j*p.rw_wmax - p.rw_hmax), -Inf, 1e-12);
g = gt_chk(g, 'S1-P10', '满速起转时间 34/0.1=340 s', abs(p.rw_wmax/(p.rw_tmax/p.rw_j) - 340), -Inf, 1);
sb = [0.5 4; 1 8; 5 36; 22 100; 100 160; 900 200; 1200 220; 3600 280];
g = gt_chk(g, 'S1-P11', '表 1 稳定度单调', double(all(diff(sb(:,1)) > 0) && all(diff(sb(:,2)) > 0)), 1, 1);
db = [0.5 2 20]*1e-3;
g = gt_chk(g, 'S1-P12', '表 5 死区 0.5<2<20 mrad', double(db(1) < db(2) && db(2) < db(3)), 1, 1);
fb = [0.97 0.75 0.69];
g = gt_chk(g, 'S1-P13', '推力落压单调下降', double(all(diff(fb) < 0)), 1, 1);

fprintf('--- 1.5 Titan 重力梯度力矩（论文式 36） ---\n');
% 修正 3：原 Python 版此处调用不存在的字段并使用无论文依据的 0.045 N.m，
% 改为直接核对论文式 (36) 和 IV.J 节数值。
mu = 8.9782e12; rt = 2575e3; h = 1027e3;
tgg = 1.5*mu*(7400 - 3720)/(rt + h)^3;
g = gt_chk(g, 'S1-T01', '重力梯度力矩 0.00106', tgg, 1.05e-3, 1.07e-3);
g = gt_chk(g, 'S1-T02', '远小于气动 0.4 N.m', tgg/0.4, -Inf, 0.01);

% 图：600 s 无力矩自由转动的守恒量
o = sim_s1(600, 0.125, [0.01; -0.02; 0.015], [0;0;0], [0;0;0]);
f = fig_new(9, 8);
subplot(3,1,1);
plot(o.t, o.w(:,1)*1e3, 'r-', o.t, o.w(:,2)*1e3, 'g-', o.t, o.w(:,3)*1e3, 'b-');
grid on; ylabel('Body rate [mrad/s]');
title('Stage 1: torque-free rigid body (dt = 0.125 s, RK4)');
legend('X', 'Y', 'Z', 'Location', 'northeast');
subplot(3,1,2);
plot(o.t, (o.Hm - o.Hm(1))/o.Hm(1), 'k-');
grid on; ylabel('|H| relative error');
subplot(3,1,3);
semilogy(o.t, max(o.qe, 1e-18), 'b-');
grid on; ylabel('||q|| - 1'); xlabel('Time [s]');
fig_sav(f, fullfile(fd, 'stage1_invariants.png'));
csv_w(fullfile(dd, 'stage1_invariants.csv'), ...
    {'time_s', 'wx_rad_s', 'wy_rad_s', 'wz_rad_s', 'H_norm_Nms', 'qnorm_err'}, ...
    [o.t, o.w, o.Hm, o.qe]);


function [tw, st] = rwa_alc(Tb, T, tmax)
% 体轴力矩分配到三轮并逐轮限幅。
tw = T\Tb;
st = false;
for k = 1:3
    if abs(tw(k)) > tmax
        tw(k) = sign(tw(k))*tmax;
        st = true;
    end
end


function o = sim_s1(tf, dt, w0, u, tx)
% 刚体 + 三轮动力学仿真。状态 x = [q(4); w(3); 轮速(3)]，u 为轮电机力矩。
p = cas_prm();
G = rw_geo();
c.I = p.I; c.Ii = inv(p.I); c.T = G.T; c.J = p.rw_j; c.u = u; c.tx = tx;
n = floor(tf/dt) + 1;
x = [0; 0; 0; 1; w0; 0; 0; 0];
o.t = (0:n-1)'*dt;
o.q = zeros(n, 4); o.w = zeros(n, 3); o.wr = zeros(n, 3);
o.Hi = zeros(n, 3); o.Hm = zeros(n, 1); o.qe = zeros(n, 1);
fh = @(t, xx) dyn_r(xx, c);
for k = 1:n
    q = x(1:4); w = x(5:7); wr = x(8:10);
    Hb = c.I*w + c.T*(c.J*wr);
    Hi = q_dcm(q)'*Hb;
    o.q(k,:) = q'; o.w(k,:) = w'; o.wr(k,:) = wr';
    o.Hi(k,:) = Hi'; o.Hm(k) = norm(Hi); o.qe(k) = abs(norm(q) - 1);
    if k < n
        x = rk4s(fh, (k-1)*dt, x, dt);
        x(1:4) = q_nrm(x(1:4));
    end
end


function xd = dyn_r(x, c)
q = x(1:4); w = x(5:7); wr = x(8:10);
Hw = c.T*(c.J*wr);
Hs = c.I*w + Hw;
wd = c.Ii*(c.tx - c.T*c.u - cross(w, Hs));
xd = [q_dot(q, w); wd; c.u/c.J];
