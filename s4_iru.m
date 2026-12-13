function r = s4_iru()
% S4_IRU IRU 在轨标定（论文 IV.E2，式 17，表 10，图 22）。
% 陀螺模型（式 17）：Ωg = (I+E)Ω + ΘΩ + B + N，E 为标度因数误差，Θ 为六个失准分量。
% 标定机动（图 22）：反作用轮绕 Z ±3000 mrad、Y ±1500 mrad、X ±3000 mrad，
% 速率/加速度取 IV.A1 限幅，机动之间静止 600 s；姿态真值来自星敏感器（12 urad 噪声）。
% 真值：表 10 2005-039 IRU-A 的零偏与标度因数误差；失准取 1.75 mrad 以内的 [R] 值。
% 用分段积分的最小二乘估计 12 个参数并与真值比较；另复算 A3 零偏趋势 0.0009 urad/s/天。
p = cas_prm();
E = diag([0.2501 0.07334 0.03649]*1e-2);
B = [-1.0287; -2.970; -3.819]*1e-6;
Th = [0 0.8 -1.2; 0.5 0 1.5; -0.9 1.1 0]*1e-3;
M = eye(3) + E + Th;
sl = [3 3000; 3 -3000; 2 1500; 2 -1500; 1 3000; 1 -3000];
dt = 0.125; dw = 600;
seg = []; ys = []; xs = []; Tq = [];
z = rnd_n(1.2e6, 1717);
iz = 0;
nw = 0.02e-6;                          % R：角随机游走对应的角速度白噪声 [rad/s/√Hz 量级]
for j = 1:size(sl,1)
    ax = sl(j,1); thj = sl(j,2)*1e-3;
    [~, ~, Ts] = trp(abs(thj), p.rw_rate(ax), p.rw_acc(ax), 0);
    for ph = 1:2
        if ph == 1
            Tj = Ts;
        else
            Tj = dw;
        end
        n = round(Tj/dt);
        ig = zeros(3,1); tr = zeros(3,1);
        for k = 1:n
            wt = zeros(3,1);
            if ph == 1
                wt(ax) = sign(thj)*trp(abs(thj), p.rw_rate(ax), p.rw_acc(ax), (k-0.5)*dt);
            end
            ns = nw/sqrt(dt)*z(iz+(1:3)); iz = iz + 3;
            ig = ig + dt*(M*wt + B + ns);
            tr = tr + dt*wt;
        end
        st = 2e-6*z(iz+(1:3)); iz = iz + 3;           % R：星敏感器复合姿态（多帧平均）噪声
        ys = [ys; ig];
        xs = [xs; tr' + st'];
        Tq = [Tq; n*dt];
    end
end
ns = numel(Tq);
A = zeros(3*ns, 12);
for j = 1:ns
    for i = 1:3
        A(3*(j-1)+i, 3*(i-1)+(1:3)) = xs(j,:);
        A(3*(j-1)+i, 9+i) = Tq(j);
    end
end
c = A\ys;
Me = reshape(c(1:9), 3, 3)';
Be = c(10:12);
r.Ee = diag(Me) - 1;
r.Te = Me - diag(diag(Me));
r.Be = Be;
r.E = diag(E); r.Th = Th; r.B = B;
r.dE = max(abs(r.Ee - diag(E)));
r.dT = max(max(abs(r.Te - Th)));
r.dB = max(abs(Be - B));
% 表 10 IRU-A 零偏趋势
dy = [datenum(2002,1,1)+193, datenum(2003,1,1)+57, datenum(2003,1,1)+72, datenum(2004,1,1)+361, datenum(2005,1,1)+38];
a3 = [-2.966 -3.133 -3.634 -3.819 -3.819];
cf = [ones(5,1), (dy - dy(1))']\a3';
r.sl3 = cf(2);
% 论文按 0.0009 urad/s/天外推（拟合斜率约 0.00081，S4-U07 检查），外推沿用论文斜率；
% 拟合斜率下越过 4.848 urad/s 限值的日期另行输出。
r.a3e = a3(end) - 0.0009*(datenum(2008,7,1) - dy(end));
r.a3x = dy(end) + (-4.848 - a3(end))/r.sl3;
r.sf = [0.1996 0.0098 -0.01357; 0.2055 0.03123 0.01575; 0.2463 0.05306 0.01865; ...
        0.2257 0.05315 0.04147; 0.2501 0.07334 0.03649];
r.bs = [-0.6187 -2.367 -2.966; -0.7853 -2.510 -3.133; -0.9681 -2.781 -3.634; ...
        -0.9532 -2.985 -3.819; -1.0287 -2.970 -3.819];
