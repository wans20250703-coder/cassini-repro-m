function r = s3_prb()
% S3_PRB Huygens 探测器释放后的轨道器翻滚与 RCS 消旋（移植 run_stage7 v3）。
% 论文 IV.B4：峰值角速度 [0.83 0.44 0.106] deg/s，禁控 5 min，
% 消旋完成条件 X/Y < 0.01 deg/s，Z 轴保留 -3.666 mrad/s 视轴保护自旋。
p = cas_prm();
I = p.I;
dg = pi/180;
dt = 0.05; tt = 960; ti = 300;
N = round(tt/dt) + 1;
t = lsp(0, tt, N);
th = zeros(N,3); rt = zeros(N,3); tq = zeros(N,3);
rt(1,:) = [0.83 0.44 0.106]*dg;
ps = -3.666e-3;
pt = ti/log(4);
tl = [0.16; 0.16; 0.12];
kr = [800; 800; 500];
ka = [0.010; 0.010; 0];
tr = [0; 0; ps];
for i = 1:N-1
    w = rt(i,:)';
    if t(i) < ti
        ac = -w/pt;
        cm = zeros(3,1);
    else
        rc = -kr.*(w - tr) - ka.*th(i,:)';
        cm = min(max(rc, -tl), tl);
        ac = I\(cm - cross(w, I*w));
    end
    tq(i,:) = cm';
    rt(i+1,:) = (w + dt*ac)';
    th(i+1,:) = th(i,:) + dt*w' + 0.5*dt*dt*ac';
end
tq(N,:) = tq(N-1,:);
rn = sqrt(sum(rt.^2, 2));
xl = 0.01*dg; zt = 0.20e-3;
r.damp = Inf;
for i = round(ti/dt)+1:N
    if abs(rt(i,1)) <= xl && abs(rt(i,2)) <= xl && abs(rt(i,3) - ps) <= zt ...
            && all(abs(rt(i:end,1)) <= 1.10*xl) && all(abs(rt(i:end,2)) <= 1.10*xl)
        r.damp = t(i);
        break;
    end
end
r.t = t; r.th = th; r.rt = rt; r.tq = tq; r.rn = rn;
r.mass = 320; r.vsep = 0.39; r.rpm = 8.1;
r.r0 = norm([0.83 0.44 0.106]);
r.fxy = max(abs(rt(N,1)), abs(rt(N,2)));
r.fze = abs(rt(N,3) - ps);
r.max_att = max(sqrt(sum(th.^2, 2)));
r.max_tq = max(abs(tq(:)));
