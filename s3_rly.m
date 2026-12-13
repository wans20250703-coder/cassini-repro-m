function o = s3_rly(c)
% S3_RLY 单轴 RCS 控制器：高速率模式 Bang-Off-Bang + 低速率模式自适应脉宽调整（APWA）
% + 游走死区（WDS）。论文 III.B、IV.B1、IV.B3，图 11、图 12。
% c 字段：I 惯量、db 死区、wds 步长、nst 最多步数、L3 期望下一极限环偏移（FNLC）、
%         ac 推力器角加速度、ad(t) 等效扰动角加速度函数、tf 时长、th0/w0 初值、kick 扰动事件。
% APWA 规则（IV.B3）：
%   两侧极限环（越过另一侧死区）：本侧脉宽乘 0.6，死区展宽一步（最多 nst 步）；
%   单侧极限环：脉宽乘 Factor = (sqrt(L2)+sqrt(L3))/(sqrt(L1)+sqrt(L2))，L 为按双侧死区宽度归一化的偏移，
%   L3 = FNLC（发射时 sqrt(0.75)，A7.7.6 起 sqrt(0.5)）；
%   脉宽限于 [7, 125] ms；误差回到 80% 名义死区内时恢复名义死区。
dt = 0.125;
N = round(c.tf/dt) + 1;
t = (0:N-1)'*dt;
th = zeros(N,1); w = zeros(N,1); pw = zeros(N,1); dbe = zeros(N,1);
th(1) = c.th0; w(1) = c.w0;
de = c.db; ns = 0;
wid = [0.007 0.007];             % 两侧当前脉宽 [负侧 正侧]
Lh = nan(2, 2);                  % 每侧最近两次偏移
ls = 0;                          % 上次点火所在侧（+1/-1）
dp = 0;                          % 本次弧段到达的最深位置
hr = false; np = 0; n2 = 0; ton = 0; arm = true;
whi = 2e-5;
% 推力器脉冲重复性 ±20%（IV.B3），按 1 sigma = 10% 的截断正态取样
pv = min(max(0.1*rnd_n(N, 4242), -0.2), 0.2);
for k = 1:N-1
    a = th(k); v = w(k);
    for j = 1:size(c.kick, 1)
        if abs(t(k) - c.kick(j,1)) < dt/2
            a = c.kick(j,2); v = c.kick(j,3);
        end
    end
    u = 0;
    if abs(v) > whi || abs(a) > c.db + 0.5e-3
        hr = true;
    end
    if hr
        wd = -sign(a)*2e-6;
        if abs(a) < 0.5*c.db && abs(v) < whi
            hr = false;
        elseif abs(v - wd) > 0.5*c.ac*0.007
            u = -sign(v - wd)*min(max(abs(v - wd)/c.ac, 0.007), 0.125);
        end
    else
        if ls ~= 0
            dp = max(dp, -ls*a);
        end
        if ls ~= 0 && ls*v < 0
            arm = true;
        end
        b = 0;
        if a >= de && v > 0
            b = 1;
        elseif a <= -de && v < 0
            b = -1;
        end
        if b ~= 0 && ~arm && b == ls
            % 同一次越界内脉冲不足以反向：按当前脉宽补发，不更新 APWA
            ib = (b + 3)/2;
            u = -b*wid(ib);
        elseif b ~= 0
            ib = (b + 3)/2;
            if ls == -b
                wid(ib) = 0.6*wid(ib);
                ns = min(ns + 1, c.nst);
                de = c.db + ns*c.wds;
                n2 = n2 + 1;
            elseif ls == b
                Lh(:, ib) = [Lh(2, ib); (c.db + dp)/(2*c.db)];
                % 连续两次 L=0（脉冲不足以拉回死区）时 Factor 为 Inf，按论文脉宽上限饱和为 125 ms
                if all(isfinite(Lh(:, ib)))
                    fc = (sqrt(Lh(2,ib)) + sqrt(c.L3))/(sqrt(Lh(1,ib)) + sqrt(Lh(2,ib)));
                    wid(ib) = wid(ib)*fc;
                end
            end
            wid(ib) = min(max(wid(ib), 0.007), 0.125);
            u = -b*wid(ib);
            ls = b; dp = -c.db; arm = false;
        end
    end
    if abs(a) < 0.8*c.db
        de = c.db; ns = 0;
    end
    if u ~= 0
        np = np + 1; ton = ton + abs(u);
    end
    pw(k) = u; dbe(k) = de;
    acc = c.ad(t(k));
    w(k+1) = v + u*c.ac*(1 + pv(k)) + dt*acc;
    th(k+1) = a + dt*v + 0.5*dt*dt*acc;
end
dbe(N) = de;
o.t = t; o.th = th; o.w = w; o.pw = pw; o.dbe = dbe;
o.np = np; o.n2 = n2; o.ton = ton;
