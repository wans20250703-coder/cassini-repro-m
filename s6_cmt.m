function r = s6_cmt(tc, opt)
% S6_CMT 约束监视器（CMT）几何约束规避仿真（论文 IV.G2，图 30~32）。
% 太阳在惯性空间固定，本体系太阳矢量 s 满足 ds/dt = -ω × s；POSX_SUN 要求太阳与 +X 夹角 > C。
% 停止距离（IV.G2）：Δθ = 0.5 ω^2/α + ω·rti。
% tc = '321'：2000-DOY-321，绕 Z 轴 2.93 mrad/s 接近 87.5 deg 锥面；
%   opt = 0 用旧公式（α 取最差轴 10 urad/s^2），opt = 1 用新公式（α 取逃逸轴 Z 的 19 urad/s^2）。
%   触发后按 Z 轴实际能力 19 urad/s^2 减速并保持（图 30）。
% tc = '073'：2004-DOY-073 IRU 标定中恰好 180 deg 的绕 Z 机动，飞行软件取了与地面检查相反的方向；
%   opt = 0 不启用 CMT，opt = 1 启用：按逃逸轴（X，9 urad/s^2）停止距离触发，以 IV.A1 的 X 轴
%   限幅 1.65 mrad/s 把太阳推向本体 Z 方向，必要时冻结 Z 轴指令；机动结束后解除 X 轴偏转（图 31、32）。
p = cas_prm();
dt = 0.125; rti = p.rti;
rl = p.rw_rate(:); al = p.rw_acc(:);
if strcmp(tc, '321')
    C = 87.5*pi/180; tf = 2400;
    s = [cos(140*pi/180); sin(140*pi/180); 0];
    th = 100*pi/180; wcz = 2.93e-3; az = 17e-6;
    if opt == 0
        aa = 10e-6;
    else
        aa = 19e-6;
    end
    ad_ = [al(1); al(2); 19e-6];
else
    C = 83*pi/180; tf = 3600;
    e0 = 10*pi/180; s = [0; cos(e0); sin(e0)];
    th = pi; wcz = rl(3); az = al(3);
    ad_ = al;
end
[~, ~, Tz] = trp(th, wcz, az, 0);
N = round(tf/dt) + 1;
t = (0:N-1)'*dt;
w = zeros(3,1); ax = 0; tz = 0; hold = false; lat = false; zg = 0; tdone = NaN;
S = zeros(N,3); Wr = zeros(N,3); act = false(N,1);
tg = NaN; dtrig = NaN;
for k = 1:N
    S(k,:) = s'; Wr(k,:) = w';
    an = acos(max(min(s(1), 1), -1));
    sa = max(sin(an), 1e-9);
    ad = -w(3)*s(2)/sa;
    wx = 0;
    if strcmp(tc, '321')
        if opt >= 0 && ~lat && ad < 0 && an - C <= 0.5*ad^2/aa + abs(ad)*rti
            lat = true; hold = true; tg = t(k); dtrig = (an - C)*180/pi;
        end
        act(k) = lat;
    elseif opt == 1
        sx = 0.5*ad^2/al(1) + abs(ad)*rti + 2*pi/180;
        if ~lat && ad < 0 && an - C <= sx && th - zg > 1e-4
            lat = true; tg = t(k); dtrig = (an - C)*180/pi;
        end
        if lat && (th - zg <= 1e-4 || s(2) <= 0)
            lat = false;
        end
        if lat
            act(k) = true;
            wx = -sign(s(2)*s(3))*rl(1);
            aq = az*abs(s(2))/sa;
            hold = ad < 0 && (an - C) <= 0.5*ad^2/max(aq, 1e-12) + abs(ad)*rti + 0.3*pi/180;
        else
            hold = false;
            if th - zg <= 1e-4 && abs(ax) > 1e-4
                wx = -sign(ax)*min(rl(1), 0.9*sqrt(2*al(1)*abs(ax)));
                act(k) = true;
            end
        end
    end
    if hold
        wz = 0;
    elseif strcmp(tc, '073')
        % 冻结后按剩余转角重新规划（速率限幅 + 按加速度限减速），保证 180 deg 机动完成；
        % 按时间索引的剖面在冻结抖动期间会“空走”而丢失转角。
        rem = th - zg;
        if abs(rem) > 1e-6
            wz = sign(rem)*min(wcz, 0.9*sqrt(2*az*abs(rem)));
        else
            wz = 0;
        end
        if abs(rem) <= 1e-4 && isnan(tdone)
            tdone = t(k);
        end
    else
        wz = trp(th, wcz, az, tz);
        tz = tz + dt;
    end
    dw = [wx; 0; wz] - w;
    w = w + max(min(dw, ad_*dt), -ad_*dt);
    ax = ax + w(1)*dt;
    zg = zg + w(3)*dt;
    s = s - dt*cross(w, s);
    s = s/norm(s);
end
an = acos(max(min(S(:,1), 1), -1));
r.t = t; r.S = S; r.W = Wr; r.act = act; r.C = C;
r.amin = min(an)*180/pi;
r.cmax = max(S(:,1));
r.tg = tg; r.dtrig = dtrig;
r.wxm = max(abs(Wr(:,1)));
ia = find(act, 1); ie = find(act, 1, 'last');
% CMT 动作时长：触发至被干预的 Z 机动完成（论文 18:21~18:59）；其后 X 偏转回零另计。
if isempty(ia)
    r.tact = 0;
elseif ~isnan(tdone)
    r.tact = (tdone - tg)/60;
else
    r.tact = (t(ie) - t(ia))/60;
end
r.tdone = tdone;
r.ax = ax;
r.zang = sum(Wr(:,3))*dt;
