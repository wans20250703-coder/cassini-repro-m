function r = s3_prb()
% S3_PRB Huygens 探测器释放全过程，按论文图 13 与 IV.B4 复现
% （SCET 2004-360T01:40 ~ 02:20，t=0 对应 01:40:00）。
% 修改 Fable5.2 版的理由：
%   1) 原模型禁控期三轴同比例衰减；图 13 中 X 轴角速度 5 min 内由约 -12.5 增至
%      -13.3 mrad/s，只有 Y 轴由约 8 降至 2 mrad/s。按动量守恒的能量耗散
%      （晃动阻尼）建模即可同时得到这两个现象：能量耗散使自旋趋向最大惯量轴 X。
%   2) 原模型 RCS 力矩上限 0.16 N.m，与 IV.B1 的推力器机动加速度限
%      [98 81 201] urad/s^2 矛盾；图 13 中 X 轴消旋斜率约 95 urad/s^2，正好对应该限值。
% 时间线：
%   07:30~12:00 推力器机动到释放姿态（IV.B1 限幅 4.54 mrad/s、98/81 urad/s^2）
%   20:00 释放；20:00~25:00 禁止喷气 5 min；25:00 起消旋，X/Y<0.01 deg/s 后
%   保持 Z 轴 -3.666 mrad/s 视轴保护自旋；27:30 起置零 Z 并机动回对地姿态；约 16 min 后恢复通信。
p = cas_prm();
I = p.I;
dt = 0.5; tf = 2400;
N = round(tf/dt) + 1;
t = (0:N-1)'*dt;
rt = zeros(N,3); th = zeros(N,3); tq = zeros(N,3); ac = zeros(N,3);
fl = zeros(N,3);
al = p.rcs_acc(:); wl = p.rcs_rate(:);
% 释放前机动（角度按图 13 速率曲线积分得到，[R]）
v1 = [0.133; 0.971; 0]; t1 = 450;
% 释放时刻与禁控
tr = 1200; ti = 300;
pk = [-0.83; 0.44; 0.106]*pi/180;          % P：释放瞬间峰值角速度（符号取自图 13）
w0 = [-12.6e-3; 6.0e-3; 1.85e-3];          % R：图 13 释放后刚体角速度
ky = I(2,2)*log(6.0/2.0)/ti;               % R：使 Y 轴 5 min 内 6 -> 2 mrad/s 的耗散系数
ps = -3.666e-3;                             % P：视轴保护自旋
% 回程机动（图 13：X -2.5、Y -2.2 mrad/s，至 02:15 结束）
vr = [-2.5e-3; -2.2e-3; 0]; t3 = 1650;
[e1, s1w, s1a] = eax(v1, wl, al);
er = vr/norm(vr);
s3a = min(al(1:2)./abs(er(1:2)));
s3w = norm(vr);
th3 = s3w*(450 - s3w/s3a);
w = zeros(3,1);
md = 0; td = NaN; tz = NaN;
for k = 1:N-1
    tk = t(k);
    a = zeros(3,1);
    if tk < tr
        [ws, as] = trp(norm(v1), s1w, s1a, tk - t1);
        w = e1*ws; a = e1*as;
    elseif tk < tr + ti
        if md == 0
            w = w0; md = 1;
        end
        H = I*w;
        td_ = ky*(H*(H'*w)/(H'*H) - w);
        wd = I\(-cross(w, H) + td_);
        w = w + dt*wd;
        a = zeros(3,1);
    elseif md < 3
        md = 2;
        wt = [0; 0; ps];
        a = min(max(-0.05*(w - wt), -al), al);
        w = w + dt*a;
        tq(k,:) = (I*a)';
        if abs(w(1)) < 0.01*pi/180 && abs(w(2)) < 0.01*pi/180 && isnan(td)
            td = tk;
        end
        if tk >= t3 - 20
            md = 3;
        end
    else
        if abs(w(3)) > 1e-9 && isnan(tz)
            a = [-0.05*w(1:2); -sign(w(3))*min(al(3), abs(w(3))/dt)];
            a(1:2) = min(max(a(1:2), -al(1:2)), al(1:2));
            w = w + dt*a;
            if abs(w(3)) < 1e-6
                w(3) = 0; tz = tk;
            end
        else
            [ws, as] = trp(th3, s3w, s3a, tk - tz);
            w = er*ws; a = er*as;
        end
        tq(k,:) = (I*a)';
    end
    ac(k,:) = a';
    rt(k+1,:) = w';
    th(k+1,:) = th(k,:) + dt*rt(k,:);
end
tq(N,:) = tq(N-1,:);
ia = t > tr;
fl(ia,:) = repmat((pk - w0)', sum(ia), 1).*repmat(exp(-(t(ia) - tr - dt)/4), 1, 3);
rm = rt + fl;                               % 遥测角速度 = 刚体 + 释放瞬间挠性/晃动瞬态
rn = sqrt(sum(rm.^2, 2));
ir = round(tr/dt) + 1;
ie = round((tr + ti)/dt) + 1;
r.t = t; r.th = th; r.rt = rm; r.tq = tq; r.rn = rn; r.ac = ac;
r.mass = 320; r.vsep = 0.39; r.rpm = 8.1;
r.r0 = max(rn(t > tr))*180/pi;
r.pk = max(abs(rm(t > tr & t < tr + 10, :)), [], 1)*180/pi;
r.rpre = max(max(abs(rt(ir-120:ir-1,:))))*180/pi;
[~, ~, T1] = trp(norm(v1), s1w, s1a, 0);
r.tset = (tr - (t1 + T1))/60;
r.y5 = abs(rt(ie,2));
r.x5 = abs(rt(ie,1));
r.tdmp = (td - tr)/60;
iz = find(t >= tr + ti + 120 & t < t3 - 20);
r.zs = max(abs(rt(iz,3) - ps));
[~, ~, T3] = trp(th3, s3w, s3a, 0);
r.tlink = (tz + T3 - tr)/60;
r.amax = max(max(abs(ac(t >= tr + ti, :)) - repmat(al', sum(t >= tr + ti), 1)));
H1 = I*rt(ir+1,:)'; H2 = I*rt(ie,:)';
r.herr = abs(norm(H2) - norm(H1))/norm(H1);
r.hmag = norm(H1);
r.max_tq = max(abs(tq(:)));


function [e, ws, as] = eax(v, wl, al)
% 本征轴机动：沿 e 方向的标量限幅取各轴限幅的最小折算值。
e = v/norm(v);
ix = abs(e) > 1e-12;
ws = min(wl(ix)./abs(e(ix)));
as = min(al(ix)./abs(e(ix)));
