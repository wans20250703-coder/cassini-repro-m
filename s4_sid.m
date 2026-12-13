function r = s4_sid()
% S4_SID 星识别暂停期间的纯陀螺姿态外推误差（剩余零偏 + 白噪声，欧拉积分）。
% 随机数：rnd_n 种子 6269（Python 版为 numpy PCG64 种子 6269，序列不同）。
ur = 1e-6;
dt = 0.1; N = 3601;
t = (0:N-1)'*dt;
tb = [0.014 -0.011 0.009]*ur;
eb = [0.013 -0.010 0.0085]*ur;
rb = tb - eb;
z = rnd_n(3*N, 6269);
nz = reshape(z, 3, N)';
mr = repmat(rb, N, 1) + 0.040*ur*nz;
ae = zeros(N,3);
for i = 1:N-1
    ae(i+1,:) = ae(i,:) + mr(i,:)*dt;
end
en = sqrt(sum(ae.^2, 2));
r.t = t; r.rate = mr; r.ae = ae; r.en = en; r.rb = rb;
r.fin = en(N);
r.mx = max(en);
e90 = mean(en(t >= 85 & t <= 95));
e360 = mean(en(t >= 350 & t <= 360));
r.gr = e360/max(e90, 1e-30);
