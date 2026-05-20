clc; clear; close all;

%% ============================================================
%  QUESTION 1: Sampling & Reconstruction system (ZOH + ideal filter)
%  Given:
%     x(t) = 4/(wm*pi*t^2) * sin^2(wm t) * cos(wm t) * sin(2 wm t)
%     wm = 3*pi
%     t in [0.2, 3]
%% ============================================================

%% Q1.a  Plot x(t)
wm = 3*pi;
t1 = 0.2 : 1e-2 : 3;

x1 = 4./(wm*pi*t1.^2) .* (sin(wm*t1)).^2 .* cos(wm*t1) .* sin(2*wm*t1);

figure;
plot(t1, x1, 'LineWidth', 1.5);
grid on;
xlabel('t [sec]'); ylabel('x(t)');
title('Q1.a: Signal x(t)');

%% Q1.b  Numerical CTFT magnitude |X(w)| in w in [-17pi, 17pi]
% (robust: no need closed-form)
w = linspace(-17*pi, 17*pi, 6000);        % frequency grid
E = exp(-1j*(w(:) * t1));                 % size: length(w) x length(t1)
Xw = trapz(t1, E .* (ones(length(w),1)*x1), 2);   % integral over t

figure;
plot(w, abs(Xw)/max(abs(Xw)), 'LineWidth', 1.8);  % normalized magnitude
grid on;
xlabel('\omega'); ylabel('|X(\omega)| (normalized)');
title('Q1.b: Numerical |X(\omega)|');
xlim([-17*pi 17*pi]);

%% Q1.c  Estimate w_max and choose ws, Ts; sample and ZOH
% Estimate w_max as last frequency where magnitude is above small threshold
magX = abs(Xw);
thr = 1e-3 * max(magX);
idx_nz = find(magX > thr);
wmax_est = max(abs(w(idx_nz)));

ws = 2*wmax_est;              % Nyquist choice
Ts = 2*pi/ws;

fprintf('\nQ1.c:\nEstimated wmax = %.4f\nChosen ws = %.4f\nTs = %.6f\n', wmax_est, ws, Ts);

% sample times on [0,3] (same interval as the question's system)
t0 = 0; tEnd = 3;
t_dense = linspace(t0, tEnd, 6000);

% stable x(t) evaluation on [0,3] (use same formula; avoid t=0 by sinc-form)
% sinc form: sin(wm t)/(wm t) = sinc((wm/pi)t)
x_fun = @(t) (4*wm/pi) .* (sinc((wm/pi).*t)).^2 .* cos(wm.*t) .* sin(2*wm.*t);

x_dense = x_fun(t_dense);

n = ceil(t0/Ts) : floor(tEnd/Ts);
tn = n*Ts;
xn = x_fun(tn);

% ZOH
x_zoh = zeros(size(t_dense));
for ii = 1:length(tn)
    idx = (t_dense >= tn(ii)) & (t_dense < tn(ii)+Ts);
    x_zoh(idx) = xn(ii);
end

figure;
plot(t_dense, x_dense, 'LineWidth', 1.6); hold on;
stem(tn, xn, 'filled');
plot(t_dense, x_zoh, '--', 'LineWidth', 1.6);
grid on;
xlabel('t [sec]'); ylabel('Amplitude');
title('Q1.c: x(t), samples, and ZOH');
legend('x(t)','samples','x_{ZOH}(t)','Location','best');

%% Q1.d  Plot |X_ZOH(w)| (replicas + ZOH sinc envelope)
% Use numerical X(w) from Q1.b as "baseband" and create replicas via interpolation
X_interp = @(ww) interp1(w, Xw, ww, 'linear', 0);     % outside range -> 0

Krep = 6;                           % number of replicas to include
Xrep = zeros(size(w));
for krep = -Krep:Krep
    Xrep = Xrep + X_interp(w - krep*ws);
end

% ZOH frequency response magnitude factor: sinc(w*Ts/(2*pi))
Hzoh = sinc( (w*Ts)/(2*pi) );       % MATLAB sinc uses sin(pi x)/(pi x)
Xzoh_w = Hzoh .* Xrep;

figure;
plot(w, abs(Xzoh_w)/max(abs(Xzoh_w)), 'LineWidth', 1.8);
grid on;
xlabel('\omega'); ylabel('|X_{ZOH}(\omega)| (normalized)');
title('Q1.d: Numerical |X_{ZOH}(\omega)|');
xlim([-17*pi 17*pi]);

%% Q1.e  Apply ideal reconstruction filter H(w) and reconstruct x_rec(t)
% Given in question:
% H(w) = exp(j*w*T0/ws) / sinc(w/ws)  for |w| <= ws/2, else 0
% In standard ZOH compensation, we use:
% H(w) = exp(j*w*Ts/2) / sinc(w*Ts/(2*pi)) within |w|<=ws/2
Hrec = zeros(size(w));
pass = abs(w) <= ws/2;
Hrec(pass) = exp(1j*w(pass)*Ts/2) ./ sinc((w(pass)*Ts)/(2*pi));

Xrec_w = Hrec .* Xzoh_w;

% Inverse CTFT numerically:
% x_rec(t) = (1/2pi) * ∫ X_rec(w) e^{jwt} dw
% Compute on t_dense (vectorized but manageable)
W = w(:);
Xcol = Xrec_w(:);
x_rec = zeros(size(t_dense));
for it = 1:length(t_dense)
    x_rec(it) = real( (1/(2*pi)) * trapz(W, Xcol .* exp(1j*W*t_dense(it))) );
end

figure;
plot(t_dense, x_dense, 'LineWidth', 1.6); hold on;
plot(t_dense, x_rec, '--', 'LineWidth', 1.6);
grid on;
xlabel('t [sec]'); ylabel('Amplitude');
title('Q1.e: Original vs reconstructed (ideal filter after ZOH)');
legend('x(t)','x_{rec}(t)','Location','best');

err1 = mean(abs(x_dense - x_rec));
fprintf('Q1.e: mean(|x - x_rec|) = %.6f\n', err1);

%% Q1.f  (Text for report)
% You write: exact reconstruction is possible only if ws >= 2*wmax
% AND the ideal reconstruction filter is applied; otherwise distortion/aliasing.

%% Q1.g  Repeat with ws = 9*wm (as asked)
ws2 = 9*wm;
Ts2 = 2*pi/ws2;

n2  = ceil(t0/Ts2) : floor(tEnd/Ts2);
tn2 = n2*Ts2;
xn2 = x_fun(tn2);

x_zoh2 = zeros(size(t_dense));
for ii = 1:length(tn2)
    idx = (t_dense >= tn2(ii)) & (t_dense < tn2(ii)+Ts2);
    x_zoh2(idx) = xn2(ii);
end

% Build Xzoh2(w)
Xrep2 = zeros(size(w));
for krep = -Krep:Krep
    Xrep2 = Xrep2 + X_interp(w - krep*ws2);
end
Hzoh2 = sinc((w*Ts2)/(2*pi));
Xzoh2_w = Hzoh2 .* Xrep2;

% Reconstruction filter for ws2
Hrec2 = zeros(size(w));
pass2 = abs(w) <= ws2/2;
Hrec2(pass2) = exp(1j*w(pass2)*Ts2/2) ./ sinc((w(pass2)*Ts2)/(2*pi));
Xrec2_w = Hrec2 .* Xzoh2_w;

x_rec2 = zeros(size(t_dense));
W = w(:); Xcol2 = Xrec2_w(:);
for it = 1:length(t_dense)
    x_rec2(it) = real( (1/(2*pi)) * trapz(W, Xcol2 .* exp(1j*W*t_dense(it))) );
end

figure;
plot(t_dense, x_dense, 'LineWidth', 1.6); hold on;
plot(t_dense, x_rec2, '--', 'LineWidth', 1.6);
grid on;
xlabel('t [sec]'); ylabel('Amplitude');
title('Q1.g: Reconstruction with \omega_s = 9\omega_m');
legend('x(t)','x_{rec}(t)','Location','best');

err2 = mean(abs(x_dense - x_rec2));
fprintf('Q1.g: ws = 9*wm => mean(|x - x_rec|) = %.6f\n', err2);



%% QUESTION 2: Non-uniform sampling of a periodic signal (A–F)
% x(t) = 5 cos(wA t) - 3 sin(wB t)
% wA = 2pi/5, wB = pi/7, period T0 = 70

w1 = 2*pi/5;
w2 = pi/7;

T = 70;
w_basic = 2*pi/T;

x = @(t) 5*cos(w1*t) - 3*sin(w2*t);

t_cont = linspace(0,T,5000);
x_cont = x(t_cont);

%% Fourier parameters 15

M = 15;
kk = -(M-1)/2:(M-1)/2;   % -7 ... 7
N = M;

%% Q2.a Uniform sampling

Ts = T/N;
n = 0:N-1;

t_u = n*Ts;
x_u = x(t_u);

figure;
plot(t_cont,x_cont,'k','LineWidth',1.3); hold on;
stem(t_u,x_u,'filled');
grid on;
title('Section A: Uniform sampling (15 samples)');
xlabel('t [sec]');
ylabel('Amplitude');
legend('x(t)','samples');

%% Q2.b Fourier coefficients

F_u = exp(1j*t_u(:)*(kk*w_basic));
a_u = F_u\x_u(:);

fprintf('Section B: cond(F_uniform) = %.3g\n',cond(F_u));

%% Q2.c Reconstruction uniform

k_real = [-14 -5 -1 1 5 14];
K_real = length(k_real);

F_real = exp(1j*t_u(:)*(k_real*w_basic));
a_real = F_real\x_u(:);

x_rec_u = zeros(size(t_cont));
for i = 1:K_real
    x_rec_u = x_rec_u + a_real(i)*exp(1j*k_real(i)*w_basic*t_cont);
end
x_rec_u = real(x_rec_u);

figure;
plot(t_cont,x_cont,'k','LineWidth',1.3); hold on;
plot(t_cont,x_rec_u,'--','LineWidth',1.3);
grid on;
title('Section C: reconstruction from uniform samples');
xlabel('t [sec]');
ylabel('Amplitude');
legend('x(t)','reconstructed');

%% Q2.d Random sampling

t_r = sort(T*rand(N,1));
x_r = x(t_r);

figure;
plot(t_cont,x_cont,'k','LineWidth',1.3); hold on;
stem(t_r,x_r,'filled');
grid on;
title('Section D: Random sampling (15 samples)');
xlabel('t [sec]');
ylabel('Amplitude');
legend('x(t)','samples');

F_r = exp(1j*t_r*(kk*w_basic));
a_r = F_r\x_r;

x_rec_r = zeros(size(t_cont));
for i = 1:M
    x_rec_r = x_rec_r + a_r(i)*exp(1j*kk(i)*w_basic*t_cont);
end
x_rec_r = real(x_rec_r);

figure;
plot(t_cont,x_cont,'k','LineWidth',1.3); hold on;
plot(t_cont,x_rec_r,'--','LineWidth',1.3);
grid on;
title('Section D: Reconstruction from random samples');
xlabel('t [sec]');
ylabel('Amplitude');
legend('x(t)','reconstructed');

fprintf('Section D: cond(F_random) = %.3g\n',cond(F_r));

%% Q2.e Uniform sampling with jitter

eps = 0.01*(2*rand(N,1)-1);

t_u_j = t_u(:) + eps;
x_u_j = x(t_u_j);

figure;
plot(t_cont,x_cont,'k','LineWidth',1.3); hold on;
stem(t_u_j,x_u_j,'filled');
grid on;
title('Section E: Uniform sampling with jitter');
xlabel('t [sec]');
ylabel('Amplitude');
legend('x(t)','samples');

F_u_j = exp(1j*t_u_j*(kk*w_basic));
a_u_j = F_u_j\x_u_j;

x_rec_u_j = zeros(size(t_cont));
for i = 1:M
    x_rec_u_j = x_rec_u_j + a_u_j(i)*exp(1j*kk(i)*w_basic*t_cont);
end
x_rec_u_j = real(x_rec_u_j);

figure;
plot(t_cont,x_cont,'k','LineWidth',1.3); hold on;
plot(t_cont,x_rec_u_j,'--','LineWidth',1.3);
grid on;
title('Section E: Reconstruction (uniform + jitter)');
xlabel('t [sec]');
ylabel('Amplitude');
legend('x(t)','reconstructed');

t_r_j = t_r + eps;
x_r_j = x(t_r_j);

figure;
plot(t_cont,x_cont,'k','LineWidth',1.3); hold on;
stem(t_r_j,x_r_j,'filled');
grid on;
title('Section E: Random sampling with jitter');
xlabel('t [sec]');
ylabel('Amplitude');
legend('x(t)','samples');

F_r_j = exp(1j*t_r_j*(kk*w_basic));
a_r_j = F_r_j\x_r_j;

x_rec_r_j = zeros(size(t_cont));
for i = 1:M
    x_rec_r_j = x_rec_r_j + a_r_j(i)*exp(1j*kk(i)*w_basic*t_cont);
end
x_rec_r_j = real(x_rec_r_j);

figure;
plot(t_cont,x_cont,'k','LineWidth',1.3); hold on;
plot(t_cont,x_rec_r_j,'--','LineWidth',1.3);
grid on;
title('Section E: Reconstruction (random + jitter)');
xlabel('t [sec]');
ylabel('Amplitude');
legend('x(t)','reconstructed');

%% Q2.f Overdetermined system 40 sample

N2 = 40;

k_ls = -14:14;
K_ls = length(k_ls);

t_ls = sort(T*rand(N2,1));
x_ls = x(t_ls);

F_ls = exp(1j*t_ls*(k_ls*w_basic));
a_ls = F_ls\x_ls;

x_rec_ls = zeros(size(t_cont));
for i = 1:K_ls
    x_rec_ls = x_rec_ls + a_ls(i)*exp(1j*k_ls(i)*w_basic*t_cont);
end
x_rec_ls = real(x_rec_ls);

figure;
plot(t_cont,x_cont,'k','LineWidth',1.3); hold on;
plot(t_cont,x_rec_ls,'--','LineWidth',1.3);
stem(t_ls,x_ls,'filled');
grid on;
title('Section F: Reconstruction (40 samples, LS)');
xlabel('t [sec]');
ylabel('Amplitude');
legend('x(t)','reconstructed','samples');

fprintf('Section F: cond(F_40_random) = %.3g\n',cond(F_ls));
