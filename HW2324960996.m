%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% FIDAA ABU ASSA
% ID: 324960996
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% =======================
% Question 1 – סעיף א
% =======================

N = 30;
n = 0:N-1;

theta1 = pi/11.25;
theta2 = pi/3;

% Signals
s = 3*cos(theta1*n);
v = 5*sin(theta2*n);
x = s + v;

% -------- Time domain plots --------
figure;
plot(n, x, 'k', 'LineWidth', 1.5); hold on;
plot(n, s, 'b--', 'LineWidth', 1.2);
plot(n, v, 'r:', 'LineWidth', 1.2);
grid on;
xlabel('n');
ylabel('Amplitude');
legend('x[n]', 's[n]', 'v[n]');
title('Time Domain Signals');

% -------- DFT --------
Sd = fft(s);
Vd = fft(v);
Xd = fft(x);

k = 0:N-1;

% -------- Frequency domain plots --------
figure;
stem(k, abs(Xd), 'k', 'filled'); hold on;
stem(k, abs(Sd), 'b');
stem(k, abs(Vd), 'r');
grid on;
xlabel('k');
ylabel('Magnitude');
legend('|X^d[k]|', '|S^d[k]|', '|V^d[k]|');
title('DFT Magnitudes');


%% =======================
% Question 1 – סעיף ב
% =======================

Xd = fft(x, N);

% Zero padding
Nz = 45;
xz = [x zeros(1, Nz-N)];
Xzd = fft(xz, Nz);

k1 = 0:N-1;
k2 = 0:Nz-1;

f1 = k1 / N;
f2 = k2 / Nz;

figure;
stem(f1, abs(Xd), 'filled'); hold on;
stem(f2, abs(Xzd));
grid on;
xlabel('Normalized frequency  k/N');
ylabel('Magnitude');
legend('|X^d[k]| (N=30)', '|X_z^d[k]| (N=45)');
title('DFT magnitude: original vs zero-padded');


%% =======================
% Question 1 – סעיף ג
% =======================

n2 = 0:Nz-1;
s2 = 3*cos(theta1*n2);
v2 = 5*sin(theta2*n2);
x2 = s2 + v2;

X2d = fft(x2, Nz);

f2 = (0:Nz-1) / Nz;

figure;
stem(f1, abs(Xd), 'filled'); hold on;
stem(f2, abs(X2d));
grid on;
xlabel('Normalized frequency  k/N');
ylabel('Magnitude');
legend('|X^d[k]| (N=30)', '|X_2^d[k]| (N=45)');
title('DFT magnitude: original vs extended signal');


%% =======================
% Energy check (Parseval)
% =======================

E_time_x = sum(abs(x).^2);
E_freq_x = (1/N) * sum(abs(Xd).^2);

disp('Energy of x in time domain:');
disp(E_time_x);

disp('Energy of x in frequency domain:');
disp(E_freq_x);

E_time_xz = sum(abs(xz).^2);
E_freq_xz = (1/Nz) * sum(abs(Xzd).^2);

disp('Energy of xz in time domain:');
disp(E_time_xz);

disp('Energy of xz in frequency domain:');
disp(E_freq_xz);


%% =======================
% Question 1 – סעיף ה
% =======================

theta = linspace(0, 2*pi, 1000);
H1 = (1/3)*(1 + exp(-1j*theta) + exp(-1j*2*theta));

Xd_mag = abs(Xd) / max(abs(Xd));
H1_mag = abs(H1) / max(abs(H1));

theta_k = 2*pi*(0:N-1)/N;

figure;
plot(theta, H1_mag, 'LineWidth', 2); hold on;
stem(theta_k, Xd_mag, 'filled');
grid on;
xlabel('\theta [rad]');
ylabel('Normalized Magnitude');
legend('|H_1^f(\theta)|', '|X^d[k]|');
title('DTFT of h_1[n] and DFT of x[n]');


%% =======================
% Moving average system
% =======================

h1 = (1/3)*[1 1 1];
y1 = conv(x, h1);
y1 = y1(1:N);

Y1d = fft(y1, N);

Y1d_mag = abs(Y1d) / max(abs(Y1d));

figure;
stem(theta_k, Xd_mag, 'filled'); hold on;
stem(theta_k, Y1d_mag, 'r', 'filled');
grid on;
xlabel('\theta [rad]');
ylabel('Normalized Magnitude');
legend('|X^d[k]|', '|Y_1^d[k]|');
title('DFT of input and output signals');


%% =======================
% Time domain – all signals
% =======================

figure;
plot(n, s, 'b','LineWidth',1.5); hold on;
plot(n, v, 'r','LineWidth',1.5);
plot(n, x, 'k','LineWidth',1.5);
plot(n, y1,'m','LineWidth',1.5);
grid on;
xlabel('n');
ylabel('Amplitude [V]');
title('All signals - time domain');
legend('s[n]','v[n]','x[n]','y_1[n]');


%% =======================
% Question 1 – סעיף ו
% =======================

h2 = [1 1];

theta = linspace(0, 2*pi, 1000);
H2 = abs(1 + exp(-1j*theta));
H2 = H2 / max(H2);

Xmag = abs(Xd) / max(abs(Xd));

figure;
plot(theta, H2, 'b', 'LineWidth', 2); hold on;
stem(theta_k, Xmag, 'r', 'filled');
grid on;
xlabel('\theta [rad]');
ylabel('Normalized Magnitude');
legend('|H_2^f(\theta)|', '|X[k]|');
title('DTFT of h_2[n] and DFT of x[n]');


%% =======================
% System h2[n] = [1 1]
% =======================

x_shift = [0 x(1:end-1)];
y2 = x + x_shift;

Y2 = fft(y2, N);
Y2mag = abs(Y2) / max(abs(Y2));

figure;
stem(theta_k, Xmag, 'b', 'filled'); hold on;
stem(theta_k, Y2mag, 'r', 'filled');
grid on;
xlabel('\theta [rad]');
ylabel('Normalized Magnitude');
legend('|X^d[k]|', '|Y_2^d[k]|');
title('DFT of input and output signals');


%% =======================
% Time domain – system h2
% =======================

figure;
plot(n, s, 'b', 'LineWidth', 1.5); hold on;
plot(n, v, 'r', 'LineWidth', 1.5);
plot(n, x, 'k', 'LineWidth', 1.5);
plot(n, y2, 'm', 'LineWidth', 1.5);
grid on;
xlabel('n');
ylabel('Amplitude [V]');
title('All signals - time domain');
legend('s[n]', 'v[n]', 'x[n]', 'y_2[n]');


%% =======================
% Question 2– inverse system
% =======================

load('data2025.mat');

N = length(y_test);

Ytest_d = fft(y_test, N);
Yz_d    = fft(y_z, N);
Xtest_d = fft(x_test, N);

epsilon = 1e-6;
H3_d = Xtest_d ./ (Ytest_d - Yz_d + epsilon);

h3 = real(ifft(H3_d));

figure;
plot(h3);
xlabel('n');
ylabel('h_3[n]');
title('Impulse response of the inverse LTI system');
grid on;


%% =======================
% Signal reconstruction
% =======================

Y_d = fft(y, N);
Y0_d = Y_d - Yz_d;
Xrec_d = Y0_d .* H3_d;
x_rec = real(ifft(Xrec_d));

figure;
plot(x_rec);
xlabel('n');
ylabel('x_{rec}[n]');
title('Reconstructed signal x_{rec}[n]');
grid on;

fs = 44100;
soundsc(x_rec, fs);
