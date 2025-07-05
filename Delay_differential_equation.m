clc;
close all;
clear;

%
% Define Fs(t) as narrow Gaussian pulses
tspan1 = [0 100];
tvec = linspace(tspan1(1), tspan1(2), 1000);

Fs_vec = zeros(size(tvec));
centers = [0 20 50 80];
amps = [10 25 22 26];
sigma = 0.5;

for i = 1:length(centers)
    Fs_vec = Fs_vec + amps(i) * exp(-(tvec - centers(i)).^2 / (2 * sigma^2));
end

Fi_vec = zeros(size(tvec));
centers = [0 20 50 80];
amps = [6 4 15 23];
sigma = 0.5;

for i = 1:length(centers)
    Fi_vec = Fi_vec + amps(i) * exp(-(tvec - centers(i)).^2 / (2 * sigma^2));
end

K = 1000000;

y0 = [K, K, 0, 0];
alpha = 0.00006;

beta = 100;

r = 0.01;
gamma = 0.02;

history = @(t) y0;  % constant for t < 0
% Delay definition
delays = 10;  % only one delay

% Function handle including parameters
dde_rhs = @(t, y, Z) LMS(t, y, Z, alpha, beta, r, K, Fs_vec, gamma, Fi_vec, tvec);

% Time span
tspan = tspan1;

% Solve the DDE
sol = dde23(dde_rhs, delays, history, tspan);

% Plotting
figure;
subplot(2, 2, 1)
lw = 1.5;
plot(sol.x, sol.y(1, :), "LineWidth", lw); 
title("Non-AR River Bacteria")
ylabel("R_S(t)")
xlabel("time (t)")
% xlim([0, 10])

subplot(2, 2, 2)
plot(sol.x, sol.y(2, :), "LineWidth", lw); 
title("AR River Bacteria")
ylabel("R_I(t)")
xlabel("time (t)")
% xlim([0, 10])

subplot(2, 2, 3)
plot(sol.x, sol.y(3, :), "LineWidth", lw); 
title("Non-AR Land Bacteria")
ylabel("L_S(t)")
xlabel("time (t)")

subplot(2, 2, 4)
plot(sol.x, sol.y(4, :), "LineWidth", 2); 
title("AR Land Bacteria")
ylabel("L_I(t)")
xlabel("time (t)")

function dydt = LMS(t, y, Z, alpha, beta, r, K, Fs_vec, gamma, Fi_vec, tvec)
    Fs = interp1(tvec, Fs_vec, t-10, 'linear', 0);  % interpolated Fs at time t
    Fi = interp1(tvec, Fi_vec, t-10, 'linear', 0);  % interpolated Fi at time t
    
    dydt = zeros(4, 1);
    TCB = y(1) + y(2) + y(3) + y(4);

    dydt(1) = -alpha*y(1)*(y(2) + y(4)) + beta*(y(2))/(y(3) + y(4) + 1) + r*(1 - TCB/K)*y(1);
    dydt(2) = alpha*y(1)*(y(2) + y(4)) - beta*(y(2))/(y(3) + y(4) + 1) + r*(1 - TCB/K)*y(2);
    dydt(3) = Fs - gamma*y(3) - alpha*y(3)*(y(2) + y(4)) + beta*(y(4))/(y(3) + y(4) + 1) + r*(1 - TCB/K)*y(3);
    dydt(4) = Fi - gamma*y(4) + alpha*y(3)*(y(2) + y(4)) - beta*(y(4))/(y(3) + y(4) + 1) + r*(1 - TCB/K)*y(4);
end
