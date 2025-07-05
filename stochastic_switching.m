clc; clear variables; close all;

%% Sample Code to see if killing more bacteria the response they cross a certain limit

tspan1 = [0, 100];
tvec = linspace(tspan1(1), tspan1(2), 1000);

Fs_vec = zeros(size(tvec));
centers = [0 20 50 80];
amps = [15 25 22 26];
sigma = 0.5;

for i = 1:length(centers)
    Fs_vec = Fs_vec + amps(i) * exp(-(tvec - centers(i)).^2 / (2 * sigma^2));
end

Fi_vec = zeros(size(tvec));
centers = [0 20 50 80];  
amps = [6 30 20 25];
sigma = 0.5;

for i = 1:length(centers)
    Fi_vec = Fi_vec + amps(i) * exp(-(tvec - centers(i)).^2 / (2 * sigma^2));
end

y0 = [100000, 0, 0, 0];
alpha = 0.00006;
beta = 100;
r = 0.01;
gamma = 0.02;
K = 1000000;

% Solve ODE
[t, y] = ode23s(@(t, y) LMS(t, y, alpha, beta, r, K, Fs_vec, gamma, Fi_vec, tvec), tspan1, y0);

% Plotting
figure(1)

subplot(3, 1, 1)
plot(t, y(:,2), "LineWidth", 1.25); 
title("AR microbe concentrations")
ylabel("R_I")
xlabel("t")
subplot(3, 1, 2)
plot(t, y(:,4), "LineWidth", 1.25); 
ylabel("L_I")
xlabel("t")
subplot(3, 1, 3)
plot(t, y(:, 2) + y(:,4), "LineWidth", 1.25);
hold on
plot(t, 0*y(:, 2) + 1e5, "LineWidth", 1.25);
legend('Total AR bacteria', 'Threshold Line')
ylabel("L_I + R_I")
xlabel("t")

%%

function [dydt] = LMS(t, y, alpha, beta, r, K, Fs_vec, gamma, Fi_vec, tvec)
    Fs = interp1(tvec, Fs_vec, t, 'linear', 0);  % interpolated Fs at time t
    Fi = interp1(tvec, Fi_vec, t, 'linear', 0);  % interpolated Fi at time t

    % if(y(2) + y(4) > 1e5)
        X = [100, 160];
        P = [0.4, 0.6];
        f = X(find(rand<cumsum(P),1,'first'));
        beta = f;
    % end

    dydt = zeros(4, 1);
    TCB = y(1) + y(2) + y(3) + y(4);
    dydt(1) = -alpha*y(1)*(y(2) + y(4)) + beta*(y(2))/(y(3) + y(4) + 1) + r*(1 - TCB/K)*y(1);
    dydt(2) = alpha*y(1)*(y(2) + y(4)) - beta*(y(2))/(y(3) + y(4) + 1) + r*(1 - TCB/K)*y(2);
    dydt(3) = Fs - gamma*y(3) - alpha*y(3)*(y(2) + y(4)) + beta*(y(4))/(y(3) + y(4) + 1) + r*(1 - TCB/K)*y(3);
    dydt(4) = Fi - gamma*y(4) + alpha*y(3)*(y(2) + y(4)) - beta*(y(4))/(y(3) + y(4) + 1) + r*(1 - TCB/K)*y(4);
end
