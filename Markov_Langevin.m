% coupled_ode_example
clc; clear;
close all;
tspan1 = [0, 100];
y0 = [100000, 0, 0, 0];
alpha = 0.00006;
beta = 100;
r = 0.01;
gamma = 0.02;
K = 1000000;
Fs = 25;
Fi = 45;
delt = 0.1;

%% This is the Markov Chain trial for the entire system, it did not work. 

y_arr = [];
y = [K 0 0 0 1];
y_arr = [y_arr; y];

T = [1 - alpha*delt*(y(2) + y(4)) + r*delt*(1-(y(1) + y(2) + y(3) + y(4))/K) beta*delt/(y(3) + y(4) + 1) 0 0 0;
    alpha*delt*(y(2) + y(4)) 1 - beta*delt/(y(3) + y(4) + 1) + r*delt*(1-(y(1) + y(2) + y(3) + y(4))/K) 0 0 0;
    0 0 1 - gamma*delt - alpha*delt*(y(2) + y(4)) + r*delt*(1-(y(1) + y(2) + y(3) + y(4))/K) beta*delt/(y(3) + y(4) + 1) Fs*delt;
    0 0 alpha*delt*(y(2) + y(4)) 1 - gamma*delt - beta*delt/(y(3) + y(4) + 1) + r*delt*(1-(y(1) + y(2) + y(3) + y(4))/K) Fi*delt;
    0 0 0 0 1];

for i=1:10
    y = y*T;

    T = [1 - alpha*delt*(y(2) + y(4)) + r*delt*(1-(y(1) + y(2) + y(3) + y(4))/K) beta*delt/(y(3) + y(4) + 1) 0 0 0;
    alpha*delt*(y(2) + y(4)) 1 - beta*delt/(y(3) + y(4) + 1) + r*delt*(1-(y(1) + y(2) + y(3) + y(4))/K) 0 0 0;
    0 0 1 - gamma*delt - alpha*delt*(y(2) + y(4)) + r*delt*(1-(y(1) + y(2) + y(3) + y(4))/K) beta*delt/(y(3) + y(4) + 1) Fs*delt;
    0 0 alpha*delt*(y(2) + y(4)) 1 - gamma*delt - beta*delt/(y(3) + y(4) + 1) + r*delt*(1-(y(1) + y(2) + y(3) + y(4))/K) Fi*delt;
    0 0 0 0 1];
    
    y_arr = [y_arr; y];
end

%% Markov Chain for the smaller only river process

y0 = [10000, 0];
beta = beta/10;
y_arr = [];

T_new = [1 - alpha*delt*(y(2)) + r*delt*(1-(y(1) + y(2))/K) beta*delt;
    alpha*delt*(y(2)) 1 - beta*delt + r*delt*(1-(y(1) + y(2))/K)];

y = y0;
for i=1:1000
    y = y*T_new;

    T_new = [1 - alpha*delt*(y(2)) + r*delt*(1-(y(1) + y(2))/K) beta*delt;
    alpha*delt*(y(2)) 1 - beta*delt + r*delt*(1-(y(1) + y(2))/K)];
    
    y_arr = [y_arr; y];
end

%% We can also take the approach of the chemical langevin equation
% Define Fs(t) as narrow Gaussian pulses
tspan1 = [0 100];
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
amps = [6 4 15 23];
sigma = 0.5;

for i = 1:length(centers)
    Fi_vec = Fi_vec + amps(i) * exp(-(tvec - centers(i)).^2 / (2 * sigma^2));
end

K = 1000000;
y0 = [K, 0, 0, 0];
alpha = 0.00006;
beta = 100;
r = 0.01;
gamma = 0.02;

close;
figure;

rng("shuffle");

for i = 1:100

    n1 = rand(3, 1);
    n2 = rand(3, 1);
    n3 = rand(5, 1);
    n4 = rand(5, 1);

    [t, y] = ode23s(@(t, y) LMS(t, y, alpha, beta, r, K, Fs_vec, gamma, Fi_vec, tvec, n1, n2, n3, n4), tspan1, y0);

subplot(2, 2, 1)
plot(t, y(:,1), "LineWidth", 1); title('R_S');
hold on
subplot(2, 2, 2)
plot(t, y(:,2), "LineWidth", 1); title('R_I');
hold on
subplot(2, 2, 3)
plot(t, y(:,3), "LineWidth", 1); title('L_S');
hold on
subplot(2, 2, 4)
plot(t, y(:,4), "LineWidth", 1); title('L_I');
hold on

end

function dydt = LMS(t, y, alpha, beta, r, K, Fs_vec, gamma, Fi_vec, tvec, n1, n2, n3, n4)
    Fs = interp1(tvec, Fs_vec, t, 'linear', 0);  % interpolated Fs at time t
    Fi = interp1(tvec, Fi_vec, t, 'linear', 0);  % interpolated Fi at time t

    dt = 0.0193;
    dydt = zeros(4, 1);
    TCB = y(1) + y(2) + y(3) + y(4);
    dydt(1) = -alpha*y(1)*(y(2) + y(4)) + beta*(y(2))/(y(3) + y(4) + 1) + r*(1 - TCB/K)*y(1) - sqrt(alpha*y(1)*(y(2) + y(4))*dt)*n1(1) + sqrt(beta*(y(2))/(y(3) + y(4) + 1)*dt)*n1(2) + sqrt(abs(r*(1 - TCB/K)*y(1))*dt)*n1(3);
    dydt(2) = alpha*y(1)*(y(2) + y(4)) - beta*(y(2))/(y(3) + y(4) + 1) + r*(1 - TCB/K)*y(2) + sqrt(alpha*y(1)*(y(2) + y(4))*dt)*n2(1) - sqrt(beta*(y(2))/(y(3) + y(4) + 1)*dt)*n2(2) + sqrt(abs(r*(1 - TCB/K)*y(1))*dt)*n2(3);
    dydt(3) = Fs - gamma*y(3) - alpha*y(3)*(y(2) + y(4)) + beta*(y(4))/(y(3) + y(4) + 1) + r*(1 - TCB/K)*y(3) + sqrt(Fs*dt)*n3(1) - sqrt(gamma*y(3)*dt)*n3(2) - sqrt(alpha*y(3)*(y(2) + y(4))*dt)*n3(3) + sqrt(beta*(y(4))/(y(3) + y(4) + 1)*dt)*n3(4) + sqrt(abs(r*(1 - TCB/K)*y(3))*dt)*n3(5);
    dydt(4) = Fi - gamma*y(4) + alpha*y(3)*(y(2) + y(4)) - beta*(y(4))/(y(3) + y(4) + 1) + r*(1 - TCB/K)*y(4) + sqrt(Fi*dt)*n4(1) - sqrt(gamma*y(4)*dt)*n4(2) + sqrt(alpha*y(3)*(y(2) + y(4))*dt)*n4(3) - sqrt(beta*(y(4))/(y(3) + y(4) + 1)*dt)*n4(4) + sqrt(abs(r*(1 - TCB/K)*y(3))*dt)*n4(5);
end
