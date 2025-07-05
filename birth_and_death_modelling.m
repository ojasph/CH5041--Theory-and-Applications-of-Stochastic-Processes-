clc; 
clear;
close all;

%% 

N0 = 100;
k = 1;
F0 = 10;

A_molecules = zeros(10, 1);
A_molecules(1) = N0;

% Now just for 1 time step, we have:
% P = nchoosek( N0, 99 ) * ( exp ( - k * 1 ) ) ^ 99 * ( 1 - exp(- k * 1 ) ) ^ (N0 - 99);
% converted_molecules = P * N0;

% A_molecules(1) = A_molecules(1) - converted_molecules;
% A_molecules = update_time_step(A_molecules, F0);

A_molecules'

% Suppose 10% of molecules in each which are present react (for eg)

time_steps = 15;
figure(1);

for t = 1 : time_steps
     % P = nchoosek( N0, t ) * ( exp ( - k * t ) ) ^ 1 * ( 1 - exp(- k * 1 ) ) ^ (N0 - 1);
     plot(A_molecules)

     A_molecules = A_molecules - 0.3*(A_molecules); % You subtract the molecules which become B
     % A_molecules = A_molecules - A_molecules * exp (-k*t); 
     A_molecules = update_time_step(A_molecules, F0);
     A_molecules'
     
     pause(1)
     hold on
end

%% Markov Chain Modelling

k1 = 1; 
dt = 0.01;
k0 = 20;

T = [1 - k1*dt k1*dt 0;
    0 1 0;
    k0, 0, 1];

y_arr = [];
y = [100, 0, 0];

figure(2);

for i = 1 : 10
    y = y*T;
    y_arr = [y_arr; y];
    plot(y);
    pause(0.25);
    hold on
end



%% Helper Functions

function [updated_array] = update_time_step( array, v0 )

n = size(array, 1);
updated_array = zeros(size(array));

for i = 1:n-1
    updated_array(i+1) = array(i);
end

updated_array(1) = v0;

end
