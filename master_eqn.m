clc; close all; clear;

%% Parameters

alpha = 0.02;   % gene transfer rate
beta = 0.1;        % gene loss rate
r = 0.02;          % logistic growth rate
K = 10;          % carrying capacity

Nmax = 2*K;        % max population for safety
dt = 0.1;          % This is the timestep
T = 100;         % total interval
steps = T / dt; % number of steps

%% Probability Grid

P = zeros(Nmax+1, Nmax+1);
P(K+1, 2) = 1;

for step = 1:steps
    P_new = zeros(size(P));
    
    for nI = 0:Nmax
        for nS = 0:Nmax
            
            i = nS + 1;
            j = nI + 1;
            
            % Birth RS from (nS-1, nI)
            inflow = 0;

            if nS >= 1
                inflow = inflow + r*(nS - 1)*(1 - (nS - 1 + nI)/(K))*P(i-1, j);
            end

            % Birth RI from (nS, nI-1)
            if nI >= 1
                inflow = inflow + r * (nI-1) * (1 - (nS + nI - 1)/(K)) * P(i, j-1) ;
            end

            % Gene transfer from (nS+1, nI-1)
            if nI >= 1 && nS + 1 <= Nmax
                inflow = inflow + alpha * (nS + 1) * (nI - 1) * P(i+1, j-1);
            end

            % Gene loss from (nS-1, nI+1)
            if nS >= 1 && nI + 1 <= Nmax
                inflow = inflow + beta * (nI + 1) * P(i-1, j+1);
            end

            % Outflow from (nS, nI)
            outflow = (r * nS * (1 - (nS + nI)/K) + r * nI * (1 - (nS + nI)/K) + alpha * nS * nI + beta * nI) * P(i, j);
            
            P_new(i, j) = P(i, j) + dt * (inflow - outflow);

        end
    end

    % Normalize to avoid drift
    P_new(P_new(:, :)<0) = 0;
    P_new = P_new / sum(P_new(:));
    P = P_new;

    figure(1);
    imagesc(P), colorbar, title('Final Probability Distribution (R_S vs R_I)');
    xlabel('R_I'), ylabel('R_S')
    % pause(1)
end

%% Plots

imagesc(P), colorbar, title('Final Probability Distribution (R_S vs R_I)');
xlabel('R_I'), ylabel('R_S')

RI_marginal = sum(P, 1); 
figure;
bar(0:Nmax, RI_marginal);
xlabel('R_I'), ylabel('Probability');
title('Marginal Distribution over R_I');
