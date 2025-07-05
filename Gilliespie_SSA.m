clc;
close all;
clear variables;

gillespie_RiverOnly(0.01, 0.5, 0.02, 300, 100);

function gillespie_RiverOnly(alpha, beta, r, K, Tmax)
    RS = K-1;
    RI = 1;
    t  = 0;

    time_arr = t;
    RS_arr = RS;
    RI_arr = RI;

    while t < Tmax
        N = RS + RI;

        % Propensities
        a1 = r * RS * (1 - N / K); % RS birth
        a2 = r * RI * (1 - N / K); % RI birth
        a3 = alpha * RS * RI; % Gene transfer
        a4 = beta * RI; % Gene loss

        a0 = a1 + a2 + a3 + a4;
        if a0 == 0, break; end

        tau = exprnd(1 / a0);
        t  = t + tau;

        % reaction is chosen

        r2 = rand * a0;
        if r2 < a1
            RS = RS + 1;
        elseif r2 < a1 + a2
            RI = RI + 1;
        elseif r2 < a1 + a2 + a3
            RS = RS - 1;
            RI = RI + 1;
        else
            RI = RI - 1;
            RS = RS + 1;
        end

        time_arr(end+1) = t;
        RS_arr(end+1) = RS;
        RI_arr(end+1) = RI;
    end
    
    figure(1)
    plot(time_arr, RS_arr, 'b', 'DisplayName','R_S');
    xlabel('Time'); 
    ylabel('Population');
    title('Gillespie SSA: River LMS Model');
    legend show;
    
    figure(2)
    plot(time_arr, RI_arr, 'r', 'DisplayName','R_I');
    xlabel('Time'); 
    ylabel('Population');
    title('Gillespie SSA: River LMS Model');
    legend show;
end
