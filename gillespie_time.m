simulate_RI_FP(0.01, 0.5, 100, 10, 0.01);

function simulate_RI_FP(alpha, beta, K, T, dt)
    % Grid in r_I
    N = 200;
    rI = linspace(0, 1, N)';
    dr = rI(2) - rI(1);

    % Initial condition: peak at r_I = 0.1
    p = exp(-((rI - 0.1).^2) / 0.002);
    p = p / trapz(rI, p);  % normalize
    figure(1)
    plot(p);
    figure;

    % Time stepping
    steps = round(T / dt);
    for step = 1:steps
        A = alpha*rI.*(1 - rI) - beta*rI;
        B = (alpha*rI.*(1 - rI) + beta*rI) / K;

        % Finite difference operators (central difference, Neumann BCs)
        dpdr = zeros(N,1);
        dpdr(2:N-1) = (p(3:N) - p(1:N-2)) / (2*dr);

        d2pdr2 = zeros(N,1);
        d2pdr2(2:N-1) = (p(3:N) - 2*p(2:N-1) + p(1:N-2)) / dr^2;

        % Flux terms
        drift_term  = - (A .* dpdr + A .* p .* ((circshift(p, -1) - circshift(p, 1)) / (2*dr)));
        diff_term   = 0.5 * ((B .* d2pdr2) + ...
                            ((circshift(B, -1) - circshift(B, 1)) / (2*dr)) .* dpdr);

        % Total update
        dpdt = drift_term + diff_term;

        % Euler update
        p = p + dt * dpdt;

        % Enforce positivity and renormalize
        p(p < 0) = 0;
        p = p / trapz(rI, p);

        % Plot every few steps
        if mod(step, round(0.1/dt)) == 0
            plot(rI, p, 'LineWidth', 2);
            pause(0.25)
            xlabel('r_I'); ylabel('Probability density');
            title(sprintf('p(r_I, t), t = %.2f', step*dt));
            drawnow;
        end
    end
end
