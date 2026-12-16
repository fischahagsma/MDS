% Practical work 3, variant 8: bifurcations in
%   x1' = x2,  x2' = -x1 + (r + cos(x1))*x2
clear; clc; close all;
opts = odeset('RelTol', 1e-6, 'AbsTol', 1e-8);
R = [-4 -2 -1 -0.5 2];                  % one value per equilibrium type
L = 4;                                  % half-size of the phase-plane window
[X, Y] = meshgrid(linspace(-L, L, 25));
phi = linspace(0, 2*pi, 9); phi(end) = [];

for r = R
    A = [0 1; -1 r + 1];                % linearization at (0, 0)
    fprintf('r = %g, eigenvalues: %s\n', r, mat2str(eig(A).', 4));
    f_lin = @(t, x) A*x;
    f_nl  = @(t, x) [x(2); -x(1) + (r + cos(x(1)))*x(2)];
    if r < -1
        rho = 3.8;
        T = 15;
    elseif r == 2
        rho = 0.1;
        T = 5;
    else
        rho = 0.1;
        T = 40;
    end
    figure('Name', sprintf('Фазовые портреты при r = %g', r), 'NumberTitle', 'off');
    for k = 1:2
        subplot(1, 2, k); hold on;
        if k == 1
            f = f_lin; U = Y; V = -X + (r + 1)*Y;       ttl = 'Линеаризованная система';
        else
            f = f_nl;  U = Y; V = -X + (r + cos(X)).*Y; ttl = 'Исходная система';
        end
        quiver(X, Y, U, V, 'Color', [0.7 0.7 0.7]);
        for p = phi
            [~, x] = ode45(f, [0 T], rho*[cos(p); sin(p)], opts);
            plot(x(:,1), x(:,2), 'b-', 'LineWidth', 1);
        end
        hold off; grid on; axis equal; axis([-L L -L L]);
        xlabel('x_1'); ylabel('x_2'); title({ttl, sprintf('r = %g', r)});
    end
end

% Limit cycle born in the Andronov-Hopf bifurcation at r = -1
figure('Name', 'Колебания до и после бифуркации Андронова–Хопфа', 'NumberTitle', 'off');
timeTitles = {'До бифуркации', 'После бифуркации'};
for k = 1:2
    r = -1 + 0.2*(k - 1.5);             % r = -1.1 and r = -0.9
    f_nl = @(t, x) [x(2); -x(1) + (r + cos(x(1)))*x(2)];
    [t, x] = ode45(f_nl, [0 150], [2.5; 0], opts);
    subplot(1, 2, k); plot(t, x(:,1), 'b-'); grid on;
    xlabel('t'); ylabel('x_1(t)'); title({timeTitles{k}, sprintf('r = %g', r)});
end
