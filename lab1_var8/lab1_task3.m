% Practical work 1, task 3: stabilization of x' = Ax + Bu, B = I, u = kx
clear; clc; close all;

A  = [3 2 1; 1 0 -1; 4 2 -3];
x0 = [1; -1; 2];                 % nonzero initial conditions
opts = odeset('RelTol', 1e-8, 'AbsTol', 1e-10);

% --- open-loop system (u = 0)
lambda = eig(A)                  % eigenvalues of A
[t1, x1] = ode45(@(t, x) A*x, [0 1.0], x0, opts);

% --- stabilizing feedback u = kx
k_star = -max(real(lambda))      % gain bound
k      = k_star - 1;             % any k < k_star
Ac     = A + k*eye(3);           % closed-loop matrix
lambda_c = eig(Ac)               % eigenvalues of the closed-loop system
[t2, x2] = ode45(@(t, x) Ac*x, [0 8.0], x0, opts);

% --- boundary case k = k_star
[t3, x3] = ode45(@(t, x) (A + k_star*eye(3))*x, [0 2*8.0], x0, opts);

T = {t1, t2, t3}; X = {x1, x2, x3};
names = {'Open-loop system', 'Closed-loop system, k = k^* - 1', 'Boundary case, k = k^*'};
for i = 1:3
    figure; hold on;
    plot(T{i}, X{i}(:,1), 'b-',  'LineWidth', 1.5);
    plot(T{i}, X{i}(:,2), 'r--', 'LineWidth', 1.5);
    plot(T{i}, X{i}(:,3), 'g-.', 'LineWidth', 1.5);
    hold off; grid on;
    xlabel('t'); ylabel('x(t)'); title(names{i});
    legend('x_1', 'x_2', 'x_3');
end
