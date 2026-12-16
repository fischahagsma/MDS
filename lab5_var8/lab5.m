% Practical work 5, variant 8: systems with delay
clear; clc; close all;
h = 2;
images = fullfile(fileparts(mfilename('fullpath')), 'images');

% Task 1: history and exact piecewise linear solution
t = [0 1.5 6 10 14 18];                 % endpoints and turning points
theta = mod(t - 2, 8);
x = abs(theta - 4) - 2;
x(t < 2) = 1 + t(t < 2);

figure; hold on;
plot(t, x, 'b-', 'LineWidth', 1.5);
plot([-h -1 0], [-1 -1 1], 'r--', 'LineWidth', 1.5);
hold off; grid on;
xlim([-h 18]); xticks(-h:2:18); ylim([-2.5 3]);
xlabel('t'); ylabel('x(t)');
legend('x(t)', '\phi(t)', 'Location', 'northeast', 'Orientation', 'horizontal');
exportgraphics(gcf, fullfile(images, '1.png'), 'Resolution', 200);

% Task 3: x'(t) = A*x(t) + A1*x(t-h), constant history x0
A  = [-4 -2; 1 -2];
A1 = [1 1; -1 -3];
x0 = [1; -1];
opts = ddeset('RelTol', 1e-9, 'AbsTol', 1e-11);
sol = dde23(@(t,x,Z) A*x + A1*Z(:,1), h, x0, [0 60], opts);
t = 0:h/160:60;
x = deval(sol, t);

% Check the first step against the solution with constant forcing
xs = -(A \ (A1*x0));
err = 0;
for k = find(t <= h)
    exact = xs + expm(A*t(k))*(x0 - xs);
    err = max(err, norm(x(:,k) - exact, inf));
end
fprintf('Maximum error on [0,2]: %.3g\n', err);
for time = [0 2 20 60]
    fprintf('t = %g, norm = %.8g\n', time, norm(deval(sol, time)));
end

figure;
subplot(1, 2, 1); hold on;
plot(t, x(1,:), 'b-', 'LineWidth', 1.5);
plot(t, x(2,:), 'r--', 'LineWidth', 1.5);
hold off; grid on; xlim([0 20]);
xlabel('t'); ylabel('x(t)'); legend('x_1', 'x_2');
subplot(1, 2, 2);
semilogy(t, vecnorm(x), 'b-', 'LineWidth', 1.5); grid on;
xlabel('t'); ylabel('||x(t)||_2');
exportgraphics(gcf, fullfile(images, '2.png'), 'Resolution', 200);
