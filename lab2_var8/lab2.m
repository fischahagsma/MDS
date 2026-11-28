% Practical work 2, variant 8: stability of nonlinear systems
clear; clc; close all;
opts = odeset('RelTol', 1e-9, 'AbsTol', 1e-11);

%% Task 1: nonlinear system and its linearization at (0, 0)
f  = @(t, x) [-4*x(1) + 2*x(2) - atan(x(1)); -2*x(1) - 2*x(2)];
J  = [-5 2; -2 -2];                       % Jacobian at the origin
eig(J)
x0 = [4; -3];
[tl, xl] = ode45(@(t, x) J*x, [0 4], x0, opts);
[tn, xn] = ode45(f, [0 4], x0, opts);
figure;
subplot(1, 2, 1); plot(tl, xl(:,1), 'b-', tl, xl(:,2), 'r--', 'LineWidth', 1.5);
grid on; xlabel('t'); legend('x', 'y'); title('Linearized system');
subplot(1, 2, 2); plot(tn, xn(:,1), 'b-', tn, xn(:,2), 'r--', 'LineWidth', 1.5);
grid on; xlabel('t'); legend('x', 'y'); title('Nonlinear system');

%% Task 2: circle criterion, xi = tanh(0.5*sigma), sector [0, 0.5]
A = [1 -2; 4 -2]; b = [0; 1]; c = [1; 0];
eig(A)
w  = linspace(0, 8, 2000);
W  = arrayfun(@(w) c' * ((A - 1i*w*eye(2)) \ b), w);
figure; plot(w, real(1 + 0.5*W), 'b-', 'LineWidth', 1.5);
grid on; xlabel('\omega'); ylabel('Re[1 + 0.5 W(i\omega)]');
[t2, x2] = ode45(@(t, x) A*x + b*tanh(0.5*c'*x), [0 12], [3; -2], opts);
figure; plot(t2, x2(:,1), 'b-', t2, x2(:,2), 'r--', 'LineWidth', 1.5);
grid on; xlabel('t'); ylabel('x(t)'); legend('x_1', 'x_2');

%% Task 3: Popov criterion, xi = sat(sigma), sector [0, 1], nu = 0
A = [-3 1; 1 -2]; b = [0; 1]; c = [1; 0];
sat = @(s) max(min(s, 1), -1);
eig(A)
W  = arrayfun(@(w) c' * ((A - 1i*w*eye(2)) \ b), w);
figure; plot(w, 1 + real(W), 'b-', 'LineWidth', 1.5);
grid on; xlabel('\omega'); ylabel('1 + Re W(i\omega)');
[t3, x3] = ode45(@(t, x) A*x + b*sat(c'*x), [0 8], [4; -3], opts);
figure; plot(t3, x3(:,1), 'b-', t3, x3(:,2), 'r--', 'LineWidth', 1.5);
grid on; xlabel('t'); ylabel('x(t)'); legend('x_1', 'x_2');
