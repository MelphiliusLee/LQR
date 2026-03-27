clear; clc; close all;

%% Problem 4/5: Finite-horizon discrete-time LQR simulation
% Model from Problem 2
% x_{k+1} = Ahat x_k + Bhat u_k
% x_k = [theta_k; theta_dot_k]

%% Given physical / discretization parameters
a = 4.6;
lambda = 0.787;
Ts = 0.1;          % sampling interval tau

%% Discrete-time system matrices from Problem 2
expTerm = exp(-a * Ts);

Ahat = [1, (1 - expTerm) / a;
        0, expTerm];

Bhat = [(lambda / a) * (Ts - (1 - expTerm) / a);
        (lambda / a) * (1 - expTerm)];

Chat = eye(2);

%% Initial-condition configurations
% Each row is [theta0, thetaDot0].
runConfigurations = [
    0.1, 0.0
];

%% Design-parameter sweep for Problem 5
% Each case is a different controller design.
designCases = struct( ...
    'name', {'baseline', 'high_position_weight', 'high_velocity_weight', ...
             'low_control_penalty', 'high_control_penalty', ...
             'high_terminal_position_weight'}, ...
    'alpha', {10, 50, 10, 10, 10, 10}, ...
    'beta',  {1, 1, 10, 1, 1, 1}, ...
    'rho',   {0.1, 0.1, 0.1, 0.01, 1.0, 0.1}, ...
    'gamma', {10, 10, 10, 10, 10, 50}, ...
    'delta', {1, 1, 1, 1, 1, 1});

%% Horizon length
k1 = 100;   % number of control steps, total time = k1*Ts = 10 s

%% Shared output directory
outputsDir = fullfile(pwd, 'outputs');
if ~exist(outputsDir, 'dir')
    mkdir(outputsDir);
end

%% Shared time vectors
t_state = 0:Ts:k1 * Ts;        % for x_k, y_k
t_input = 0:Ts:(k1 - 1) * Ts;  % for u_k, F_k

%% Run each initial-condition and design-parameter configuration
for runIdx = 1:size(runConfigurations, 1)
    theta0 = runConfigurations(runIdx, 1);
    thetaDot0 = runConfigurations(runIdx, 2);
    x0 = [theta0; thetaDot0];

    initialConditionFolder = sprintf('theta0_%s_thetaDot0_%s', ...
        formatConfigValue(theta0), formatConfigValue(thetaDot0));
    initialConditionDir = fullfile(outputsDir, initialConditionFolder);
    if ~exist(initialConditionDir, 'dir')
        mkdir(initialConditionDir);
    end

    for caseIdx = 1:numel(designCases)
        designCase = designCases(caseIdx);

        alpha = designCase.alpha;
        beta = designCase.beta;
        rho = designCase.rho;
        gamma = designCase.gamma;
        delta = designCase.delta;

        Q = [alpha, 0;
             0, beta];
        R = rho;   % scalar since u_k is scalar
        Qf = [gamma, 0;
              0, delta];

        runOutputDir = fullfile(initialConditionDir, designCase.name);
        if ~exist(runOutputDir, 'dir')
            mkdir(runOutputDir);
        end

        %% Storage for Riccati matrices and feedback gains
        P = zeros(2, 2, k1 + 1);
        F = zeros(1, 2, k1);   % F(:,:,k+1) stores F_k

        %% Terminal condition
        P(:,:,k1 + 1) = Qf;    % corresponds to P_{k1}

        %% Backward Riccati recursion
        for k = k1 - 1:-1:0
            Pnext = P(:,:,k + 2);   % P_{k+1}

            S = R + Bhat' * Pnext * Bhat;   % scalar
            K = S \ (Bhat' * Pnext * Ahat); % this is F_k

            F(:,:,k + 1) = K;

            P(:,:,k + 1) = Q + Ahat' * Pnext * Ahat ...
                - Ahat' * Pnext * Bhat * (S \ (Bhat' * Pnext * Ahat));
        end

        %% Forward simulation of closed-loop system
        x = zeros(2, k1 + 1);   % x(:,k+1) stores x_k
        u = zeros(1, k1);       % u(k+1) stores u_k
        y = zeros(2, k1 + 1);   % y(:,k+1) stores y_k

        x(:,1) = x0;
        y(:,1) = Chat * x(:,1);

        for k = 0:k1 - 1
            K = F(:,:,k + 1);         % F_k
            u(k + 1) = -K * x(:,k + 1);
            x(:,k + 2) = Ahat * x(:,k + 1) + Bhat * u(k + 1);
            y(:,k + 2) = Chat * x(:,k + 2);
        end

        %% Compute total cost J for closed-loop system
        J = 0;
        for k = 0:k1 - 1
            xk = x(:,k + 1);
            uk = u(k + 1);
            J = J + xk' * Q * xk + uk' * R * uk;
        end
        xTerminal = x(:,k1 + 1);
        J = J + xTerminal' * Qf * xTerminal;

        %% Open-loop comparison (u_k = 0)
        x_open = zeros(2, k1 + 1);
        x_open(:,1) = x0;
        u_open = zeros(1, k1);

        for k = 0:k1 - 1
            x_open(:,k + 2) = Ahat * x_open(:,k + 1);
        end

        J_open = 0;
        for k = 0:k1 - 1
            xkOpen = x_open(:,k + 1);
            ukOpen = u_open(k + 1);
            J_open = J_open + xkOpen' * Q * xkOpen + ukOpen' * R * ukOpen;
        end
        xOpenTerminal = x_open(:,k1 + 1);
        J_open = J_open + xOpenTerminal' * Qf * xOpenTerminal;

        %% Extract state and Riccati entries
        theta = x(1,:);
        thetaDot = x(2,:);

        P11 = squeeze(P(1,1,:)).';
        P12 = squeeze(P(1,2,:)).';
        P21 = squeeze(P(2,1,:)).';
        P22 = squeeze(P(2,2,:)).';

        thetaOpen = x_open(1,:);
        thetaDotOpen = x_open(2,:);

        %% Save text summary and raw data
        summaryPath = fullfile(runOutputDir, 'summary.txt');
        writeSummaryFile(summaryPath, designCase.name, theta0, thetaDot0, ...
            Ahat, Bhat, Chat, J, J_open, F(:,:,1), P(:,:,1), Ts, k1, Q, R, Qf);

        dataPath = fullfile(runOutputDir, 'run_data.mat');
        save(dataPath, 'designCase', 'theta0', 'thetaDot0', 'x0', 'Ahat', ...
            'Bhat', 'Chat', 'Q', 'R', 'Qf', 'Ts', 'k1', 'x', 'u', 'y', ...
            'F', 'P', 'x_open', 'u_open', 't_state', 't_input', 'theta', ...
            'thetaDot', 'thetaOpen', 'thetaDotOpen', 'P11', 'P12', 'P21', ...
            'P22', 'J', 'J_open');

        %% Plot theta
        fig = figure('Visible', 'off');
        plot(t_state, theta, 'LineWidth', 1.5);
        grid on;
        xlabel('Time (s)');
        ylabel('\theta (rad)');
        title(sprintf('Angular Position (%s)', designCase.name), ...
            'Interpreter', 'none');
        saveas(fig, fullfile(runOutputDir, 'angular_position.png'));
        close(fig);

        %% Plot theta dot
        fig = figure('Visible', 'off');
        plot(t_state, thetaDot, 'LineWidth', 1.5);
        grid on;
        xlabel('Time (s)');
        ylabel('\theta dot (rad/s)');
        title(sprintf('Angular Velocity (%s)', designCase.name), ...
            'Interpreter', 'none');
        saveas(fig, fullfile(runOutputDir, 'angular_velocity.png'));
        close(fig);

        %% Plot control input
        fig = figure('Visible', 'off');
        stairs(t_input, u, 'LineWidth', 1.5);
        grid on;
        xlabel('Time (s)');
        ylabel('u_k');
        title(sprintf('Control Input (%s)', designCase.name), ...
            'Interpreter', 'none');
        saveas(fig, fullfile(runOutputDir, 'control_input.png'));
        close(fig);

        %% Plot feedback gains F_k = [f1_k  f2_k]
        fig = figure('Visible', 'off');
        plot(t_input, squeeze(F(1,1,:)), 'LineWidth', 1.5);
        hold on;
        plot(t_input, squeeze(F(1,2,:)), 'LineWidth', 1.5);
        grid on;
        xlabel('Time (s)');
        ylabel('Gain value');
        legend('F_k(1)', 'F_k(2)', 'Location', 'best');
        title(sprintf('Time-Varying Feedback Gains (%s)', designCase.name), ...
            'Interpreter', 'none');
        saveas(fig, fullfile(runOutputDir, 'feedback_gains.png'));
        close(fig);

        %% Plot entries of Riccati matrix P_k
        fig = figure('Visible', 'off');
        plot(t_state, P11, 'LineWidth', 1.5);
        hold on;
        plot(t_state, P12, 'LineWidth', 1.5);
        plot(t_state, P21, 'LineWidth', 1.5);
        plot(t_state, P22, 'LineWidth', 1.5);
        grid on;
        xlabel('Time (s)');
        ylabel('Matrix entry value');
        legend('P_{11}', 'P_{12}', 'P_{21}', 'P_{22}', 'Location', 'best');
        title(sprintf('Riccati Matrix Entries (%s)', designCase.name), ...
            'Interpreter', 'none');
        saveas(fig, fullfile(runOutputDir, 'riccati_entries.png'));
        close(fig);

        %% Compare with open loop (u_k = 0)
        fig = figure('Visible', 'off');
        plot(t_state, thetaOpen, '--', 'LineWidth', 1.5);
        hold on;
        plot(t_state, theta, 'LineWidth', 1.5);
        grid on;
        xlabel('Time (s)');
        ylabel('\theta (rad)');
        legend('Open loop', 'Closed loop', 'Location', 'best');
        title(sprintf('Angular Position: Open vs Closed (%s)', ...
            designCase.name), 'Interpreter', 'none');
        saveas(fig, fullfile(runOutputDir, 'position_open_vs_closed.png'));
        close(fig);

        fig = figure('Visible', 'off');
        plot(t_state, thetaDotOpen, '--', 'LineWidth', 1.5);
        hold on;
        plot(t_state, thetaDot, 'LineWidth', 1.5);
        grid on;
        xlabel('Time (s)');
        ylabel('\theta dot (rad/s)');
        legend('Open loop', 'Closed loop', 'Location', 'best');
        title(sprintf('Angular Velocity: Open vs Closed (%s)', ...
            designCase.name), 'Interpreter', 'none');
        saveas(fig, fullfile(runOutputDir, 'velocity_open_vs_closed.png'));
        close(fig);

        fprintf('Saved outputs for %s to %s\n', designCase.name, runOutputDir);
    end
end

function valueLabel = formatConfigValue(value)
valueLabel = sprintf('%.4f', value);
valueLabel = strrep(valueLabel, '-', 'neg');
valueLabel = strrep(valueLabel, '.', 'p');
end

function writeSummaryFile(filePath, designName, theta0, thetaDot0, Ahat, ...
    Bhat, Chat, J, J_open, F0, P0, Ts, k1, Q, R, Qf)
fileId = fopen(filePath, 'w');
if fileId == -1
    error('Unable to open summary file for writing: %s', filePath);
end

cleanupObj = onCleanup(@() fclose(fileId));

fprintf(fileId, 'LQR simulation summary\n');
fprintf(fileId, '======================\n\n');
fprintf(fileId, 'Design case: %s\n\n', designName);

fprintf(fileId, 'Initial configuration:\n');
fprintf(fileId, 'theta0 = %.4f rad\n', theta0);
fprintf(fileId, 'thetaDot0 = %.4f rad/s\n\n', thetaDot0);

fprintf(fileId, 'Simulation parameters:\n');
fprintf(fileId, 'Ts = %.4f s\n', Ts);
fprintf(fileId, 'k1 = %d\n\n', k1);

fprintf(fileId, 'State cost matrix Q:\n%s\n', matrixToString(Q));
fprintf(fileId, 'Control cost R:\n%.8f\n\n', R);
fprintf(fileId, 'Terminal cost matrix Qf:\n%s\n', matrixToString(Qf));

fprintf(fileId, 'Discrete-time system matrices:\n');
fprintf(fileId, 'Ahat =\n%s\n', matrixToString(Ahat));
fprintf(fileId, 'Bhat =\n%s\n', matrixToString(Bhat));
fprintf(fileId, 'Chat =\n%s\n', matrixToString(Chat));

fprintf(fileId, 'Closed-loop total cost J = %.8f\n', J);
fprintf(fileId, 'Open-loop total cost J_open = %.8f\n\n', J_open);

fprintf(fileId, 'Initial gain F_0 =\n%s\n', matrixToString(F0));
fprintf(fileId, 'Initial Riccati matrix P_0 =\n%s\n', matrixToString(P0));
end

function text = matrixToString(matrixValue)
[rowCount, ~] = size(matrixValue);
rowStrings = cell(rowCount, 1);
for rowIdx = 1:rowCount
    rowStrings{rowIdx} = strtrim(sprintf('%12.8f ', matrixValue(rowIdx, :)));
end
text = strjoin(rowStrings, newline);
text = sprintf('%s\n', text);
end
