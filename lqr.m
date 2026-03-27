clear; clc; close all;

%% Unified runner for Problems 4/5 and Problem 8
% Select which setup to run:
%   'P45' -> original Problems 4/5 formulation
%   'P8'  -> Problem 8 formulation (penalize angular position only)
selectedSetupKey = 'P8';

%% Shared physical / discretization parameters
a = 4.6;
lambda = 0.787;
Ts = 0.1;          % sampling interval tau
k1 = 100;          % number of control steps, total time = 10 s

%% Problem 4/5 setup
% Original formulation: penalize both angular position and angular velocity.
problem45 = struct();
problem45.key = 'P45';
problem45.title = 'Problems 4 and 5';
problem45.note = 'Original formulation: penalize both angular position and angular velocity.';
problem45.expTerm = exp(-a * Ts);
problem45.Ahat = [1, (1 - problem45.expTerm) / a;
                  0, problem45.expTerm];
problem45.Bhat = [(lambda / a) * (Ts - (1 - problem45.expTerm) / a);
                  (lambda / a) * (1 - problem45.expTerm)];
problem45.Chat = eye(2);
problem45.runConfigurations = [
    0.1, 0.0
];
problem45.designCases = struct( ...
    'name', {'baseline', 'high_position_weight', 'high_velocity_weight', ...
             'low_control_penalty', 'high_control_penalty', ...
             'high_terminal_position_weight'}, ...
    'alpha', {10, 50, 10, 10, 10, 10}, ...
    'beta',  {1, 1, 10, 1, 1, 1}, ...
    'rho',   {0.1, 0.1, 0.1, 0.01, 1.0, 0.1}, ...
    'gamma', {10, 10, 10, 10, 10, 50}, ...
    'delta', {1, 1, 1, 1, 1, 1});

%% Problem 8 setup
% Redo Problems 4/5, but only penalize angular position.
% Both theta and thetaDot are still measured and used in feedback.
problem8 = struct();
problem8.key = 'P8';
problem8.title = 'Problem 8';
problem8.note = ['Problem 8 formulation: penalize angular position only; ' ...
                 'angular velocity is measured but not weighted in the cost.'];
problem8.expTerm = exp(-a * Ts);
problem8.Ahat = [1, (1 - problem8.expTerm) / a;
                 0, problem8.expTerm];
problem8.Bhat = [(lambda / a) * (Ts - (1 - problem8.expTerm) / a);
                 (lambda / a) * (1 - problem8.expTerm)];
problem8.Chat = eye(2);
problem8.runConfigurations = [
    0.1, 0.0
];
problem8.designCases = struct( ...
    'name', {'baseline_position_only', 'high_position_weight_position_only', ...
             'low_control_penalty_position_only', ...
             'high_control_penalty_position_only', ...
             'high_terminal_position_weight_position_only'}, ...
    'alpha', {10, 50, 10, 10, 10}, ...
    'beta',  {0, 0, 0, 0, 0}, ...
    'rho',   {0.1, 0.1, 0.01, 1.0, 0.1}, ...
    'gamma', {10, 10, 10, 10, 50}, ...
    'delta', {0, 0, 0, 0, 0});

%% Select active setup
switch selectedSetupKey
    case 'P45'
        activeSetup = problem45;
    case 'P8'
        activeSetup = problem8;
    otherwise
        error('Unknown selectedSetupKey: %s', selectedSetupKey);
end

%% Active system matrices
Ahat = activeSetup.Ahat;
Bhat = activeSetup.Bhat;
Chat = activeSetup.Chat;
runConfigurations = activeSetup.runConfigurations;
designCases = activeSetup.designCases;

%% Shared output directory
outputsDir = fullfile(pwd, 'outputs', activeSetup.key);
if ~exist(outputsDir, 'dir')
    mkdir(outputsDir);
end

%% Shared time vectors
t_state = 0:Ts:k1 * Ts;
t_input = 0:Ts:(k1 - 1) * Ts;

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
        R = rho;
        Qf = [gamma, 0;
              0, delta];

        runOutputDir = fullfile(initialConditionDir, designCase.name);
        if ~exist(runOutputDir, 'dir')
            mkdir(runOutputDir);
        end

        %% Backward Riccati recursion
        P = zeros(2, 2, k1 + 1);
        F = zeros(1, 2, k1);
        P(:,:,k1 + 1) = Qf;

        for k = k1 - 1:-1:0
            Pnext = P(:,:,k + 2);
            S = R + Bhat' * Pnext * Bhat;
            K = S \ (Bhat' * Pnext * Ahat);

            F(:,:,k + 1) = K;
            P(:,:,k + 1) = Q + Ahat' * Pnext * Ahat ...
                - Ahat' * Pnext * Bhat * (S \ (Bhat' * Pnext * Ahat));
        end

        %% Closed-loop simulation
        x = zeros(2, k1 + 1);
        u = zeros(1, k1);
        y = zeros(2, k1 + 1);

        x(:,1) = x0;
        y(:,1) = Chat * x(:,1);

        for k = 0:k1 - 1
            K = F(:,:,k + 1);
            u(k + 1) = -K * x(:,k + 1);
            x(:,k + 2) = Ahat * x(:,k + 1) + Bhat * u(k + 1);
            y(:,k + 2) = Chat * x(:,k + 2);
        end

        %% Closed-loop cost
        J = 0;
        for k = 0:k1 - 1
            xk = x(:,k + 1);
            uk = u(k + 1);
            J = J + xk' * Q * xk + uk' * R * uk;
        end
        J = J + x(:,k1 + 1)' * Qf * x(:,k1 + 1);

        %% Open-loop comparison
        x_open = zeros(2, k1 + 1);
        u_open = zeros(1, k1);
        x_open(:,1) = x0;

        for k = 0:k1 - 1
            x_open(:,k + 2) = Ahat * x_open(:,k + 1);
        end

        J_open = 0;
        for k = 0:k1 - 1
            xkOpen = x_open(:,k + 1);
            ukOpen = u_open(k + 1);
            J_open = J_open + xkOpen' * Q * xkOpen + ukOpen' * R * ukOpen;
        end
        J_open = J_open + x_open(:,k1 + 1)' * Qf * x_open(:,k1 + 1);

        %% Extract outputs
        theta = x(1,:);
        thetaDot = x(2,:);
        thetaOpen = x_open(1,:);
        thetaDotOpen = x_open(2,:);

        P11 = squeeze(P(1,1,:)).';
        P12 = squeeze(P(1,2,:)).';
        P21 = squeeze(P(2,1,:)).';
        P22 = squeeze(P(2,2,:)).';

        %% Save summary and raw data
        writeSummaryFile(fullfile(runOutputDir, 'summary.txt'), ...
            activeSetup.key, activeSetup.title, activeSetup.note, ...
            designCase.name, theta0, thetaDot0, Ahat, Bhat, Chat, ...
            J, J_open, F(:,:,1), P(:,:,1), Ts, k1, Q, R, Qf);

        save(fullfile(runOutputDir, 'run_data.mat'), ...
            'activeSetup', 'designCase', 'theta0', 'thetaDot0', 'x0', ...
            'Ahat', 'Bhat', 'Chat', 'Q', 'R', 'Qf', 'Ts', 'k1', 'x', 'u', ...
            'y', 'x_open', 'u_open', 'F', 'P', 't_state', 't_input', ...
            'theta', 'thetaDot', 'thetaOpen', 'thetaDotOpen', 'P11', ...
            'P12', 'P21', 'P22', 'J', 'J_open');

        %% Save plots
        fig = figure('Visible', 'off');
        plot(t_state, theta, 'LineWidth', 1.5);
        grid on;
        xlabel('Time (s)');
        ylabel('\theta (rad)');
        title(sprintf('%s: Angular Position (%s)', activeSetup.key, ...
            designCase.name), 'Interpreter', 'none');
        saveas(fig, fullfile(runOutputDir, 'angular_position.png'));
        close(fig);

        fig = figure('Visible', 'off');
        plot(t_state, thetaDot, 'LineWidth', 1.5);
        grid on;
        xlabel('Time (s)');
        ylabel('\theta dot (rad/s)');
        title(sprintf('%s: Angular Velocity (%s)', activeSetup.key, ...
            designCase.name), 'Interpreter', 'none');
        saveas(fig, fullfile(runOutputDir, 'angular_velocity.png'));
        close(fig);

        fig = figure('Visible', 'off');
        stairs(t_input, u, 'LineWidth', 1.5);
        grid on;
        xlabel('Time (s)');
        ylabel('u_k');
        title(sprintf('%s: Control Input (%s)', activeSetup.key, ...
            designCase.name), 'Interpreter', 'none');
        saveas(fig, fullfile(runOutputDir, 'control_input.png'));
        close(fig);

        fig = figure('Visible', 'off');
        plot(t_input, squeeze(F(1,1,:)), 'LineWidth', 1.5);
        hold on;
        plot(t_input, squeeze(F(1,2,:)), 'LineWidth', 1.5);
        grid on;
        xlabel('Time (s)');
        ylabel('Gain value');
        legend('F_k(1)', 'F_k(2)', 'Location', 'best');
        title(sprintf('%s: Time-Varying Feedback Gains (%s)', ...
            activeSetup.key, designCase.name), 'Interpreter', 'none');
        saveas(fig, fullfile(runOutputDir, 'feedback_gains.png'));
        close(fig);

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
        title(sprintf('%s: Riccati Matrix Entries (%s)', ...
            activeSetup.key, designCase.name), 'Interpreter', 'none');
        saveas(fig, fullfile(runOutputDir, 'riccati_entries.png'));
        close(fig);

        fig = figure('Visible', 'off');
        plot(t_state, thetaOpen, '--', 'LineWidth', 1.5);
        hold on;
        plot(t_state, theta, 'LineWidth', 1.5);
        grid on;
        xlabel('Time (s)');
        ylabel('\theta (rad)');
        legend('Open loop', 'Closed loop', 'Location', 'best');
        title(sprintf('%s: Angular Position Open vs Closed (%s)', ...
            activeSetup.key, designCase.name), 'Interpreter', 'none');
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
        title(sprintf('%s: Angular Velocity Open vs Closed (%s)', ...
            activeSetup.key, designCase.name), 'Interpreter', 'none');
        saveas(fig, fullfile(runOutputDir, 'velocity_open_vs_closed.png'));
        close(fig);

        fprintf('Saved outputs for %s / %s to %s\n', ...
            activeSetup.key, designCase.name, runOutputDir);
    end
end

function valueLabel = formatConfigValue(value)
valueLabel = sprintf('%.4f', value);
valueLabel = strrep(valueLabel, '-', 'neg');
valueLabel = strrep(valueLabel, '.', 'p');
end

function writeSummaryFile(filePath, setupKey, setupTitle, setupNote, ...
    designName, theta0, thetaDot0, Ahat, Bhat, Chat, J, J_open, F0, P0, ...
    Ts, k1, Q, R, Qf)
fileId = fopen(filePath, 'w');
if fileId == -1
    error('Unable to open summary file for writing: %s', filePath);
end

cleanupObj = onCleanup(@() fclose(fileId)); %#ok<NASGU>

fprintf(fileId, 'LQR simulation summary\n');
fprintf(fileId, '======================\n\n');
fprintf(fileId, 'Setup key: %s\n', setupKey);
fprintf(fileId, 'Setup title: %s\n', setupTitle);
fprintf(fileId, 'Setup note: %s\n\n', setupNote);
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
