% Double Pendulum Simulation - Main Script

clear; clc; close all;

script_dir = fileparts(mfilename('fullpath'));
project_root = fileparts(script_dir);
addpath(fullfile(project_root, 'src'));

results_dir = fullfile(project_root, 'results');
if ~exist(results_dir, 'dir')
    mkdir(results_dir);
end

% --- 1. System Parameters and Initial Conditions ---
params.g  = 9.81;
params.m1 = 1.0;
params.m2 = 1.0;
params.L1 = 1.0;

% Initial state: [theta1; omega1; theta2; omega2]
y0 = [pi/3; 0; 2*pi/3; 0];
tspan = [0, 5];

% Simulation configurations: [L2, dt]
configs = [
    0.25, 0.10;
    0.25, 0.01;
    0.50, 0.10;
    0.50, 0.01
];

fprintf('--- Double Pendulum Simulation Results ---\n');

% --- 2. Main Simulation Loop ---
for i = 1:size(configs, 1)
    params.L2 = configs(i, 1);
    dt = configs(i, 2);
    
    fprintf('\nConfiguration %d: L2 = %.2f m, dt = %.3f s\n', i, params.L2, dt);
    fprintf('--------------------------------------------------\n');
    
    % Uniform time grid for direct method comparison
    t_grid = (tspan(1):dt:tspan(2))';
    
    % Anonymous function for the ODE system
    f = @(t, y) double_pendulum_ode(t, y, params);
    
    % --- Reference Solution (ode45) ---
    % Evaluate on the same uniform grid used by the fixed-step methods
    options = odeset('RelTol', 1e-9, 'AbsTol', 1e-9);
    [t_ref, y_ref] = ode45(f, t_grid, y0, options);
    
    % --- Euler Method ---
    tic;
    [t_euler, y_euler] = euler_method(f, tspan, y0, dt);
    time_euler = toc;
    
    % --- Trapezoid Method ---
    tic;
    [t_trap, y_trap] = trapezoid_method(f, tspan, y0, dt);
    time_trap = toc;
    
    % --- RK4 Method ---
    tic;
    [t_rk4, y_rk4] = rk4_method(f, tspan, y0, dt);
    time_rk4 = toc;
    
    % --- Absolute Errors ---
    err_euler = abs(y_euler - y_ref);
    err_trap  = abs(y_trap  - y_ref);
    err_rk4   = abs(y_rk4   - y_ref);
    
    % --- Full-State RMSE ---
    % One scalar RMSE per method using all time points and all 4 state variables
    rmse_all_euler = sqrt(mean((y_euler(:) - y_ref(:)).^2));
    rmse_all_trap  = sqrt(mean((y_trap(:)  - y_ref(:)).^2));
    rmse_all_rk4   = sqrt(mean((y_rk4(:)   - y_ref(:)).^2));
    
    fprintf('Euler     | Time: %.4f s | RMSE (all states): %.4e\n', time_euler, rmse_all_euler);
    fprintf('Trapezoid | Time: %.4f s | RMSE (all states): %.4e\n', time_trap,  rmse_all_trap);
    fprintf('RK4       | Time: %.4f s | RMSE (all states): %.4e\n', time_rk4,   rmse_all_rk4);
    
    % --- Optional: also report per-state RMSE if you want more detail ---
    % rmse_euler_states = sqrt(mean((y_euler - y_ref).^2, 1));
    % rmse_trap_states  = sqrt(mean((y_trap  - y_ref).^2, 1));
    % rmse_rk4_states   = sqrt(mean((y_rk4   - y_ref).^2, 1));
    
    % --- 3. Figure Generation (Only for dt = 0.01 s) ---
    if dt == 0.01
        fig_name = sprintf('Figure: L2 = %.2f m, dt = 0.01 s', params.L2);
        figure('Name', fig_name, 'Position', [100, 100, 1200, 600]);
        
        state_names = {'\theta_1 (rad)', '\omega_1 (rad/s)', '\theta_2 (rad)', '\omega_2 (rad/s)'};
        
        % Protect log plots from zeros / non-finite values
        err_euler_plot = err_euler;
        err_trap_plot  = err_trap;
        err_rk4_plot   = err_rk4;
        
        err_euler_plot(~isfinite(err_euler_plot) | err_euler_plot < 1e-12) = 1e-12;
        err_trap_plot(~isfinite(err_trap_plot)   | err_trap_plot  < 1e-12) = 1e-12;
        err_rk4_plot(~isfinite(err_rk4_plot)     | err_rk4_plot   < 1e-12) = 1e-12;
        
        for j = 1:4
            % Top Row: State Trajectories
            subplot(2, 4, j);
            hold on; grid on;
            plot(t_ref,   y_ref(:, j),   'k-', 'LineWidth', 1.5, 'DisplayName', 'ode45');
            plot(t_euler, y_euler(:, j), 'r--', 'LineWidth', 1.2, 'DisplayName', 'Euler');
            plot(t_trap,  y_trap(:, j),  'b-.', 'LineWidth', 1.2, 'DisplayName', 'Trapezoid');
            plot(t_rk4,   y_rk4(:, j),   'g:', 'LineWidth', 1.5, 'DisplayName', 'RK4');
            title(state_names{j});
            xlabel('Time (s)');
            ylabel('State Value');
            if j == 1
                legend('Location', 'best');
            end
            
            % Bottom Row: Absolute Errors
            subplot(2, 4, j + 4);
            hold on; grid on; set(gca, 'YScale', 'log');
            plot(t_euler, err_euler_plot(:, j), 'r--', 'LineWidth', 1.2, 'DisplayName', 'Euler Error');
            plot(t_trap,  err_trap_plot(:, j),  'b-.', 'LineWidth', 1.2, 'DisplayName', 'Trapezoid Error');
            plot(t_rk4,   err_rk4_plot(:, j),   'g:', 'LineWidth', 1.5, 'DisplayName', 'RK4 Error');
            title(['Error: ', state_names{j}]);
            xlabel('Time (s)');
            ylabel('Absolute Error');
        end
        
        sgtitle(sprintf('Double Pendulum Dynamics (L_2 = %.2f m, \\Delta t = 0.01 s)', params.L2));
        saveas(gcf, fullfile(results_dir, sprintf('double_pendulum_L2_%.2f_dt_0.01.png', params.L2)));
    end
end
