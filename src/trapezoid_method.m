function [t, y] = trapezoid_method(f, tspan, y0, dt)
    % TRAPEZOID_METHOD Solves a system of ODEs using the Predictor-Corrector Trapezoid method.
    %
    % Inputs:
    %   f     - Function handle for the ODE right-hand side: dydt = f(t, y)
    %   tspan - [t_start, t_end] time span
    %   y0    - Initial state vector
    %   dt    - Time step size
    %
    % Outputs:
    %   t     - Column vector of time points
    %   y     - Matrix of state vectors (each row corresponds to a time in t)

    % Define the time grid based on tspan and dt
    t_start = tspan(1);
    t_end = tspan(end);
    t = (t_start:dt:t_end)'; % Column vector for time

    % Get the number of time steps and state variables
    N = length(t);
    num_vars = length(y0);

    % Initialize the solution matrix to preallocate memory for speed
    y = zeros(N, num_vars);

    % Set the initial conditions (ensure y0 is stored as a row vector)
    y(1, :) = y0(:)';

    % Trapezoid integration loop (Predictor-Corrector)
    for n = 1:(N-1)
        % Current state and time
        t_n = t(n);
        y_n = y(n, :)'; % Column vector for the ODE function
        
        % 1. Evaluate derivative at current state
        f_n = f(t_n, y_n);
        
        % 2. Predictor Step (Forward Euler guess)
        y_predict = y_n + dt * f_n;
        
        % 3. Evaluate derivative at the predicted future state
        t_n_plus_1 = t(n+1);
        f_n_plus_1 = f(t_n_plus_1, y_predict);
        
        % 4. Corrector Step (Trapezoid update)
        y(n+1, :) = y_n' + (dt / 2) * (f_n' + f_n_plus_1');
    end
end