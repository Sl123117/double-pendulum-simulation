function [t, y] = rk4_method(f, tspan, y0, dt)
    % RK4_METHOD Solves a system of ODEs using the 4th-order Runge-Kutta method.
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

    % RK4 integration loop
    for n = 1:(N-1)
        % Current state and time
        t_n = t(n);
        y_n = y(n, :)'; % Column vector for the ODE function
        
        % Compute the four stages (S1, S2, S3, S4)
        % Note: f expects a column vector, and returns a column vector
        S1 = f(t_n, y_n);
        S2 = f(t_n + dt/2, y_n + (dt/2)*S1);
        S3 = f(t_n + dt/2, y_n + (dt/2)*S2);
        S4 = f(t_n + dt, y_n + dt*S3);
        
        % Compute the weighted average and update the state
        y(n+1, :) = y_n' + (dt / 6) * (S1' + 2*S2' + 2*S3' + S4');
    end
end