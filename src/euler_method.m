function [t, y] = euler_method(f, tspan, y0, dt)
    % EULER_METHOD Solves a system of ODEs using the Forward Euler method.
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

    % Forward Euler integration loop
    for n = 1:(N-1)
        % Evaluate the derivative at the current time and state
        % f expects a column vector, so we transpose the row y(n, :)
        dydt = f(t(n), y(n, :)');

        % Apply the Forward Euler update formula
        y(n+1, :) = y(n, :) + dt * dydt';
    end
end