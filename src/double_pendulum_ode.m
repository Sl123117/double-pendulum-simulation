function dydt = double_pendulum_ode(t, y, params)
    % DOUBLE_PENDULUM_ODE Computes the derivatives for a double pendulum system.
    %
    % Inputs:
    %   t      - Current time (scalar)
    %   y      - State vector [theta1; omega1; theta2; omega2] (4x1 column vector)
    %   params - Struct containing system parameters (g, m1, m2, L1, L2)
    %
    % Outputs:
    %   dydt   - Derivative of state vector [omega1; alpha1; omega2; alpha2]

    % Extract parameters from the struct
    g = params.g;
    m1 = params.m1;
    m2 = params.m2;
    L1 = params.L1;
    L2 = params.L2;

    % Extract state variables for readability
    theta1 = y(1);  % Angle of rod 1
    omega1 = y(2);  % Angular velocity of mass 1
    theta2 = y(3);  % Angle of rod 2
    omega2 = y(4);  % Angular velocity of mass 2

    % Precompute common terms to optimize computation
    delta_theta = theta1 - theta2;
    mass_sum = m1 + m2;
    denominator_common = 2*m1 + m2 - m2*cos(2*theta1 - 2*theta2);

    % Equation 1: Angular acceleration of mass 1 (alpha1 / y_2_dot)
    num1_term1 = -g * (2*m1 + m2) * sin(theta1);
    num1_term2 = -m2 * g * sin(theta1 - 2*theta2);
    num1_term3 = -2 * sin(delta_theta) * m2 * (omega2^2 * L2 + omega1^2 * L1 * cos(delta_theta));
    
    alpha1 = (num1_term1 + num1_term2 + num1_term3) / (L1 * denominator_common);

    % Equation 2: Angular acceleration of mass 2 (alpha2 / y_4_dot)
    num2_term1 = omega1^2 * L1 * mass_sum;
    num2_term2 = g * mass_sum * cos(theta1);
    num2_term3 = omega2^2 * L2 * m2 * cos(delta_theta);
    
    alpha2 = (2 * sin(delta_theta) * (num2_term1 + num2_term2 + num2_term3)) / (L2 * denominator_common);

    % Construct the column vector of derivatives (dy/dt)
    dydt = [omega1; alpha1; omega2; alpha2];
end