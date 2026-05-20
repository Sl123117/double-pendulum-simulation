# Double Pendulum Simulation

MATLAB implementation of numerical methods for simulating a double pendulum. The project compares Forward Euler, predictor-corrector trapezoid, and fourth-order Runge-Kutta methods against MATLAB's `ode45` reference solution.

## Repository Layout

```text
.
|-- scripts/
|   `-- run_simulation.m      # Main script for running all configurations
|-- src/
|   |-- double_pendulum_ode.m # Double pendulum ODE system
|   |-- euler_method.m        # Forward Euler solver
|   |-- rk4_method.m          # Fourth-order Runge-Kutta solver
|   `-- trapezoid_method.m    # Predictor-corrector trapezoid solver
|-- report/
|   `-- Report.pdf            # Technical report
`-- results/                  # Generated plots, ignored by git
```

## Requirements

- MATLAB with built-in ODE and plotting support
- No third-party MATLAB toolboxes are required

See [requirements.md](requirements.md) for details.

## Usage

From the repository root, run:

```matlab
run("scripts/run_simulation.m")
```

The script evaluates four configurations:

| `L2` (m) | `dt` (s) |
| --- | --- |
| 0.25 | 0.10 |
| 0.25 | 0.01 |
| 0.50 | 0.10 |
| 0.50 | 0.01 |

For each configuration, it prints full-state RMSE values for Euler, trapezoid, and RK4 relative to `ode45`. For `dt = 0.01`, it also generates comparison plots and saves them to `results/`.

## Report

The technical report is available at [report/Report.pdf](report/Report.pdf).

## License

No license has been added yet. Add one before publishing if you want to define reuse permissions.
