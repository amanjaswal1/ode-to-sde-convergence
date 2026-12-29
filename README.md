# Time-Stepping Error: from Machine Transients to Option Pricing

How wrong is a simulation because of its step size? This repo measures that error on two problems and compares it with theory:

1. **an ODE:** the start-up of a 3 MW induction generator;
2. **an SDE:** geometric Brownian motion and the Monte Carlo price of a call option.

**Main finding:** forward Euler at 50 µs, the step my original machine script used, is *stable* but overstates peak torque by 27 % and the no-load current 6.3 times.

![Start-up transient](figures/fig1_startup_transient.png)

## Stable is not accurate

Forward Euler multiplies each mode $\lambda = -a \pm ib$ by $1 + h\lambda$, so it is stable only if

$$
h \le \frac{2a}{a^2+b^2}
$$

For this machine that is 165.8 µs, and simulation confirms it. At 50 µs, well inside the limit and with the speed held at 1750 rpm, the steady current is still 21.9 % too high. Theory predicts the same 21.9 %.

![Stability vs accuracy](figures/fig3_stability_vs_accuracy.png)

| Method | Theoretical order | Measured order |
|---|---|---|
| Forward Euler | 1 | 1.06 |
| Backward Euler | 1 | 0.95 |
| Heun | 2 | 1.99 |
| Trapezoidal | 2 | 2.00 |
| RK4 | 4 | 4.00 |

## The same question in option pricing

- **Strong order:** Euler–Maruyama 0.49 (theory 0.5), Milstein 0.94 (theory 1).
- **Weak order:** 1.00 for both, from exact moments with no sampling noise.
- **Pricing bias:** with 4 million paths, one-step Euler misprices an at-the-money call by −0.245, or 39 standard errors. More paths don't fix that. Smaller steps or an exact scheme do.

![SDE convergence](figures/fig5_sde_convergence.png)

## Run it

MATLAB R2019b or newer, no toolboxes.

```matlab
m = scig_model();
x0 = [0 0 0 0 1750*2*pi/60*2]';                     % zero flux, 1750 rpm
[t, X] = ode_fixed_step(m.rhs, [0 1], x0, 50e-6, 'trapezoidal');
[iabc, torque, rpm] = m.outputs(X);

g = gbm_model();
S = g.simulate(100, 0.05, 0.2, 1, sqrt(1/64)*randn(1e5, 64), 'milstein');

make_figures     % every figure and number above (a few minutes)
run_tests        % 6 checks
```

| File | What it does |
|---|---|
| `make_figures.m` | Plot code: recreates every image in `figures/` |
| `run_tests.m` | Checks the code against known answers |
| `ode_fixed_step.m` | Euler, backward Euler, Heun, trapezoidal, RK4 |
| `scig_model.m` | Induction machine model and its steady-state theory |
| `gbm_model.m` | SDE schemes, exact moments, Black–Scholes price |

**Checked against:** the machine's equivalent-circuit torque (within 0.21 % at 8 speeds) and Black–Scholes.

**Limits:** the stability analysis holds the rotor speed fixed, and the machine has no saturation. Monte Carlo digits depend slightly on the random number stream.

A personal project that grew out of my own generator simulation, rewritten to log my code in a cleaner form.
