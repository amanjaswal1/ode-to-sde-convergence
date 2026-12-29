function [t_out, X_out, stats] = ode_fixed_step(f, tspan, x0, h, method, store_every)
%ODE_FIXED_STEP  Fixed-step ODE integration with five classic methods.
%
%   [t, X] = ode_fixed_step(f, [t0 T], x0, h, method)
%   [t, X, stats] = ode_fixed_step(f, [t0 T], x0, h, method, store_every)
%
%   f        Function handle dx = f(t, x) (column vectors).
%   h        Step size; (T - t0)/h must be (close to) an integer.
%   method   'euler'          forward Euler            order 1, explicit
%            'heun'           Heun / explicit trapezoid order 2, explicit
%            'rk4'            classical Runge-Kutta     order 4, explicit
%            'backward_euler' backward Euler           order 1, implicit
%            'trapezoidal'    trapezoidal rule         order 2, implicit
%   store_every  Keep every k-th step (default 1); the final step is always kept.
%
%   Implicit steps are solved by Newton's method with a finite-difference
%   Jacobian (tolerance 1e-12 relative). stats reports the number of right-
%   hand-side evaluations and whether the solution blew up (non-finite).

    if nargin < 6 || isempty(store_every), store_every = 1; end
    t0 = tspan(1); T = tspan(2);
    N = round((T - t0) / h);
    if abs(N * h - (T - t0)) > 1e-9 * max(1, abs(T - t0))
        error('ode_fixed_step:h', '(T - t0)/h = %.6g is not an integer.', (T - t0) / h);
    end
    method = lower(method);
    x = x0(:);
    n_keep = floor(N / store_every) + 1 + (mod(N, store_every) ~= 0);
    t_out = zeros(1, n_keep);
    X_out = zeros(numel(x), n_keep);
    t_out(1) = t0; X_out(:, 1) = x;
    col = 1; n_f = 0; blew_up = false;

    for n = 1:N
        t = t0 + (n - 1) * h;
        switch method
            case 'euler'
                x = x + h * f(t, x);                                n_f = n_f + 1;
            case 'heun'
                k1 = f(t, x);  k2 = f(t + h, x + h * k1);
                x = x + (h / 2) * (k1 + k2);                        n_f = n_f + 2;
            case 'rk4'
                k1 = f(t, x);
                k2 = f(t + h/2, x + (h/2) * k1);
                k3 = f(t + h/2, x + (h/2) * k2);
                k4 = f(t + h,   x + h * k3);
                x = x + (h / 6) * (k1 + 2*k2 + 2*k3 + k4);          n_f = n_f + 4;
            case 'backward_euler'
                [x, nf] = newton_step(f, t, x, h, 1.0, zeros(size(x)));
                n_f = n_f + nf;
            case 'trapezoidal'
                fx = f(t, x);
                [x, nf] = newton_step(f, t, x, h, 0.5, 0.5 * h * fx);
                n_f = n_f + nf + 1;
            otherwise
                error('ode_fixed_step:method', 'Unknown method "%s".', method);
        end
        if ~all(isfinite(x))
            blew_up = true;
            x(:) = NaN;
        end
        if mod(n, store_every) == 0 || n == N
            col = col + 1;
            t_out(col) = t0 + n * h;
            X_out(:, col) = x;
        end
        if blew_up
            t_out = t_out(1:col); X_out = X_out(:, 1:col);
            break
        end
    end
    t_out = t_out(1:col); X_out = X_out(:, 1:col);
    stats = struct('n_steps', N, 'n_f', n_f, 'blew_up', blew_up);
end

function [y, n_f] = newton_step(f, t, x, h, theta, explicit_part)
% Solve  y - x - explicit_part - theta*h*f(t+h, y) = 0  for y.
%   backward Euler: theta = 1,   explicit_part = 0
%   trapezoidal:    theta = 1/2, explicit_part = (h/2) f(t, x)
    fx_guess = f(t, x);
    y = x + h * fx_guess;                      % explicit Euler predictor
    n_f = 1;
    I = eye(numel(x));
    J = fd_jacobian(f, t + h, y);  n_f = n_f + numel(x) + 1;
    M = I - theta * h * J;
    for it = 1:20
        fy = f(t + h, y);  n_f = n_f + 1;
        G = y - x - explicit_part - theta * h * fy;
        dy = -(M \ G);
        y = y + dy;
        if norm(dy) <= 1e-12 * max(1, norm(y))
            break
        end
    end
end

function J = fd_jacobian(f, t, x)
% Forward-difference Jacobian of f with respect to x.
    f0 = f(t, x);
    n = numel(x);
    J = zeros(numel(f0), n);
    for k = 1:n
        dx = sqrt(eps) * max(1, abs(x(k)));
        e = zeros(n, 1); e(k) = dx;
        J(:, k) = (f(t, x + e) - f0) / dx;
    end
end
