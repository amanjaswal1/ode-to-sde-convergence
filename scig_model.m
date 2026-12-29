function m = scig_model(fixed_speed)
%SCIG_MODEL  3 MW, 3 kV, 60 Hz, 4-pole squirrel-cage induction machine.
%
%   m = scig_model()        rotor speed is a state (default)
%   m = scig_model(true)    rotor speed frozen
%
%   State x = [lam_ds; lam_qs; lam_dr; lam_qr; wr]: stator and rotor flux
%   linkages [Wb] in the stationary frame, and rotor ELECTRICAL speed [rad/s].
%
%   m.p                          parameters (typical published machine data)
%   m.rhs(t, x)                  dx/dt, for ODE_FIXED_STEP
%   [iabc, Te, nm] = m.outputs(X)   phase currents [A], torque [N m], speed [rpm]
%   m.A(wr)                      flux-equation matrix at frozen speed
%   m.torque(slip)               exact equivalent-circuit torque
%   m.steady_current(h, wr, method)   peak current a time-stepping method settles to

    if nargin < 1, fixed_speed = false; end
    p = scig_params();
    p.fixed_speed = fixed_speed;
    m.p = p;
    m.rhs = scig_rhs_handle(p);
    m.outputs = @(X) scig_currents(X, p);
    m.A = @(wr) scig_electrical_matrix(wr, p);
    m.torque = @(slip) scig_steady_torque(slip, p);
    m.steady_current = @(h, wr, method) discrete_steady_state(h, wr, p, method);
end

function p = scig_params()
%SCIG_PARAMS  Parameters of a 3 MW, 3 kV, 60 Hz, 4-pole squirrel-cage
%induction generator (typical published machine data).
%
%   p = scig_params()
%   Fields: Rs, Rr [ohm]; Lls, Llr, Lm [H]; J [kg m^2]; P (pole pairs);
%   f, ws (grid frequency [Hz], [rad/s]); V_ph_pk (peak phase voltage);
%   derived Ls, Lr, D = Ls*Lr - Lm^2; n_sync [rpm]; Tm (mechanical torque,
%   default 0 = no load); fixed_speed (false: speed is a state).

    p.S_rated = 3.36e6;              % VA
    p.V_LL    = 3000;                % V rms line-to-line
    p.f       = 60;                  % Hz
    p.P       = 2;                   % pole pairs
    p.Rs      = 16.623e-3;
    p.Rr      = 18.152e-3;
    p.Lls     = 0.782e-3;
    p.Llr     = 0.782e-3;
    p.Lm      = 27.168e-3;
    p.J       = 1200;
    p.Tm      = 0;

    p.ws      = 2 * pi * p.f;
    p.V_ph_pk = sqrt(2) * p.V_LL / sqrt(3);
    p.Ls      = p.Lls + p.Lm;
    p.Lr      = p.Llr + p.Lm;
    p.D       = p.Ls * p.Lr - p.Lm^2;
    p.n_sync  = 60 * p.f / p.P;
    p.I_rated_pk = sqrt(2) * p.S_rated / (sqrt(3) * p.V_LL);
    p.fixed_speed = false;
end

function f = scig_rhs_handle(p)
%SCIG_RHS_HANDLE  Fast right-hand side f(t, x) for the solvers.
%
%   f = scig_rhs_handle(p)
%
%   d lam_s/dt = v_s - Rs i_s,   d lam_r/dt = -Rr i_r - wr J lam_r,
%   d wr/dt = (P/J)(Te - Tm),    Te = 1.5 P (Lm/D)(lam_dr lam_qs - lam_ds lam_qr).
%   Parameters are folded into constants for speed; run_tests checks this
%   against the same equations written out in full.

    a1 = p.Rs * p.Lr / p.D;   a2 = p.Rs * p.Lm / p.D;
    b1 = p.Rr * p.Lm / p.D;   b2 = p.Rr * p.Ls / p.D;
    kT = 1.5 * p.P * p.Lm / p.D;
    Vp = p.V_ph_pk;  ws = p.ws;
    km = (p.P / p.J) * ~p.fixed_speed;
    Tm = p.Tm;
    f = @(t, x) [ Vp * sin(ws * t) - a1 * x(1) + a2 * x(3);
                 -Vp * cos(ws * t) - a1 * x(2) + a2 * x(4);
                  b1 * x(1) - b2 * x(3) - x(5) * x(4);
                  b1 * x(2) - b2 * x(4) + x(5) * x(3);
                  km * (kT * (x(3) * x(2) - x(1) * x(4)) - Tm) ];
end

function [iabc, Te, nm] = scig_currents(X, p)
%SCIG_CURRENTS  Phase currents, torque and speed from a state history.
%
%   [iabc, Te, nm] = scig_currents(X, p)
%   X     5 x K states from ODE_FIXED_STEP.
%   iabc  3 x K stator phase currents [A]; Te 1 x K torque [N m];
%   nm    1 x K mechanical speed [rpm].

    ids = (p.Lr * X(1, :) - p.Lm * X(3, :)) / p.D;
    iqs = (p.Lr * X(2, :) - p.Lm * X(4, :)) / p.D;
    iabc = [ids; -0.5 * ids + (sqrt(3)/2) * iqs; -0.5 * ids - (sqrt(3)/2) * iqs];
    Te = 1.5 * p.P * (X(1, :) .* iqs - X(2, :) .* ids);
    nm = X(5, :) * 60 / (2 * pi * p.P);
end

function A = scig_electrical_matrix(wr, p)
%SCIG_ELECTRICAL_MATRIX  State matrix of the flux equations at frozen speed.
%
%   A = scig_electrical_matrix(wr, p)
%
%   With the rotor speed wr held constant, d lam/dt = A lam + B v is linear
%   and time-invariant, so its eigenvalues set the stability limit of
%   explicit integrators. Rows/columns: [lam_ds lam_qs lam_dr lam_qr].

    a = p.Rs / p.D;  b = p.Rr / p.D;
    A = [-a * p.Lr,  0,          a * p.Lm,   0;
          0,        -a * p.Lr,   0,          a * p.Lm;
          b * p.Lm,  0,         -b * p.Ls,  -wr;
          0,         b * p.Lm,   wr,        -b * p.Ls];
end

function Te = scig_steady_torque(slip, p)
%SCIG_STEADY_TORQUE  Exact steady-state torque from the equivalent circuit.
%
%   Te = scig_steady_torque(slip, p)
%
%   Per-phase circuit with the magnetising branch in place (Thevenin form,
%   no approximation):  Te = 3 |I_r|^2 (R_r/s) * P / w_s.
%   Positive = motoring (s > 0), negative = generating (s < 0).

    V  = p.V_ph_pk / sqrt(2);                       % rms phase voltage
    Xm = p.ws * p.Lm;  Xls = p.ws * p.Lls;  Xlr = p.ws * p.Llr;
    Zs = p.Rs + 1i * Xls;
    Vth = V * (1i * Xm) / (Zs + 1i * Xm);
    Zth = (1i * Xm * Zs) / (Zs + 1i * Xm);
    Te = zeros(size(slip));
    for k = 1:numel(slip)
        s = slip(k);
        Ir = Vth / (Zth + p.Rr / s + 1i * Xlr);
        Te(k) = 3 * abs(Ir)^2 * (p.Rr / s) * p.P / p.ws;
    end
end

function [i_pk, X] = discrete_steady_state(h, wr, p, method)
%DISCRETE_STEADY_STATE  Periodic steady state that a time-stepping method
%converges to, for the machine at frozen speed (no simulation needed).
%
%   [i_pk, X] = discrete_steady_state(h, wr, p, method)
%
%   At fixed rotor speed the flux equations are linear, x' = A x + B v(t),
%   with sinusoidal v = Re{V e^(i w t)}. A one-step method turns this into a
%   linear recurrence whose periodic solution is x_n = Re{X z^n}, z = e^(i w h):
%     'exact'           X = (i w I - A)^-1 B V
%     'euler'           X = (z I - I - h A)^-1 h B V
%     'backward_euler'  X = (z (I - h A) - I)^-1 h B V z
%     'trapezoidal'     X = ((z-1) I - (h/2)(z+1) A)^-1 (h/2)(z+1) B V
%   i_pk is the resulting peak stator phase current [A]. Comparing with
%   'exact' shows how much a STABLE method still distorts the steady state.

    A = scig_electrical_matrix(wr, p);
    B = [1 0; 0 1; 0 0; 0 0];
    V = p.V_ph_pk * [-1i; -1];          % v_ds = Vp sin(wt), v_qs = -Vp cos(wt)
    I4 = eye(4);
    w = p.ws;
    z = exp(1i * w * h);
    switch lower(method)
        case 'exact',          X = (1i * w * I4 - A) \ (B * V);
        case 'euler',          X = (z * I4 - I4 - h * A) \ (h * B * V);
        case 'backward_euler', X = (z * (I4 - h * A) - I4) \ (h * B * V * z);
        case 'trapezoidal',    X = ((z - 1) * I4 - (h / 2) * (z + 1) * A) \ ((h / 2) * (z + 1) * B * V);
        otherwise, error('discrete_steady_state:method', 'Unknown method "%s".', method);
    end
    ids = (p.Lr * X(1) - p.Lm * X(3)) / p.D;
    i_pk = abs(ids);
end
