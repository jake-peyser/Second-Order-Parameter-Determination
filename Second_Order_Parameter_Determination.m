%% Second-Order System Simulation & Bode FRF Parameter Determination
clear; clc; close all;
set(0, 'DefaultFigureWindowStyle', 'docked');

%% User Inputs
omega_n = 0.75;                                 % True natural frequency (rad/s)
zeta = 0.15;                                    % True damping ratio

x0 = 0;                                         % Initial position x0
v0 = 0;                                         % Initial velocity xdot0
f = @(t) exp(-0.1*t).*cos(0.6*t);               % Input forcing 
D = @(t) 0.15*sin(20*t);                        % Unmeasured disturbance 

f_true = @(t) f(t) + D(t);                      % What actually drives the system

omega_a = 0.85;                                 % First test frequency (rad/s)
omega_b = 1.15;                                 % Second test frequency (rad/s)

%% Computation Settings 
dt = 0.001;                                     % Time step (s)
t_end = 2000;                                   % Total simulation time (s)
omega_end = 8.0;                                % Max frequency used for analysis (rad/s)

%% FRF Smoothing: fade out the end of the record before the FFT
taper_on   = true;                              % true = taper on, false = off
taper_frac = 0.25;                              % Fraction of t_end that is faded out

%% Plot Limits (display only)
t_PLOT = 20;                                    % Max time on time plots (s), <= t_end
omega_BODE = 3.0;                               % Max frequency on Bode plot (rad/s), <= omega_end

t = (0:dt:t_end)';
N = length(t);

%% RK4 Integration
x = zeros(N, 1);
v = zeros(N, 1);
a = zeros(N, 1);
u = f(t);                % Known input (all the FRF sees)
d = D(t);                % Disturbance (hidden from the FRF)

x(1) = x0;
v(1) = v0;
a(1) = u(1) + d(1) - 2*zeta*omega_n*v(1) - omega_n^2*x(1);

for k = 1:N-1
    tk = t(k);
    xk = x(k);
    vk = v(k);

    k1x = vk;
    k1v = f_true(tk) - 2*zeta*omega_n*vk - omega_n^2*xk;

    k2x = vk + 0.5*dt*k1v;
    k2v = f_true(tk + 0.5*dt) - 2*zeta*omega_n*(vk + 0.5*dt*k1v) - omega_n^2*(xk + 0.5*dt*k1x);

    k3x = vk + 0.5*dt*k2v;
    k3v = f_true(tk + 0.5*dt) - 2*zeta*omega_n*(vk + 0.5*dt*k2v) - omega_n^2*(xk + 0.5*dt*k2x);

    k4x = vk + dt*k3v;
    k4v = f_true(tk + dt) - 2*zeta*omega_n*(vk + dt*k3v) - omega_n^2*(xk + dt*k3x);

    x(k+1) = xk + (dt/6)*(k1x + 2*k2x + 2*k3x + k4x);
    v(k+1) = vk + (dt/6)*(k1v + 2*k2v + 2*k3v + k4v);
    a(k+1) = u(k+1) + d(k+1) - 2*zeta*omega_n*v(k+1) - omega_n^2*x(k+1);
end

%% FFT & FRF H(omega) = F{xddot} / F{f}
nfft  = 2^nextpow2(8 * N);
win = ones(N, 1);
if taper_on
    % Half-cosine fade from 1 to 0. Cutting the ongoing disturbance off abruptly
    % leaves ripple across the whole FRF; fading it out removes that ripple.
    % The response to f must have died out before the fade starts.
    n_tap = round(taper_frac*N);
    win(end-n_tap+1:end) = 0.5*(1 + cos(pi*(0:n_tap-1)'/(n_tap-1)));
end
A_fft = fft(a .* win, nfft);
F_fft = fft(u .* win, nfft);
H_all = A_fft ./ F_fft;

omega_all = (0:nfft-1)' * (2*pi / (nfft*dt));
pos_idx = omega_all > 0 & omega_all <= omega_end;
w = omega_all(pos_idx);
H = H_all(pos_idx);

H_phase = mod(angle(H), 2*pi);
H_mag = abs(H);

S = gradient(log(H_mag), log(w));
dphase = gradient(H_phase, w);

interp_x = @(x_vec, y_vec, y0, idx1, idx2) x_vec(idx1)+(y0-y_vec(idx1))*(x_vec(idx2)-x_vec(idx1))/(y_vec(idx2)-y_vec(idx1));

%% 1. Peak Magnitude Method
[M, i_max] = max(H_mag);
w_max = w(i_max);

has_peak = (i_max > 1) && (i_max < length(w)) && (M > 1);
if has_peak
    zeta_pm = (1/sqrt(2)) * sqrt(1 - sqrt(1 - M^-2));
    wn_pm = w_max * (1 - M^-2)^(1/4);
else
    zeta_pm = NaN;
    wn_pm = NaN;
end

%% 2. Classical, Three-Point & Two-Point Half-Power Methods
half_lvl = M / sqrt(2);

if has_peak
    i1 = find(H_mag(1:i_max) <= half_lvl, 1, 'last');
    i2 = i_max - 1 + find(H_mag(i_max:end) <= half_lvl, 1, 'first');
else
    i1 = [];
    i2 = [];
end

has_hp = ~isempty(i1) && ~isempty(i2) && i1 < length(w) && i2 > 1;
if has_hp
    w1 = interp_x(w, H_mag, half_lvl, i1, i1+1);
    w2 = interp_x(w, H_mag, half_lvl, i2-1, i2);
    dw = w2 - w1;
    q = dw/(2*w_max);

    % Classical (light damping): zeta = (w2 - w1)/(2*wn), with wn = w_max
    wn_hp = w_max;
    zeta_hp = q;

    D3 = sqrt(2 - 4*(1 + sqrt(1 + 8*q^2))^-2);
    zeta_3p = (1/sqrt(2)) * sqrt(1 - 1/D3);
    wn_3p = w_max/sqrt(D3);

    wn_2p = (2/(w1^-4 + w2^-4))^(1/4);
    zeta_2p = (1/sqrt(2))*sqrt(1 - (w1^2 + w2^2)/sqrt(2*(w1^4 + w2^4)));
else
    w1 = NaN; w2 = NaN;
    dw = NaN; q = NaN; D3 = NaN;
    zeta_hp = NaN; wn_hp = NaN;
    zeta_3p = NaN; wn_3p = NaN;
    zeta_2p = NaN; wn_2p = NaN;
end

%% 4. Phase Method
ip = find(H_phase(1:end-1) >= pi/2 & H_phase(2:end) < pi/2);   % All downward crossings
[~, k_near] = min(abs(w(ip) - w_max));                          % Keep the one nearest the peak
ip = ip(k_near);
if ~isempty(ip)
    wn_ph = interp_x(w, H_phase, pi/2, ip, ip+1);
    dph_at_wn = interp1(w, dphase, wn_ph);
    zeta_ph = -1 / (wn_ph * dph_at_wn);
else
    wn_ph = NaN;
    zeta_ph = NaN;
    dph_at_wn = NaN;
end

%% 5. Unit Slope Method
is_u = find(S(1:end-1) >= 1 & S(2:end) < 1);                    % All downward crossings
[~, k_near] = min(abs(w(is_u) - w_max));                        % Keep the one nearest the peak
is_u = is_u(k_near);
if ~isempty(is_u)
    wn_us = interp_x(w, S, 1, is_u, is_u+1);
    Q_us = interp1(w, H_mag, wn_us);
    zeta_us = 1/(2*Q_us);
else
    wn_us = NaN;
    zeta_us = NaN;
    Q_us = NaN;
end

%% 6. Quality Factor Method
Q_val = interp1(w, H_mag, wn_ph);
zeta_qf = 1/(2*Q_val);

%% 7. Low-Frequency Curvature Method
% Below resonance, w^2/|H| ~ wn^2 - (1 - 2*zeta^2)*w^2, so the intercept is wn^2.
lf_idx = w >= 0.2*w_max & w <= 0.5*w_max;
p_lf = polyfit(w(lf_idx).^2, w(lf_idx).^2 ./ H_mag(lf_idx), 1);
wn_curv = sqrt(max(p_lf(2), 0));

%% 8. Distinct-Frequency Method
Ha = interp1(w, H_mag, omega_a);
Hb = interp1(w, H_mag, omega_b);

wn_df = ((omega_a^2*(Ha^-2 - 1) - omega_b^2*(Hb^-2 - 1))/(omega_a^-2 - omega_b^-2))^(1/4);
zeta_df = (1/sqrt(2))*sqrt(1 - wn_df^2/(2*omega_a^2) + (omega_a^2/(2*wn_df^2))*(Ha^-2 - 1));

%% 9. Single-Frequency Method
Sa = interp1(w, S, omega_a);
wn_sf = omega_a*(1 - Ha^-2*(1 - Sa))^(1/4);
zeta_sf = (1/sqrt(2))*sqrt(1 - wn_sf^2/(2*omega_a^2) + (omega_a^2/(2*wn_sf^2))*(Ha^-2 - 1));

%% Print Results
fprintf('dω = %.6f rad/s (nFFT = %d)\n', 2*pi/(nfft*dt), nfft);
fprintf('Method                         |  omega_n (rad/s)  |   zeta\n');
fprintf('--------------------------------------------------------------\n');
fprintf('True Values                    |  %14.6f   |  %10.6f\n', omega_n, zeta);
fprintf('Peak Magnitude                 |  %14.6f   |  %10.6f\n', wn_pm,   zeta_pm);
fprintf('Classical Half-Power           |  %14.6f   |  %10.6f\n', wn_hp,   zeta_hp);
fprintf('Three-Point Half-Power         |  %14.6f   |  %10.6f\n', wn_3p,   zeta_3p);
fprintf('Two-Point Half-Power           |  %14.6f   |  %10.6f\n', wn_2p,   zeta_2p);
fprintf('Quality Factor (w/ Phase ωn)   |  %14.6f   |  %10.6f\n', wn_ph,   zeta_qf);
fprintf('Phase                          |  %14.6f   |  %10.6f\n', wn_ph,   zeta_ph);
fprintf('Unit Slope                     |  %14.6f   |  %10.6f\n', wn_us,   zeta_us);
fprintf('Low-Frequency Curvature        |  %14.6f   |      N/A\n', wn_curv);
fprintf('Distinct-Frequency (ωa, ωb)    |  %14.6f   |  %10.6f\n', wn_df,   zeta_df);
fprintf('Single-Frequency (ωa)          |  %14.6f   |  %10.6f\n', wn_sf,   zeta_sf);
fprintf('------------------------------------------------------------------------------------\n');
%% Print Intermediate Quantities
rows = {                                        % {quantity, value, unit, used by}
    'M = max|H|',           M,           '-',       'Peak, Half-Power'
    'ωmax',            w_max,       'rad/s',   'Peak, Half-Power'
    'M/√2',            half_lvl,    '-',       'Half-Power'
    'ω1',              w1,          'rad/s',   'Half-Power'
    'ω2',              w2,          'rad/s',   'Half-Power'
    'Δω',          dw,          'rad/s',   'Half-Power'
    'q = Δω/(2ωmax)',     q,           '-',       'Classical'
    'Q = |H(ωn_phase)|',    Q_val,       '-',       'Quality Factor'
    'd(arg H)/dω at ωn',    dph_at_wn,   's/rad',   'Phase'
    'Q = |H(ωn_slope)|',    Q_us,        '-',       'Unit Slope'
    'LF slope',             p_lf(1),     '-',       'Low-Freq Curvature'
    '|H(ωa)|',         Ha,          '-',       'Distinct, Single'
    '|H(ωb)|',         Hb,          '-',       'Distinct'
    'S(ωa)',           Sa,          '-',       'Single'
    };

fprintf('\nIntermediate Quantity          |      Value        |  Unit       |  Used by\n');
fprintf('------------------------------------------------------------------------------------\n');
for k = 1:size(rows, 1)
    fprintf('%-30s |  %14.6f   |  %-10s |  %s\n', rows{k, :});
end

%% Styling (Vivid, High-Contrast Palette)
c_blue  = [0.04, 0.36, 0.82];   % Vivid cobalt primary curve
c_red   = [0.90, 0.14, 0.16];   % Bright crimson peak / omega_max
c_purp  = [0.62, 0.14, 0.82];   % Vibrant magenta-violet (omega_a, omega_b)
c_teal  = [0.02, 0.58, 0.56];   % Crisp teal half-power / bandwidth
grid_c  = [0.84, 0.86, 0.90];

%% Figure 1: Time Response x(t) and Input Forcing f(t)
fig_t = figure('Name', 'Time Response', 'Color', 'w', 'GraphicsSmoothing', 'on');
tl_t  = tiledlayout(fig_t, 2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');

ax_t = nexttile(tl_t, 1);
plot(ax_t, t, x, 'Color', c_blue, 'LineWidth', 1.6);
ylabel(ax_t, '$x(t)$', 'Interpreter', 'latex');
title(ax_t, sprintf('Time Response ($\\omega_n = %.3g\\ \\mathrm{rad/s}$, $\\zeta = %.3g$, $x_0 = %.3g$, $\\dot{x}_0 = %.3g$)', ...
    omega_n, zeta, x0, v0), 'Interpreter', 'latex', 'FontSize', 12);

ax_f = nexttile(tl_t, 2);
plot(ax_f, t, u, 'Color', c_red, 'LineWidth', 1.6);
hold(ax_f, 'on');
plot(ax_f, t, d, 'Color', c_purp, 'LineWidth', 1.2);
legend(ax_f, {'$f(t)$', '$D(t)$'}, 'Interpreter', 'latex');
xlabel(ax_f, '$t\ (\mathrm{s})$', 'Interpreter', 'latex');
ylabel(ax_f, 'Input', 'Interpreter', 'latex');
title(ax_f, 'Input Forcing and Disturbance', 'Interpreter', 'latex', 'FontSize', 12);

for ax = [ax_t, ax_f]
    grid(ax, 'on');
    box(ax, 'off');
    ax.GridColor = grid_c;
    ax.GridAlpha = 1.0;
    ax.TickLabelInterpreter = 'latex';
    ax.FontSize = 10;
end
linkaxes([ax_t, ax_f], 'x');
xlim(ax_t, [0, t_PLOT]);

%% Figure 2: Bode Plot (Linear omega, standard log10 |H| ticks, argument below)
fig_b = figure('Name', 'Bode FRF', 'Color', 'w', 'GraphicsSmoothing', 'on');
tl    = tiledlayout(fig_b, 2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');

ax_mag = nexttile(tl, 1);
semilogy(ax_mag, w, max(H_mag, eps), 'Color', c_blue, 'LineWidth', 2.0);
xlim(ax_mag, [0, omega_BODE]);
bode_mask = w <= omega_BODE;
exp_lo = max(-2, floor(log10(max(min(H_mag(bode_mask)), eps))));
exp_hi = ceil(log10(max(H_mag(bode_mask))));
yticks(ax_mag, 10.^(exp_lo:exp_hi));
ylim(ax_mag, [10^exp_lo, 10^exp_hi]);
grid(ax_mag, 'on');
box(ax_mag, 'off');
ax_mag.YMinorTick = 'on';
ax_mag.YMinorGrid = 'off';
ax_mag.GridColor  = grid_c;
ax_mag.GridAlpha  = 1.0;
ax_mag.TickLabelInterpreter = 'latex';
ax_mag.FontSize   = 10;
ylabel(ax_mag, '$|H(\omega)|$', 'Interpreter', 'latex');
title(ax_mag, 'Bode Frequency Response: $H(\omega) = \mathcal{F}\{\ddot{x}\}/\mathcal{F}\{f\}$', ...
    'Interpreter', 'latex', 'FontSize', 12);

ax_ph = nexttile(tl, 2);
plot(ax_ph, w, H_phase, 'Color', c_blue, 'LineWidth', 2.0);
xlim(ax_ph, [0, omega_BODE]);
k_hi = max(4, ceil(max(H_phase(bode_mask)) / (pi/4)));   % Top tick, in multiples of pi/4
ylim(ax_ph, [-0.1, k_hi*pi/4 + 0.15]);
yticks(ax_ph, (0:k_hi) * pi/4);
ph_lbl = {'$0$', '$\pi/4$', '$\pi/2$', '$3\pi/4$', '$\pi$', ...
    '$5\pi/4$', '$3\pi/2$', '$7\pi/4$', '$2\pi$'};
yticklabels(ax_ph, ph_lbl(1:k_hi+1));
grid(ax_ph, 'on');
box(ax_ph, 'off');
ax_ph.GridColor = grid_c;
ax_ph.GridAlpha = 1.0;
ax_ph.TickLabelInterpreter = 'latex';
ax_ph.FontSize = 10;
xlabel(ax_ph, '$\omega\ (\mathrm{rad/s})$', 'Interpreter', 'latex');
ylabel(ax_ph, '$\arg H(\omega)\ (\mathrm{rad})$', 'Interpreter', 'latex');

linkaxes([ax_mag, ax_ph], 'x');

%% Figure 3: Zoomed Resonance Plot (clipped verticals, aligned bottom labels)
if has_peak
    w_z_lo = max(0, omega_n * 0.72);
    w_z_hi = omega_n * 1.28;
    if has_hp
        w_z_lo = min(w_z_lo, w1 * 0.94);
        w_z_hi = max(w_z_hi, w2 * 1.06);
    end
    w_z_lo = min(w_z_lo, omega_a * 0.92);
    w_z_hi = max(w_z_hi, omega_b * 1.06);

    z_mask   = w >= w_z_lo & w <= w_z_hi;
    exp_lo_z = max(-2, floor(log10(max(min(H_mag(z_mask)), eps))));
    exp_hi_z = ceil(log10(max(H_mag(z_mask))));
    y_bot_z  = 10^exp_lo_z;
    y_top_z  = 10^exp_hi_z;

    fig_z = figure('Name', 'Resonance Detail', 'Color', 'w', 'GraphicsSmoothing', 'on');
    ax_z  = axes(fig_z);
    hold(ax_z, 'on');
    set(ax_z, 'YScale', 'log');

    plot(ax_z, w, max(H_mag, eps), 'Color', c_blue, 'LineWidth', 2.1);

    % Horizontal level lines
    ln = yline(ax_z, M, '-', 'Color', c_red, 'LineWidth', 1.1);
    ln.Color = [c_red, 0.55];
    if has_hp
        ln = yline(ax_z, half_lvl, '-', 'Color', c_teal, 'LineWidth', 1.1);
        ln.Color = [c_teal, 0.55];
    end

    % Vertical segments capped at each intersection point
    plot([w_max, w_max], [y_bot_z, M], '-', 'Color', [c_red, 0.55], 'LineWidth', 1.1);
    if has_hp
        plot([w1, w1], [y_bot_z, half_lvl], '-', 'Color', [c_teal, 0.45], 'LineWidth', 1.0);
        plot([w2, w2], [y_bot_z, half_lvl], '-', 'Color', [c_teal, 0.45], 'LineWidth', 1.0);
    end
    plot([omega_a, omega_a], [y_bot_z, Ha], '-', 'Color', [c_purp, 0.45], 'LineWidth', 1.0);
    plot([omega_b, omega_b], [y_bot_z, Hb], '-', 'Color', [c_purp, 0.45], 'LineWidth', 1.0);

    % Intersection markers
    plot(ax_z, w_max, M, 'o', 'Color', c_red, 'MarkerFaceColor', c_red, 'MarkerSize', 6.5);
    if has_hp
        plot(ax_z, [w1, w2], [half_lvl, half_lvl], 'o', 'Color', c_teal, ...
            'MarkerFaceColor', c_teal, 'MarkerSize', 6);
    end
    plot(ax_z, [omega_a, omega_b], [Ha, Hb], 'd', 'Color', c_purp, ...
        'MarkerFaceColor', c_purp, 'MarkerSize', 6);

    xlim(ax_z, [w_z_lo, w_z_hi]);
    yticks(ax_z, 10.^(exp_lo_z:exp_hi_z));
    ylim(ax_z, [y_bot_z, y_top_z]);

    % Level tags
    text(ax_z, w_z_hi - 0.015, M * 1.15, '$M$', ...
        'Interpreter', 'latex', 'Color', c_red, 'HorizontalAlignment', 'right', 'FontSize', 10, 'FontWeight', 'bold');
    if has_hp
        text(ax_z, w_z_lo + 0.015, half_lvl * 0.76, '$\frac{M}{\sqrt{2}}$', ...
            'Interpreter', 'latex', 'Color', c_teal, 'HorizontalAlignment', 'left', 'FontSize', 10, 'FontWeight', 'bold');
    end

    % Peak label above M
    text(ax_z, w_max, M * 1.25, '$\omega_{\max}$', ...
        'Interpreter', 'latex', 'Color', c_red, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', 10, 'FontWeight', 'bold');

    % Aligned bottom row for omega_a, omega_b, omega_1, omega_2
    y_lbl = y_bot_z * 1.18;
    text(ax_z, omega_a - 0.01, y_lbl, '$\omega_a$', ...
        'Interpreter', 'latex', 'Color', c_purp, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom', 'FontSize', 10, 'FontWeight', 'bold');
    text(ax_z, omega_b - 0.01, y_lbl, '$\omega_b$', ...
        'Interpreter', 'latex', 'Color', c_purp, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom', 'FontSize', 10, 'FontWeight', 'bold');
    if has_hp
        text(ax_z, w1 - 0.008, y_lbl, '$\omega_1$', ...
            'Interpreter', 'latex', 'Color', c_teal, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom', 'FontSize', 10, 'FontWeight', 'bold');
        text(ax_z, w2 + 0.008, y_lbl, '$\omega_2$', ...
            'Interpreter', 'latex', 'Color', c_teal, 'HorizontalAlignment', 'left', 'VerticalAlignment', 'bottom', 'FontSize', 10, 'FontWeight', 'bold');

        % Bandwidth arrow <-> between omega_1 and omega_2
        y_bw = sqrt(y_bot_z * half_lvl);                  % Midway on the log scale
        dec  = exp_hi_z - exp_lo_z;                       % Decades shown
        hl   = min(0.02*(w_z_hi - w_z_lo), dw/4);         % Arrowhead length
        hk   = 10^(0.012*dec);                            % Arrowhead half-height (ratio)
        plot(ax_z, [w1 + hl, w2 - hl], [y_bw, y_bw], '-', 'Color', c_teal, 'LineWidth', 1.2);
        patch(ax_z, [w1, w1 + hl, w1 + hl], [y_bw, y_bw*hk, y_bw/hk], c_teal, 'EdgeColor', 'none');
        patch(ax_z, [w2, w2 - hl, w2 - hl], [y_bw, y_bw*hk, y_bw/hk], c_teal, 'EdgeColor', 'none');
        text(ax_z, (w1 + w2)/2, y_bw*hk, '$\Delta\omega$', ...
            'Interpreter', 'latex', 'Color', c_teal, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
            'BackgroundColor', 'w', 'Margin', 1, 'FontSize', 10, 'FontWeight', 'bold');
    end

    grid(ax_z, 'on');
    box(ax_z, 'off');
    ax_z.YMinorTick = 'on';
    ax_z.YMinorGrid = 'off';
    ax_z.GridColor  = grid_c;
    ax_z.GridAlpha  = 1.0;
    ax_z.TickLabelInterpreter = 'latex';
    ax_z.FontSize   = 10;
    xlabel(ax_z, '$\omega\ (\mathrm{rad/s})$', 'Interpreter', 'latex');
    ylabel(ax_z, '$|H(\omega)|$', 'Interpreter', 'latex');
    title(ax_z, 'Resonance Detail', 'Interpreter', 'latex', 'FontSize', 12);
end
