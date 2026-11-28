% matching_all.m
% Diseño de adaptación para ZL = 75 - j89 @ 3 GHz (Z0 = 50)
clear; close all; clc;

% ---- Parámetros ----
Z0 = 50;
ZL = 75 - 1j*89;
f = 3e9;
c = 3e8;
lambda = c / f;
beta = 2*pi / lambda;
omega = 2*pi*f;

fprintf('Lambda = %.6g m (%.6g m)\n', lambda, lambda);

%% ------------------------
% a) L-network (serie X y shunt B) - solución numérica
% -------------------------
% Resolvemos las ecuaciones:
% Zin = j*X + 1/(1/ZL + j*B) = 50 (real)
% unknowns: X (ohm), B (S)

% Usamos fsolve (equivalente a nsolve en Python)
opts = optimoptions('fsolve','Display','off','TolFun',1e-12,'TolX',1e-12);
fun = @(v) real(j*v(1) + 1./(1./ZL + 1j*v(2))) - 50 + 1j*(imag(j*v(1) + 1./(1./ZL + 1j*v(2))));
% make system of two real eqns
fun2 = @(v) [ real(1j*v(1) + 1./(1./ZL + 1j*v(2))) - 50;
              imag(1j*v(1) + 1./(1./ZL + 1j*v(2))) ];

x0 = [80; 0.002]; % initial guess
sol = fsolve(fun2, x0, opts);
X_series = sol(1);
B_shunt = sol(2);
L_series = X_series / omega;
C_shunt = B_shunt / omega;

fprintf('\n=== a) L-network ===\n');
fprintf('X_series = %.6f ohm  (L = %.4e H)\n', X_series, L_series);
fprintf('B_shunt = %.6e S  (C = %.4e F)\n', B_shunt, C_shunt);

% Verify
Zp = 1 / (1/ZL + 1j*B_shunt);
Zin_a = 1j*X_series + Zp;
fprintf('Zin (a) = %.6f + j%.6f ohm\n', real(Zin_a), imag(Zin_a));

%% ------------------------
% b) Single-stub paralelo: calcular d tal que Re{y(d)} = 1 (normalizado)
% -------------------------
% funcion z_in(d) y admittance normalizada y(d)
z_in = @(d) Z0*(ZL + 1j*Z0*tan(beta*d)) ./ (Z0 + 1j*ZL*tan(beta*d));
y_norm = @(d) (1 ./ z_in(d)) * Z0;

% Buscamos soluciones entre 0 y lambda/2
d_grid = linspace(1e-6, lambda/2 - 1e-6, 2000);
fvals = arrayfun(@(d) real(y_norm(d)) - 1, d_grid);
% localizar intervalos con cambio de signo
idx = find(fvals(1:end-1).*fvals(2:end) < 0);
d_solutions = [];
for k=1:length(idx)
    a = d_grid(idx(k));
    b = d_grid(idx(k)+1);
    dsol = fzero(@(dd) real(y_norm(dd))-1, [a,b]);
    d_solutions = [d_solutions; dsol];
end
d_solutions = unique(round(d_solutions,12));

fprintf('\n=== b) Single-stub paralelo ===\n');
for k=1:length(d_solutions)
    d = d_solutions(k);
    y = y_norm(d);
    b_needed = - imag(y); % susceptancia normalizada que debe aportar el stub
    
    % shorted stub: y_stub_norm = -j*cot(beta*l) => -cot(beta*l) = b_needed
    cot_val = -b_needed;
    beta_l_short = atan(1./cot_val);
    if beta_l_short < 0
        beta_l_short = beta_l_short + pi;
    end
    l_short = beta_l_short / beta;
    
    % open stub: y_stub_norm = j*tan(beta*l) => tan(beta*l) = -b_needed
    tan_val = -b_needed;
    beta_l_open = atan(tan_val);
    if beta_l_open < 0
        beta_l_open = beta_l_open + pi;
    end
    l_open = beta_l_open / beta;
    
    % Conversión a grados eléctricos
    d_deg      = (d/lambda)*360;
    l_short_deg = (l_short/lambda)*360;
    l_open_deg  = (l_open/lambda)*360;
    
    fprintf('Sol %d: d = %.8f m (%.6f λ, %.2f°)  |  b_needed = %.6f\n', ...
            k, d, d/lambda, d_deg, b_needed);
    fprintf('       stub SC l = %.8f m (%.6f λ, %.2f°)\n', ...
            l_short, l_short/lambda, l_short_deg);
    fprintf('       stub OC l = %.8f m (%.6f λ, %.2f°)\n', ...
            l_open, l_open/lambda, l_open_deg);
end

%% ------------------------
% c) lambda/4 transformer + shunt reactance
% -------------------------
YL = 1/ZL;
B_par = -imag(YL); % shunt susceptance needed to cancel imag part
% if B_par < 0 -> inductor in shunt; compute L
if B_par < 0
    L_par = -1/(omega*B_par); % H
else
    C_par = B_par / omega;
end
G_par = real(YL);
R_x = 1 / G_par;
Z_t = sqrt(Z0 * R_x);
lambda_over_4 = lambda/4;

fprintf('\n=== c) lambda/4 + shunt reactancia ===\n');
fprintf('Y_L = %.6e + j%.6e S\n', real(YL), imag(YL));
fprintf('B_par = %.6e S (%.6e) -> L_par = %.6e H\n', B_par, B_par, L_par);
fprintf('R_x (tras shunt) = %.6f ohm\n', R_x);
fprintf('Z_t (transformer) = %.6f ohm; length = lambda/4 = %.6e m\n', Z_t, lambda_over_4);

% Stub-equivalentes (si se desea stub con Z0=50 => calcular l)
% para stub short: cot(beta*l) = -B_par*Z0
cot_val = -B_par * Z0;
beta_l_short = atan(1./cot_val);
if beta_l_short < 0, beta_l_short = beta_l_short + pi; end
l_short_stub = beta_l_short / beta;
% open stub: tan(beta*l) = B_par*Z0
tan_val = B_par * Z0;
beta_l_open = atan(tan_val);
if beta_l_open < 0, beta_l_open = beta_l_open + pi; end
l_open_stub = beta_l_open / beta;

fprintf('Stub (equiv) SC: l = %.8f m (%.6f lambda)\n', l_short_stub, l_short_stub/lambda);
fprintf('Stub (equiv) OC: l = %.8f m (%.6f lambda)\n', l_open_stub, l_open_stub/lambda);

%% ------------------------
% Comprobaciones (S11) - cálculo directo
% -------------------------
Zin_a = 1j*X_series + 1./(1./ZL + 1j*B_shunt);
Gamma_a = (Zin_a - Z0) / (Zin_a + Z0);
S11_a = 20*log10(abs(Gamma_a));

fprintf('\nComprobaciones (S11):\n');
fprintf('a) S11 (dB) = %.3f dB\n', S11_a);

% Para caso b: validamos una de las soluciones (primera)
d = d_solutions(1);
Z_at_d = z_in(d);
% añadir stub corto de l_short calculado para esa d
y1 = (1 / Z_at_d) * Z0;
b_needed = -imag(y1);
beta_l_short = atan(1/(-b_needed));
if beta_l_short < 0, beta_l_short = beta_l_short + pi; end
l_short = beta_l_short / beta;
Y_stub = -1j * cot(beta*l_short) / Z0;
Zin_b = 1 ./ ( (1 ./ Z_at_d) + Y_stub );
Gamma_b = (Zin_b - Z0)./(Zin_b + Z0);
fprintf('b) ejemplo S11 (sol1) = %.3f dB\n', 20*log10(abs(Gamma_b)));

% Para c: calcular impedancia del conjunto (transformador + shunt)
% impedancia en el extremo del transformador Zx = R_x (por diseño)
Zin_c = (Z_t.^2) ./ R_x; % should be Z0
fprintf('c) Zin (lambda/4 + shunt) = %.6f + j%.6f ohm\n', real(Zin_c), imag(Zin_c));

%% ------------------------
% Plots en carta de Smith (si dispones de RF Toolbox)
% -------------------------
ref = (Z0);
try
    figure;
    % si tienes toolbox: smithchart
    z_norm = ZL / Z0;
    smithchart(z_norm);
    hold on;
    title('Punto carga Z_L normalizada en Carta de Smith');
    % marcar la posición de transformaciones para la opción b
    % (puntos transformados)
catch
    % si no existe smithchart: dibujar coeficiente de reflexión en polar
    figure;
    theta = linspace(0,2*pi,500);
    plot(cos(theta), sin(theta), 'k:'); axis equal; hold on;
    % punto ZL
    GammaL = (ZL - Z0) / (ZL + Z0);
    plot(real(GammaL), imag(GammaL), 'ro','MarkerFaceColor','r');
    title('Diagrama del coeficiente de reflexión (aprox. sustituto para Smith)');
    xlabel('Re{\Gamma}'); ylabel('Im{\Gamma}');
    grid on;
end

fprintf('\nFin del script. Revisa resultados y grafica.\n');
