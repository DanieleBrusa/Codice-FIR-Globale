%% test_example.m
% Script di test per FIR Global Smoothing 5-assi.
% 4 percorsi: angolo retto 3D, cerchio 3D, elica, random path.

clear; clc; close all;

%% ===== Selezione figura =====
fprintf('Seleziona il percorso di test:\n');
fprintf('  1 - Angolo retto 3D\n');
fprintf('  2 - Cerchio 3D\n');
fprintf('  3 - Elica\n');
fprintf('  4 - Random path\n');
scelta = input('Scelta: ');

%% ===== Parametri comuni =====
T1  = input('T1 [s] (default 0.040): ');
if isempty(T1), T1 = 0.040; end
T2  = input('T2 [s] (default 0.020): ');
if isempty(T2), T2 = 0.020; end
Ts  = input('Ts [s] (default 0.001): ');
if isempty(Ts), Ts = 0.001; end
F   = input('Feedrate F [mm/s] (default 200): ');
if isempty(F), F = 200; end
tol_tcp = input('Tolleranza TCP [mm] (default 1.0): ');
if isempty(tol_tcp), tol_tcp = 1.0; end
tol_ori = input('Tolleranza ORI [rad] (default 0.01): ');
if isempty(tol_ori), tol_ori = 0.01; end

%% ===== Selezione solver =====
fprintf('\nMetodo risolutivo per alpha:\n');
fprintf('  1 - poly  (polinomio 4° grado, default)\n');
fprintf('  2 - fzero (fzero MATLAB su equazione errore)\n');
solver_choice = input('Scelta (default 1): ');
if isempty(solver_choice) || solver_choice == 1
    solver_method = 'poly';
else
    solver_method = 'fzero';
end

%% ===== Selezione funzione principale =====
fprintf('\nFunzione di smoothing:\n');
fprintf('  1 - fir_global_smoothing         (dinamica, default)\n');
fprintf('  2 - fir_global_smoothing_static  (statica, alpha indipendenti)\n');
func_choice = input('Scelta (default 1): ');
if isempty(func_choice) || func_choice == 1
    use_static = false;
else
    use_static = true;
end

%% ===== Generazione percorso =====
switch scelta
    case 1
        %% --- Angolo retto 3D ---
        N_seg = input('Numero segmenti per lato (default 10): ');
        if isempty(N_seg), N_seg = 10; end
        L_seg = input('Lunghezza segmento [mm] (default 5): ');
        if isempty(L_seg), L_seg = 5; end

        % Primo lato lungo X, secondo lungo Y, terzo lungo Z
        P = zeros(3*N_seg + 1, 3);
        for ii = 1:N_seg
            P(ii+1, :) = P(ii, :) + [L_seg, 0, 0];
        end
        for ii = 1:N_seg
            idx = N_seg + ii;
            P(idx+1, :) = P(idx, :) + [0, L_seg, 0];
        end
        for ii = 1:N_seg
            idx = 2*N_seg + ii;
            P(idx+1, :) = P(idx, :) + [0, 0, L_seg];
        end
        nome = 'Angolo retto 3D';

    case 2
        %% --- Cerchio 3D ---
        N_pts = input('Numero punti sul cerchio (default 50): ');
        if isempty(N_pts), N_pts = 50; end
        R = input('Raggio [mm] (default 20): ');
        if isempty(R), R = 20; end

        theta = linspace(0, 2*pi, N_pts+1)';
        ang_tilt = deg2rad(30);
        P = [R*cos(theta), R*sin(theta)*cos(ang_tilt), R*sin(theta)*sin(ang_tilt)];
        nome = 'Cerchio 3D';

    case 3
        %% --- Elica ---
        N_pts = input('Numero punti (default 80): ');
        if isempty(N_pts), N_pts = 80; end
        R = input('Raggio [mm] (default 15): ');
        if isempty(R), R = 15; end
        passo = input('Passo [mm] (default 5): ');
        if isempty(passo), passo = 5; end
        n_giri = input('Numero giri (default 3): ');
        if isempty(n_giri), n_giri = 3; end

        theta = linspace(0, 2*pi*n_giri, N_pts+1)';
        P = [R*cos(theta), R*sin(theta), passo/(2*pi)*theta];
        nome = 'Elica';

    case 4
        %% --- Random path ---
        N_seg = input('Numero segmenti (default 30): ');
        if isempty(N_seg), N_seg = 30; end
        L_seg = input('Lunghezza segmento [mm] (default 8): ');
        if isempty(L_seg), L_seg = 8; end

        rng(42);
        P = zeros(N_seg + 1, 3);
        for ii = 1:N_seg
            dir = randn(1, 3);
            dir = dir / norm(dir);
            P(ii+1, :) = P(ii, :) + L_seg * dir;
        end
        nome = 'Random path';

    otherwise
        error('Scelta non valida.');
end

M = size(P, 1);

%% ===== Generazione orientamenti =====
O = zeros(M, 3);
for ii = 1:M
    tilt = deg2rad(5 + 3*sin(2*pi*ii/M));
    phi  = 2*pi*ii/M;
    O(ii, :) = [sin(tilt)*cos(phi), sin(tilt)*sin(phi), cos(tilt)];
    O(ii, :) = O(ii, :) / norm(O(ii, :));
end

points = [P, O];
fprintf('\nPercorso: %s, %d punti\n', nome, M);

%% ===== Smoothing =====
if use_static
    [points_final, F_final, alpha, epsilon_TCP, epsilon_ORI] = ...
        fir_global_smoothing_static(points, F, T1, T2, Ts, tol_tcp, tol_ori, solver_method);
else
    [points_final, F_final, alpha, epsilon_TCP, epsilon_ORI] = ...
        fir_global_smoothing(points, F, T1, T2, Ts, tol_tcp, tol_ori, solver_method);
end

%% ===== Errore geometrico: max distanza curva<->spezzata =====
% Metodo: distanza punto-segmento con tracking monotono sui segmenti.

curve_xyz = points_final(:, 1:3);
poly_xyz = P;

[max_c2p, idx_c2p, idx_seg_c2p] = max_distance_points_polyline(curve_xyz, poly_xyz);
[max_p2c, idx_p2c, idx_seg_p2c] = max_distance_points_polyline(poly_xyz, curve_xyz);
max_err = max(max_c2p, max_p2c);

% Identificare il punto piu' distante e la proiezione sul segmento
if max_c2p >= max_p2c
    far_point = curve_xyz(idx_c2p, :);
    [~, proj_point] = point_segment_closest(far_point, poly_xyz(idx_seg_c2p, :), poly_xyz(idx_seg_c2p+1, :));
    far_label = sprintf('max %.4f mm', max_err);
else
    far_point = poly_xyz(idx_p2c, :);
    [~, proj_point] = point_segment_closest(far_point, curve_xyz(idx_seg_p2c, :), curve_xyz(idx_seg_p2c+1, :));
    far_label = sprintf('max %.4f mm', max_err);
end

fprintf('\nErrore max (curva->spezzata): %.6f mm\n', max_c2p);
fprintf('Errore max (spezzata->curva): %.6f mm\n', max_p2c);
fprintf('Errore max complessivo: %.6f mm\n', max_err);
if max_err <= tol_tcp
    fprintf('ESITO: PASS (<= tol_tcp=%.4f mm)\n', tol_tcp);
else
    fprintf('ESITO: FAIL (> tol_tcp=%.4f mm)\n', tol_tcp);
end

%% ===== Plot =====
figure('Name', nome, 'Position', [100 100 1200 500]);

% --- Percorso originale vs lisciato ---
subplot(1, 2, 1);
plot3(P(:,1), P(:,2), P(:,3), 'b-o', 'LineWidth', 1.2, 'MarkerSize', 4, ...
    'DisplayName', 'Originale');
hold on;
plot3(points_final(:,1), points_final(:,2), points_final(:,3), 'r-', ...
    'LineWidth', 1, 'DisplayName', 'Lisciato');
% Evidenziare il punto piu' distante e il segmento di misura
plot3(far_point(1), far_point(2), far_point(3), 'mo', 'MarkerSize', 8, ...
    'MarkerFaceColor', 'm', 'DisplayName', 'Punto max errore');
plot3([far_point(1) proj_point(1)], [far_point(2) proj_point(2)], [far_point(3) proj_point(3)], ...
    'm--', 'LineWidth', 1.2, 'DisplayName', 'Distanza max');
text(far_point(1), far_point(2), far_point(3), ['  ' far_label], 'Color', 'm');
hold off;
xlabel('X [mm]'); ylabel('Y [mm]'); zlabel('Z [mm]');
title([nome ' - Toolpath']);
legend('Location', 'best');
grid on; axis equal;
view(3);

% --- Profilo alpha ---
subplot(1, 2, 2);
bar(alpha, 'FaceColor', [0.3 0.6 0.9]);
xlabel('Blocco');
ylabel('\alpha');
title('Feed Override \alpha');
ylim([0 1.1]);
grid on;

sgtitle(sprintf('%s - F=%g mm/s, T1=%g s, T2=%g s', nome, F, T1, T2));


%% ===== Funzioni helper =====
function [max_err, idx_point, idx_seg] = max_distance_points_polyline(points_xyz, poly_xyz)
% MAX_DISTANCE_POINTS_POLYLINE Calcola la max distanza punti->spezzata.
%   Tracking monotono sui segmenti per efficienza.

    n_points = size(points_xyz, 1);
    n_seg = size(poly_xyz, 1) - 1;

    max_err = -inf;
    idx_point = 1;
    idx_seg = 1;

    seg_idx = 1;
    for i = 1:n_points
        p = points_xyz(i, :);

        % Avanza finche' il segmento successivo riduce la distanza
        while seg_idx < n_seg
            d_curr = point_segment_distance(p, poly_xyz(seg_idx, :), poly_xyz(seg_idx+1, :));
            d_next = point_segment_distance(p, poly_xyz(seg_idx+1, :), poly_xyz(seg_idx+2, :));
            if d_next <= d_curr
                seg_idx = seg_idx + 1;
            else
                break;
            end
        end

        d = point_segment_distance(p, poly_xyz(seg_idx, :), poly_xyz(seg_idx+1, :));
        if d > max_err
            max_err = d;
            idx_point = i;
            idx_seg = seg_idx;
        end
    end
end


function d = point_segment_distance(p, a, b)
% POINT_SEGMENT_DISTANCE Distanza punto-segmento in 3D
    ab = b - a;
    ap = p - a;
    denom = dot(ab, ab);
    if denom < 1e-15
        d = norm(p - a);
        return;
    end
    t = dot(ap, ab) / denom;
    t = max(0, min(1, t));
    proj = a + t * ab;
    d = norm(p - proj);
end

function [d, proj] = point_segment_closest(p, a, b)
% POINT_SEGMENT_CLOSEST Distanza e punto di proiezione sul segmento
    ab = b - a;
    ap = p - a;
    denom = dot(ab, ab);
    if denom < 1e-15
        proj = a;
        d = norm(p - a);
        return;
    end
    t = dot(ap, ab) / denom;
    t = max(0, min(1, t));
    proj = a + t * ab;
    d = norm(p - proj);
end
