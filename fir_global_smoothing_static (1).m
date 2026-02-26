function [points_final, F_final, alpha, epsilon_TCP, epsilon_ORI] = ...
    fir_global_smoothing_static(points, F, T1, T2, Ts, error_max_tcp, error_max_ori, solver_method)
% FIR_GLOBAL_SMOOTHING_STATIC Smoothing globale di toolpath 5-assi - versione statica.
%
%   Come fir_global_smoothing, ma calcola gli errori e gli alpha usando sempre
%   i valori originali (statici) di Fk, Tv, omega, senza che le modifiche
%   alpha dei corner precedenti influenzino i calcoli dei corner successivi.
%   Questo porta a valori di alpha più vicini alla tolleranza in ogni angolo.
%
%   Input:
%     points        - matrice (M x 6) [x, y, z, i, j, k] punti CL-data
%     F             - feedrate tangenziale [mm/s] (scalare o vettore Mx1)
%     T1            - prima costante di tempo del filtro FIR [s] (T1 > T2)
%     T2            - seconda costante di tempo del filtro FIR [s]
%     Ts            - tempo di campionamento del servo loop [s]
%     error_max_tcp - tolleranza errore di blending TCP [mm]
%     error_max_ori - tolleranza errore di blending ORI [rad]
%     solver_method - (opzionale) metodo risolutivo per alpha:
%                     'poly'  = solver polinomiale 4° grado (default)
%                     'fzero' = fzero MATLAB su equazione errore diretto
%
%   Output:
%     points_final  - matrice (N_samples x 6) toolpath interpolato liscio
%     F_final       - vettore (Nblocks x 1) feedrate modulati [mm/s]
%     alpha         - vettore (Nblocks x 1) fattori di override per ogni blocco
%     epsilon_TCP   - vettore (Ncorners x 1) errori TCP post-override [mm]
%     epsilon_ORI   - vettore (Ncorners x 1) errori ORI post-override [rad]
%
%   Riferimento: Articolo FIR Global Smoothing, Sezioni 2-3

    % Default solver_method
    if nargin < 8 || isempty(solver_method)
        solver_method = 'poly';
    end

    %% ===== STEP 1: Estrazione dati e validazione =====
    M = size(points, 1);
    Nblocks = M - 1;
    Ncorners = M - 2;

    P = points(:, 1:3);
    O = points(:, 4:6);

    for ii = 1:M
        nrm = norm(O(ii, :));
        if nrm > 1e-15
            O(ii, :) = O(ii, :) / nrm;
        end
    end

    if isscalar(F)
        F_input = F * ones(Nblocks, 1);
    else
        F_input = F(1:Nblocks);
    end

    %% ===== STEP 2: Preprocessing - Creazione impulsi rettangolari =====
    Lk    = zeros(Nblocks, 1);
    th_k  = zeros(Nblocks, 1);
    Tv    = zeros(Nblocks, 1);
    Fk    = zeros(Nblocks, 1);
    omega = zeros(Nblocks, 1);
    t_dir = zeros(Nblocks, 3);
    r_dir = zeros(Nblocks, 3);
    t_dir_ori = zeros(Nblocks, 3);

    for blk = 1:Nblocks
        % Lunghezza lineare (Eq. 2)
        dP = P(blk+1, :) - P(blk, :);
        Lk(blk) = norm(dP);

        % Feed direction TCP (Eq. 3)
        if Lk(blk) > 1e-15
            t_dir(blk, :) = dP / Lk(blk);
        else
            t_dir(blk, :) = [0, 0, 0];
        end

        % Angolo tra orientamenti (Eq. 2)
        dot_OO = dot(O(blk, :), O(blk+1, :));
        dot_OO = max(min(dot_OO, 1), -1);
        th_k(blk) = acos(dot_OO);

        % Feed direction ORI (Eq. 4)
        cross_OO = cross(O(blk, :), O(blk+1, :));
        norm_cross = norm(cross_OO);
        if norm_cross > 1e-10
            r_dir(blk, :) = cross_OO / norm_cross;
        else
            r_dir(blk, :) = [0, 0, 0];
            th_k(blk) = 0;
        end

        % Direzione angolare per blending ORI (Eq. 31)
        dO = O(blk+1, :) - O(blk, :);
        norm_dO = norm(dO);
        if norm_dO > 1e-10
            t_dir_ori(blk, :) = dO / norm_dO;
        else
            t_dir_ori(blk, :) = [0, 0, 0];
        end

        % Durata impulso arrotondata a multipli di Ts (Eq. 2)
        Tv_raw = Lk(blk) / F_input(blk);
        n_samples = max(round(Tv_raw / Ts), 1);
        Tv(blk) = n_samples * Ts;

        % Ricalcolare feedrate per preservare lunghezza (Eq. 2)
        Fk(blk) = Lk(blk) / Tv(blk);

        % Velocità angolare (Eq. 2)
        if Tv(blk) > 0
            omega(blk) = th_k(blk) / Tv(blk);
        else
            omega(blk) = 0;
        end
    end

    %% ===== STEP 3: Ciclo di windowing - APPROCCIO STATICO =====
    % Usa sempre i valori ORIGINALI Fk, Tv, omega per calcolare errori e alpha.
    % Gli alpha dei corner precedenti NON influenzano i calcoli dei corner successivi.

    alpha = ones(Nblocks, 1);

    for kc = 1:Ncorners
        k = kc;

        % --- Calcolo parametri finestra con Tv ORIGINALI ---
        [m, n, m1, m2, n1, n2] = compute_window_params(k, Tv, T1, T2, Nblocks);

        if m == 0 && n == 0
            continue;
        end

        % --- Calcolo errori con Fk, Tv, omega ORIGINALI (non modulati) ---
        [eps_tcp, eps_ori, ~, ~, ~, ~] = compute_window_errors(...
            k, Fk, Tv, omega, t_dir, t_dir_ori, O, ...
            T1, T2, m, n, m1, m2, n1, n2);

        % --- Controllo tolleranze (Flowchart Fig. 9) ---
        need_tcp_control = eps_tcp > error_max_tcp;
        need_ori_control = eps_ori > error_max_ori;

        if ~need_tcp_control && ~need_ori_control
            continue;
        end

        % --- Calcolo alpha_k in base al solver scelto ---
        if strcmp(solver_method, 'fzero')
            % ===== Percorso fzero: risoluzione diretta senza polinomio =====
            alpha_k = solve_alpha_fzero(k, Fk, Tv, omega, ...
                t_dir, t_dir_ori, O, T1, T2, m, n, ...
                error_max_tcp, error_max_ori, need_tcp_control, need_ori_control);

            % Fallback al solver polinomiale se fzero fallisce
            if isnan(alpha_k)
                warning('Corner %d: fzero fallito, fallback a solver polinomiale.', kc);
                alpha_k = solve_alpha_poly_path_static(kc, k, Fk, Tv, omega, ...
                    t_dir, t_dir_ori, O, T1, T2, m, n, m1, m2, n1, n2, ...
                    error_max_tcp, error_max_ori, need_tcp_control, need_ori_control);
            end
        else
            % ===== Percorso polinomiale (default) =====
            alpha_k = solve_alpha_poly_path_static(kc, k, Fk, Tv, omega, ...
                t_dir, t_dir_ori, O, T1, T2, m, n, m1, m2, n1, n2, ...
                error_max_tcp, error_max_ori, need_tcp_control, need_ori_control);
        end

        % --- Propagazione alpha sulla finestra m+n (Fig. 9) ---
        idx_start = max(1, k - m + 1);
        idx_end   = min(Nblocks, k + n);

        for idx = idx_start:idx_end
            alpha(idx) = min(alpha(idx), alpha_k);
        end
    end

    %% ===== STEP 4: Applicazione override e calcolo valori finali =====
    F_final = Fk .* alpha;
    Tv_final = Tv ./ alpha;
    omega_final = omega .* alpha;

    %% ===== STEP 5: Ricalcolo errori post-override per verifica =====
    epsilon_TCP = zeros(Ncorners, 1);
    epsilon_ORI = zeros(Ncorners, 1);

    n_violations_tcp = 0;
    n_violations_ori = 0;

    for kc = 1:Ncorners
        k = kc;

        [m, n, m1, m2, n1, n2] = compute_window_params(k, Tv_final, T1, T2, Nblocks);

        if m == 0 && n == 0
            epsilon_TCP(kc) = 0;
            epsilon_ORI(kc) = 0;
            continue;
        end

        [eps_tcp, eps_ori, ~, ~, ~, ~] = compute_window_errors(...
            k, F_final, Tv_final, omega_final, t_dir, t_dir_ori, O, ...
            T1, T2, m, n, m1, m2, n1, n2);

        epsilon_TCP(kc) = eps_tcp;
        epsilon_ORI(kc) = eps_ori;

        if eps_tcp > error_max_tcp * 1.01
            warning('VERIFICA: Corner %d - errore TCP %.6f > tolleranza %.6f', ...
                kc, eps_tcp, error_max_tcp);
            n_violations_tcp = n_violations_tcp + 1;
        end
        if eps_ori > error_max_ori * 1.01
            warning('VERIFICA: Corner %d - errore ORI %.6f rad > tolleranza %.6f rad', ...
                kc, eps_ori, error_max_ori);
            n_violations_ori = n_violations_ori + 1;
        end
    end

    %% ===== STEP 6: Integrazione finale con filtro FIR =====

    points_final = apply_fir_filter(P, O, F_final, Tv_final, omega_final, ...
        t_dir, r_dir, T1, T2, Ts);
    
end


function alpha_k = solve_alpha_poly_path_static(kc, k, Fk, Tv, omega, ...
    t_dir, t_dir_ori, O, T1, T2, m, n, m1, m2, n1, n2, ...
    error_max_tcp, error_max_ori, need_tcp_control, need_ori_control)
% SOLVE_ALPHA_POLY_PATH_STATIC Percorso risolutivo polinomiale (versione statica).
%   Usa i valori originali Fk, Tv, omega (non modulati da alpha precedenti).

    alpha_tcp = 1.0;
    if need_tcp_control
        coeffs_tcp = build_poly_coeffs_tcp(k, Fk, Tv, t_dir, T1, T2, ...
            m, n, m1, m2, n1, n2, error_max_tcp);

        err_func_tcp = @(a) compute_error_with_alpha_static(a, k, m, n, ...
            Fk, Tv, omega, t_dir, t_dir_ori, O, T1, T2, 'tcp');

        [alpha_tcp, ~] = solve_alpha_poly(coeffs_tcp, kc, err_func_tcp, error_max_tcp);

        if isnan(alpha_tcp)
            warning('Corner %d: impossibile trovare alpha TCP!', kc);
            alpha_tcp = 0.01;
        end
    end

    alpha_ori = 1.0;
    if need_ori_control
        coeffs_ori = build_poly_coeffs_ori(k, omega, Tv, t_dir_ori, O, T1, T2, ...
            m, n, m1, m2, n1, n2, error_max_ori);

        err_func_ori = @(a) compute_error_with_alpha_static(a, k, m, n, ...
            Fk, Tv, omega, t_dir, t_dir_ori, O, T1, T2, 'ori');

        [alpha_ori, ~] = solve_alpha_poly(coeffs_ori, kc, err_func_ori, error_max_ori);

        if isnan(alpha_ori)
            warning('Corner %d: impossibile trovare alpha ORI!', kc);
            alpha_ori = 0.01;
        end
    end

    alpha_k = min(alpha_tcp, alpha_ori);
end


function err = compute_error_with_alpha_static(a, k, m, n, Fk, Tv, omega, ...
    t_dir, t_dir_ori, O, T1, T2, mode)
% COMPUTE_ERROR_WITH_ALPHA_STATIC Calcola l'errore applicando alpha
%   uniformemente solo sulla finestra, partendo dai valori originali.

    Nblocks = length(Fk);
    alpha_vec = ones(Nblocks, 1);
    idx_start = max(1, k - m + 1);
    idx_end = min(Nblocks, k + n);
    alpha_vec(idx_start:idx_end) = a;

    Fk_a = Fk .* alpha_vec;
    Tv_a = Tv ./ alpha_vec;
    omega_a = omega .* alpha_vec;

    [m1, m2, n1, n2] = compute_m1m2n1n2_static(k, m, n, Tv_a, T1, T2);

    [eps_tcp, eps_ori, ~, ~, ~, ~] = compute_window_errors(...
        k, Fk_a, Tv_a, omega_a, t_dir, t_dir_ori, O, ...
        T1, T2, m, n, m1, m2, n1, n2);

    if strcmp(mode, 'tcp')
        err = eps_tcp;
    else
        err = eps_ori;
    end
end


function [m1, m2, n1, n2] = compute_m1m2n1n2_static(k, m, n, Tv, T1, T2)
% Calcola m1/m2/n1/n2 dato m e n gia' determinati
    thresh = (T1 - T2) / 2;

    m1 = 0;
    cumsum_check = 0;
    for i = 1:m
        idx = k - i + 1;
        cumsum_check = cumsum_check + Tv(idx);
        if cumsum_check <= thresh
            m1 = m1 + 1;
        else
            break;
        end
    end
    m2 = m - m1;

    n1 = 0;
    cumsum_check = 0;
    for j = 1:n
        idx = k + j;
        cumsum_check = cumsum_check + Tv(idx);
        if cumsum_check <= thresh
            n1 = n1 + 1;
        else
            break;
        end
    end
    n2 = n - n1;
end
