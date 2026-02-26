function alpha_out = solve_alpha_fzero(k, Fk, Tv, omega, t_dir, t_dir_ori, O, ...
    T1, T2, m, n, error_max_tcp, error_max_ori, need_tcp, need_ori)
% SOLVE_ALPHA_FZERO Calcola il fattore di override alpha tramite fzero di MATLAB.
%
%   Risolve direttamente le equazioni dell'errore di blending (Eqs. 23-24
%   per TCP, Eqs. 33-34 per ORI) senza costruire esplicitamente il polinomio
%   di 4° grado. Usa fzero per trovare lo zero di:
%     f_tcp(alpha) = ||succ - prec|| - error_max_tcp   (Eq. 25 prima riga)
%     f_ori(alpha) = arccos(Ok·Oc / ||Oc||) - error_max_ori  (Eq. 35)
%
%   Restituisce il minimo alpha reale in (0, 1) tra TCP e ORI.
%   Se fzero fallisce, restituisce NaN (il chiamante gestisce il fallback).
%
%   Input:
%     k             - indice del corner
%     Fk            - vettore feedrate correnti (Nblocks x 1) [mm/s]
%     Tv            - vettore durate impulsi correnti (Nblocks x 1) [s]
%     omega         - vettore velocità angolari correnti (Nblocks x 1) [rad/s]
%     t_dir         - matrice feed directions TCP (Nblocks x 3)
%     t_dir_ori     - matrice direzioni angolari (Eq. 31) (Nblocks x 3)
%     O             - matrice orientation vectors (M x 3), M = Nblocks+1
%     T1, T2        - costanti di tempo filtro FIR [s]
%     m, n          - numero impulsi precedenti/successivi nella finestra
%     error_max_tcp - tolleranza errore TCP [mm]
%     error_max_ori - tolleranza errore ORI [rad]
%     need_tcp      - flag: true se l'errore TCP supera la tolleranza
%     need_ori      - flag: true se l'errore ORI supera la tolleranza
%
%   Output:
%     alpha_out - fattore di override in (0, 1), oppure NaN se fzero fallisce
%
%   Riferimento: Eq. 23-25 (TCP), Eq. 30-35 (ORI)

    % Costanti condivise
    thresh = (T1 - T2) / 2;    % soglia trapezoidale/triangolare
    Ok = O(k, :);               % orientamento al corner k

    % Opzioni fzero: nessun output a schermo
    fzero_opts = optimset('Display', 'off', 'TolX', 1e-10);

    %% ===== Risoluzione alpha TCP =====
    safety = 0.9;  % fattore di sicurezza per evitare sforamenti numerici

    alpha_tcp = 1.0;
    if need_tcp
        alpha_tcp = solve_single(@f_tcp, fzero_opts);
        if ~isnan(alpha_tcp)
            alpha_tcp = safety * alpha_tcp;
        end
    end

    %% ===== Risoluzione alpha ORI =====
    alpha_ori = 1.0;
    if need_ori
        alpha_ori = solve_single(@f_ori, fzero_opts);
        if ~isnan(alpha_ori)
            alpha_ori = safety * alpha_ori;
        end
    end

    %% ===== Output: minimo alpha valido =====
    if isnan(alpha_tcp) && isnan(alpha_ori)
        alpha_out = NaN;
    elseif isnan(alpha_tcp)
        alpha_out = alpha_ori;
    elseif isnan(alpha_ori)
        alpha_out = alpha_tcp;
    else
        alpha_out = min(alpha_tcp, alpha_ori);
    end

    %% ===============================================================
    %  FUNZIONI ANNIDATE
    %  ===============================================================

    function alpha_val = solve_single(f_handle, opts)
    % Trova lo zero di f_handle in (0, 1) usando fzero.
    % Restituisce NaN se fallisce.

        % Se l'errore ad alpha=1 e' gia' sotto tolleranza, nessun override
        try
            val_1 = f_handle(1.0);
        catch
            alpha_val = NaN;
            return;
        end

        if val_1 <= 0
            alpha_val = 1.0;
            return;
        end

        % Cercare un estremo inferiore dove f < 0
        test_alphas = [0.5, 0.1, 0.01, 1e-3, 1e-4];
        a_lo = NaN;
        for ia = 1:length(test_alphas)
            try
                val_lo = f_handle(test_alphas(ia));
            catch
                continue;
            end
            if val_lo < 0
                a_lo = test_alphas(ia);
                break;
            end
        end

        if isnan(a_lo)
            % Nessun estremo inferiore trovato, fzero non applicabile
            alpha_val = NaN;
            return;
        end

        % Chiamata fzero con intervallo [a_lo, 1]
        try
            alpha_val = fzero(f_handle, [a_lo, 1.0], opts);
        catch
            alpha_val = NaN;
            return;
        end

        % Validazione: alpha deve essere in (0, 1]
        if isnan(alpha_val) || alpha_val <= 0 || alpha_val > 1
            alpha_val = NaN;
        end
    end

    %% ===============================================================
    %  f_tcp(alpha): ||succ - prec|| - error_max_tcp  (Eq. 25, prima riga)
    %  Remaining distances da Eq. 23, Added distances da Eq. 24
    %  ===============================================================
    function val = f_tcp(a)
        % --- Remaining distances TCP (Eq. 23) ---
        vec_rem = zeros(1, 3);
        for i = 1:m
            blk = k - i + 1;

            % sum_Tv_between = Σ_{k1=k-i+2}^{k} Tv
            if i == 1
                sum_between = 0;
            else
                sum_between = sum(Tv(blk+1:k));
            end
            sum_incl = sum_between + Tv(blk);

            % Eq. 23: condizione su (1/alpha)*sum_incl vs thresh
            if (1/a) * sum_incl <= thresh
                % Caso trapezoidale
                l_i = (a * Fk(blk) * Tv(blk)) / (2 * T1) * ...
                      (T1 - Tv(blk)/a - 2*sum_between/a);
            else
                % Caso triangolare
                l_i = (a * Fk(blk) * Tv(blk)) / (2 * T1 * (T2 + Tv(blk))) * ...
                      ((T1 + T2)/2 - sum_between/a)^2;
            end

            vec_rem = vec_rem + l_i * t_dir(blk, :);
        end

        % --- Added distances TCP (Eq. 24) ---
        vec_add = zeros(1, 3);
        for j = 1:n
            blk = k + j;

            % sum_Tv_between = Σ_{k2=k+1}^{k+j-1} Tv
            if j == 1
                sum_between = 0;
            else
                sum_between = sum(Tv(k+1:blk-1));
            end
            sum_incl = sum_between + Tv(blk);

            % Eq. 24: condizione su (1/alpha)*sum_incl vs thresh
            if (1/a) * sum_incl <= thresh
                % Caso trapezoidale
                l_j = (a * Fk(blk) * Tv(blk)) / (2 * T1) * ...
                      (Tv(blk)/a + 2*sum_between/a);
            else
                % Caso triangolare
                l_j = (a * Fk(blk) * Tv(blk)) / (2 * T1 * (T2 + Tv(blk))) * ...
                      ((T1 + T2)/2 - sum_between/a)^2;
            end

            vec_add = vec_add + l_j * t_dir(blk, :);
        end

        % Eq. 25, prima riga: errore = ||succ - prec||
        eps_tcp = norm(vec_add - vec_rem);
        val = eps_tcp - error_max_tcp;
    end

    %% ===============================================================
    %  f_ori(alpha): arccos(Ok·Oc / ||Oc||) - error_max_ori  (Eq. 35)
    %  Remaining angular distances da Eq. 33, Added da Eq. 34
    %  O_c da Eq. 30
    %  ===============================================================
    function val = f_ori(a)
        % --- Remaining angular distances (Eq. 33) ---
        Oc = Ok;
        for i = 1:m
            blk = k - i + 1;

            if i == 1
                sum_between = 0;
            else
                sum_between = sum(Tv(blk+1:k));
            end
            sum_incl = sum_between + Tv(blk);

            % Eq. 33: condizione su (1/alpha)*sum_incl vs thresh
            if (1/a) * sum_incl <= thresh
                % Caso trapezoidale
                th_i = (a * omega(blk) * Tv(blk)) / (2 * T1) * ...
                       (T1 - Tv(blk)/a - 2*sum_between/a);
            else
                % Caso triangolare
                th_i = (a * omega(blk) * Tv(blk)) / (2 * T1 * (T2 + Tv(blk))) * ...
                       ((T1 + T2)/2 - sum_between/a)^2;
            end

            Oc = Oc - th_i * t_dir_ori(blk, :);  % Eq. 30: segno negativo per remaining
        end

        % --- Added angular distances (Eq. 34) ---
        for j = 1:n
            blk = k + j;

            if j == 1
                sum_between = 0;
            else
                sum_between = sum(Tv(k+1:blk-1));
            end
            sum_incl = sum_between + Tv(blk);

            % Eq. 34: condizione su (1/alpha)*sum_incl vs thresh
            if (1/a) * sum_incl <= thresh
                % Caso trapezoidale
                th_j = (a * omega(blk) * Tv(blk)) / (2 * T1) * ...
                       (Tv(blk)/a + 2*sum_between/a);
            else
                % Caso triangolare
                th_j = (a * omega(blk) * Tv(blk)) / (2 * T1 * (T2 + Tv(blk))) * ...
                       ((T1 + T2)/2 - sum_between/a)^2;
            end

            Oc = Oc + th_j * t_dir_ori(blk, :);  % Eq. 30: segno positivo per added
        end

        % Eq. 35: errore angolare
        norm_Oc = norm(Oc);
        if norm_Oc > 1e-15
            cos_eps = dot(Ok, Oc) / norm_Oc;
            cos_eps = max(min(cos_eps, 1), -1);  % clamp per sicurezza numerica
            eps_ori = acos(cos_eps);
        else
            eps_ori = 0;
        end

        val = eps_ori - error_max_ori;
    end

end
