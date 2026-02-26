function [eps_tcp, eps_ori, l_rem, l_add, th_rem, th_add] = compute_window_errors(...
    k, Fk, Tv, omega, t_dir, t_dir_ori, O, T1, T2, m, n, m1, m2, n1, n2)
% COMPUTE_WINDOW_ERRORS Calcola gli errori di blending TCP e ORI al corner k.
%
%   Calcola le remaining/added distances per TCP (Eq.18,20) e ORI (Eq.28,29),
%   poi gli errori globali ε_TCP (Eq.21) e ε_ORI (Eq.35).
%
%   Input:
%     k       - indice del corner
%     Fk      - vettore feedrate (Nblocks x 1) [mm/s]
%     Tv      - vettore durate impulsi (Nblocks x 1) [s]
%     omega   - vettore velocità angolari (Nblocks x 1) [rad/s]
%     t_dir   - matrice feed directions TCP (Nblocks x 3)
%     t_dir_ori - matrice direzioni angolari (Eq. 31) (Nblocks x 3)
%     O       - matrice orientation vectors (M x 3), M = Nblocks+1
%     T1, T2  - costanti di tempo filtro FIR [s]
%     m, n    - numero impulsi precedenti/successivi nella finestra
%     m1, m2  - suddivisione precedenti: trapezoidali/triangolari
%     n1, n2  - suddivisione successivi: trapezoidali/triangolari
%
%   Output:
%     eps_tcp  - errore di blending TCP [mm]
%     eps_ori  - errore di blending ORI [rad]
%     l_rem    - vettore remaining distances TCP (m x 1)
%     l_add    - vettore added distances TCP (n x 1)
%     th_rem   - vettore remaining angular distances (m x 1)
%     th_add   - vettore added angular distances (n x 1)
%
%   Riferimento: Eq. 18, 20, 21, 28, 29, 30, 35

    thresh = (T1 - T2) / 2;

    %% ===== REMAINING DISTANCES (impulsi precedenti i=1...m) =====
    % i=1 corrisponde al blocco k, i=2 al blocco k-1, ecc.
    % Eq. 18: Σ_{k1=k-i+2}^{k} Tv  è la somma dei Tv tra il blocco corrente e il corner
    l_rem  = zeros(m, 1);
    th_rem = zeros(m, 1);

    for i = 1:m
        blk = k - i + 1; % indice del blocco

        % Somma cumulativa dei Tv tra blk+1 e k (Σ_{k1=k-i+2}^{k})
        if i == 1
            sum_Tv_between = 0;
        else
            sum_Tv_between = sum(Tv(blk+1:k));
        end

        % Somma cumulativa incluso il blocco corrente (Σ_{k1=k-i+1}^{k})
        sum_Tv_incl = sum_Tv_between + Tv(blk);

        % Eq. 18 - TCP remaining distance
        if sum_Tv_incl <= thresh
            % Forma trapezoidale
            l_rem(i) = (Fk(blk) * Tv(blk)) / (2 * T1) * ...
                       (T1 - Tv(blk) - 2 * sum_Tv_between);
        else
            % Forma triangolare
            l_rem(i) = (Fk(blk) * Tv(blk)) / (2 * T1 * (T2 + Tv(blk))) * ...
                       ((T1 + T2)/2 - sum_Tv_between)^2;
        end

        % Eq. 28 - ORI remaining angular distance
        if sum_Tv_incl <= thresh
            th_rem(i) = (omega(blk) * Tv(blk)) / (2 * T1) * ...
                        (T1 - Tv(blk) - 2 * sum_Tv_between);
        else
            th_rem(i) = (omega(blk) * Tv(blk)) / (2 * T1 * (T2 + Tv(blk))) * ...
                        ((T1 + T2)/2 - sum_Tv_between)^2;
        end

    end

    %% ===== ADDED DISTANCES (impulsi successivi j=1...n) =====
    % j=1 corrisponde al blocco k+1, j=2 al blocco k+2, ecc.
    % Eq. 20: Σ_{k2=k+1}^{k+j-1} Tv  è la somma dei Tv tra corner e il blocco corrente
    l_add  = zeros(n, 1);
    th_add = zeros(n, 1);

    for j = 1:n
        blk = k + j; % indice del blocco

        % Somma cumulativa dei Tv tra k+1 e blk-1 (Σ_{k2=k+1}^{k+j-1})
        if j == 1
            sum_Tv_between = 0;
        else
            sum_Tv_between = sum(Tv(k+1:blk-1));
        end

        % Somma cumulativa incluso il blocco corrente (Σ_{k2=k+1}^{k+j})
        sum_Tv_incl = sum_Tv_between + Tv(blk);

        % Eq. 20 - TCP added distance
        if sum_Tv_incl <= thresh
            % Forma trapezoidale
            l_add(j) = (Fk(blk) * Tv(blk)) / (2 * T1) * ...
                       (Tv(blk) + 2 * sum_Tv_between);
        else
            % Forma triangolare
            l_add(j) = (Fk(blk) * Tv(blk)) / (2 * T1 * (T2 + Tv(blk))) * ...
                       ((T1 + T2)/2 - sum_Tv_between)^2;
        end

        % Eq. 29 - ORI added angular distance
        if sum_Tv_incl <= thresh
            th_add(j) = (omega(blk) * Tv(blk)) / (2 * T1) * ...
                        (Tv(blk) + 2 * sum_Tv_between);
        else
            th_add(j) = (omega(blk) * Tv(blk)) / (2 * T1 * (T2 + Tv(blk))) * ...
                        ((T1 + T2)/2 - sum_Tv_between)^2;
        end

    end

    %% ===== ERRORE TCP (Eq. 21) =====
    % ε_k = || Σ l_{k+j} * t_{k+j}  -  Σ l_{k-i+1} * t_{k-i+1} ||
    vec_add = zeros(1, 3);
    for j = 1:n
        blk = k + j;
        vec_add = vec_add + l_add(j) * t_dir(blk, :);
    end

    vec_rem = zeros(1, 3);
    for i = 1:m
        blk = k - i + 1;
        vec_rem = vec_rem + l_rem(i) * t_dir(blk, :);
    end

    eps_tcp = norm(vec_add - vec_rem);

    %% ===== ERRORE ORI (Eq. 35) =====
    % O_c = O_k + Σ θ_{k+j} * t_{k+j}  -  Σ θ_{k-i+1} * t_{k-i+1}   (Eq. 30, 31)
    % ε_θk = arccos( (O_k · O_c) / ||O_c|| )                          (Eq. 35)

    Ok = O(k, :); % orientation vector al corner k

    Oc = Ok;
    for j = 1:n
        blk = k + j;
        Oc = Oc + th_add(j) * t_dir_ori(blk, :);
    end
    for i = 1:m
        blk = k - i + 1;
        Oc = Oc - th_rem(i) * t_dir_ori(blk, :);
    end

    norm_Oc = norm(Oc);
    if norm_Oc > 1e-15
        cos_eps = dot(Ok, Oc) / norm_Oc;
        cos_eps = max(min(cos_eps, 1), -1); % clamp per sicurezza numerica
        eps_ori = acos(cos_eps);
    else
        eps_ori = 0;
    end
end
