function coeffs = build_poly_coeffs_ori(k, omega, Tv, t_dir_ori, O, T1, T2, ...
    m, n, m1, m2, n1, n2, eps_ori_tol)
% BUILD_POLY_COEFFS_ORI Costruisce i coefficienti del polinomio di 4° grado
%   per il calcolo del fattore di override alpha che confina l'errore angolare ORI.
%
%   Il polinomio è: a*α^4 + b*α^3 + c*α^2 + d*α + e = 0
%   I coefficienti sono derivati dalle Eq. 36-38 dell'articolo.
%
%   Input:
%     k           - indice del corner
%     omega       - vettore velocità angolari (Nblocks x 1) [rad/s]
%     Tv          - vettore durate impulsi (Nblocks x 1) [s]
%     t_dir_ori   - matrice direzioni angolari (Eq. 31) (Nblocks x 3)
%     O           - matrice orientation vectors (M x 3)
%     T1, T2      - costanti di tempo filtro FIR [s]
%     m, n        - numero impulsi precedenti/successivi nella finestra
%     m1, m2      - suddivisione precedenti: trapezoidali/triangolari
%     n1, n2      - suddivisione successivi: trapezoidali/triangolari
%     eps_ori_tol - tolleranza errore angolare [rad]
%
%   Output:
%     coeffs  - [a, b, c, d, e] coefficienti del polinomio
%
%   Riferimento: Eq. 36-38

    Ok = O(k, :); % orientation vector al corner k

    %% ===== Costruzione vettori D0, D1, D2 (Eq. 38) =====
    D0 = zeros(1, 3);
    D1 = zeros(1, 3);
    D2 = Ok; % D2 inizia con O_k

    %% --- Contributi degli impulsi successivi (added) ---

    % n1 impulsi trapezoidali
    for j = 1:n1
        blk = k + j;
        wj  = omega(blk);
        Tvj = Tv(blk);
        rj  = t_dir_ori(blk, :);

        if j == 1
            sum_Tv_between = 0;
        else
            sum_Tv_between = sum(Tv(k+1:blk-1));
        end

        % D0: ω*Tv/2 (Eq. 38, prima sommatoria)
        D0 = D0 + (wj * Tvj / 2) * rj;

        % D1: -ω*Tv/(2*T1) * (Tv + 2*sum_Tv_between)
        D1 = D1 - (wj * Tvj / (2 * T1)) * (Tvj + 2 * sum_Tv_between) * rj;
    end

    % n2 impulsi triangolari
    for jj = 1:n2
        j = n1 + jj;
        blk = k + j;
        wj  = omega(blk);
        Tvj = Tv(blk);
        rj  = t_dir_ori(blk, :);

        if j == 1
            sum_Tv_between = 0;
        else
            sum_Tv_between = sum(Tv(k+1:blk-1));
        end

        % D0: ω*Tv / (2*T1*(T2+Tv)) * ((T1+T2)/2)^2
        D0 = D0 + (wj * Tvj / (2 * T1 * (T2 + Tvj))) * ((T1 + T2)/2)^2 * rj;

        % D1: -ω*Tv*(T1+T2) / (2*T1*(T2+Tv)) * sum_Tv_between
        D1 = D1 - (wj * Tvj * (T1 + T2)) / (2 * T1 * (T2 + Tvj)) * sum_Tv_between * rj;

        % D2: ω*Tv / (2*T1*(T2+Tv)) * sum_Tv_between^2
        D2 = D2 + (wj * Tvj / (2 * T1 * (T2 + Tvj))) * sum_Tv_between^2 * rj;
    end

    %% --- Contributi degli impulsi precedenti (remaining) ---

    % m1 impulsi trapezoidali
    for i = 1:m1
        blk = k - i + 1;
        wi  = omega(blk);
        Tvi = Tv(blk);
        ri  = t_dir_ori(blk, :);

        if i == 1
            sum_Tv_between = 0;
        else
            sum_Tv_between = sum(Tv(blk+1:k));
        end

        % D0: -ω*Tv/2 (segno negativo per remaining)
        D0 = D0 - (wi * Tvi / 2) * ri;

        % D1: +ω*Tv/(2*T1) * (Tv + 2*sum_Tv_between)
        D1 = D1 + (wi * Tvi / (2 * T1)) * (Tvi + 2 * sum_Tv_between) * ri;
    end

    % m2 impulsi triangolari
    for ii = 1:m2
        i = m1 + ii;
        blk = k - i + 1;
        wi  = omega(blk);
        Tvi = Tv(blk);
        ri  = t_dir_ori(blk, :);

        if i == 1
            sum_Tv_between = 0;
        else
            sum_Tv_between = sum(Tv(blk+1:k));
        end

        % D0: -ω*Tv / (2*T1*(T2+Tv)) * ((T1+T2)/2)^2
        D0 = D0 - (wi * Tvi / (2 * T1 * (T2 + Tvi))) * ((T1 + T2)/2)^2 * ri;

        % D1: +ω*Tv*(T1+T2) / (2*T1*(T2+Tv)) * sum_Tv_between
        D1 = D1 + (wi * Tvi * (T1 + T2)) / (2 * T1 * (T2 + Tvi)) * sum_Tv_between * ri;

        % D2: -ω*Tv / (2*T1*(T2+Tv)) * sum_Tv_between^2
        D2 = D2 - (wi * Tvi / (2 * T1 * (T2 + Tvi))) * sum_Tv_between^2 * ri;
    end

    %% ===== Calcolo O_c (Eq. 30, 31) =====
    thresh = (T1 - T2) / 2;
    th_rem = zeros(m, 1);
    th_add = zeros(n, 1);

    for i = 1:m
        blk = k - i + 1;
        if i == 1
            sum_Tv_between = 0;
        else
            sum_Tv_between = sum(Tv(blk+1:k));
        end
        sum_Tv_incl = sum_Tv_between + Tv(blk);
        if sum_Tv_incl <= thresh
            th_rem(i) = (omega(blk) * Tv(blk)) / (2 * T1) * ...
                        (T1 - Tv(blk) - 2 * sum_Tv_between);
        else
            th_rem(i) = (omega(blk) * Tv(blk)) / (2 * T1 * (T2 + Tv(blk))) * ...
                        ((T1 + T2)/2 - sum_Tv_between)^2;
        end
    end

    for j = 1:n
        blk = k + j;
        if j == 1
            sum_Tv_between = 0;
        else
            sum_Tv_between = sum(Tv(k+1:blk-1));
        end
        sum_Tv_incl = sum_Tv_between + Tv(blk);
        if sum_Tv_incl <= thresh
            th_add(j) = (omega(blk) * Tv(blk)) / (2 * T1) * ...
                        (Tv(blk) + 2 * sum_Tv_between);
        else
            th_add(j) = (omega(blk) * Tv(blk)) / (2 * T1 * (T2 + Tv(blk))) * ...
                        ((T1 + T2)/2 - sum_Tv_between)^2;
        end
    end

    Oc = Ok;
    for j = 1:n
        blk = k + j;
        Oc = Oc + th_add(j) * t_dir_ori(blk, :);
    end
    for i = 1:m
        blk = k - i + 1;
        Oc = Oc - th_rem(i) * t_dir_ori(blk, :);
    end

    %% ===== Costruzione coefficienti polinomio (Eq. 36-37) =====
    % a*α^4 + b*α^3 + c*α^2 + d*α + e = 0
    %
    % Eq. 37:
    %   a = (O_c · D2)^2 - ||D2||^2 * cos^2(eps_tol)
    %   b = 2*(O_c·D2)*(O_c·D1) - 2*(D2·D1)*cos^2(eps_tol)
    %   c = (O_c·D1)^2 + 2*(O_c·D2)*(O_c·D0) - ||D1||^2*cos^2 - 2*(D2·D0)*cos^2
    %   d = 2*(O_c·D1)*(O_c·D0) - 2*(D1·D0)*cos^2(eps_tol)
    %   e = (O_c·D0)^2 - ||D0||^2 * cos^2(eps_tol)

    cos2_eps = cos(eps_ori_tol)^2;

    Oc_D0 = dot(Oc, D0);
    Oc_D1 = dot(Oc, D1);
    Oc_D2 = dot(Oc, D2);

    D0_D0 = dot(D0, D0);
    D1_D1 = dot(D1, D1);
    D2_D2 = dot(D2, D2);
    D0_D1 = dot(D0, D1);
    D0_D2 = dot(D0, D2);
    D1_D2 = dot(D1, D2);

    a_coeff = Oc_D2^2 - D2_D2 * cos2_eps;
    b_coeff = 2 * Oc_D2 * Oc_D1 - 2 * D1_D2 * cos2_eps;
    c_coeff = Oc_D1^2 + 2 * Oc_D2 * Oc_D0 - D1_D1 * cos2_eps - 2 * D0_D2 * cos2_eps;
    d_coeff = 2 * Oc_D1 * Oc_D0 - 2 * D0_D1 * cos2_eps;
    e_coeff = Oc_D0^2 - D0_D0 * cos2_eps;

    coeffs = [a_coeff, b_coeff, c_coeff, d_coeff, e_coeff];
end
