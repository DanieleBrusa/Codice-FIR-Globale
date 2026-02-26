function coeffs = build_poly_coeffs_tcp(k, Fk, Tv, t_dir, T1, T2, ...
    m, n, m1, m2, n1, n2, eps_tol)
% BUILD_POLY_COEFFS_TCP Costruisce i coefficienti del polinomio di 4° grado
%   per il calcolo del fattore di override alpha che confina l'errore TCP.
%
%   Il polinomio è: a*α^4 + b*α^3 + c*α^2 + d*α + e = 0
%   I coefficienti sono derivati dall'Eq. 27 dell'articolo.
%
%   Input:
%     k       - indice del corner
%     Fk      - vettore feedrate (Nblocks x 1) [mm/s]
%     Tv      - vettore durate impulsi (Nblocks x 1) [s]
%     t_dir   - matrice feed directions TCP (Nblocks x 3)
%     T1, T2  - costanti di tempo filtro FIR [s]
%     m, n    - numero impulsi precedenti/successivi nella finestra
%     m1, m2  - suddivisione precedenti: trapezoidali/triangolari
%     n1, n2  - suddivisione successivi: trapezoidali/triangolari
%     eps_tol - tolleranza errore TCP [mm]
%
%   Output:
%     coeffs  - [a, b, c, d, e] coefficienti del polinomio
%
%   Riferimento: Eq. 25-27

    %% ===== Costruzione vettori alpha_vec, beta_vec, gamma_vec (Eq. 27) =====
    % Questi vettori 3D catturano i contributi geometrici degli impulsi

    alpha_vec = zeros(1, 3);
    beta_vec  = zeros(1, 3);
    gamma_vec = zeros(1, 3);

    %% --- Contributi degli impulsi successivi (added) ---

    % n1 impulsi trapezoidali (j = 1...n1)
    for j = 1:n1
        blk = k + j;
        Fj  = Fk(blk);
        Tvj = Tv(blk);
        tj  = t_dir(blk, :);

        % Somma Tv tra k+1 e blk-1
        if j == 1
            sum_Tv_between = 0;
        else
            sum_Tv_between = sum(Tv(k+1:blk-1));
        end

        % Eq. 27 - contributo alpha_vec (termine indipendente da 1/alpha)
        % Per trapezoidale: F*Tv/2 (coefficiente di alpha nella remaining dist sovrascritta)
        alpha_vec = alpha_vec + (Fj * Tvj / 2) * tj;

        % Eq. 27 - contributo beta_vec (termine con 1/alpha)
        % Per trapezoidale: -F*Tv/(2*T1) * (Tv + 2*sum_Tv_between)
        beta_vec = beta_vec - (Fj * Tvj / (2 * T1)) * (Tvj + 2 * sum_Tv_between) * tj;
    end

    % n2 impulsi triangolari (j = n1+1 ... n1+n2)
    for jj = 1:n2
        j = n1 + jj;
        blk = k + j;
        Fj  = Fk(blk);
        Tvj = Tv(blk);
        tj  = t_dir(blk, :);

        % Somma Tv tra k+1 e blk-1
        if j == 1
            sum_Tv_between = 0;
        else
            sum_Tv_between = sum(Tv(k+1:blk-1));
        end

        % Eq. 27 - contributi per triangolare
        % alpha_vec: F*Tv / (2*T1*(T2+Tv)) * ((T1+T2)/2)^2
        alpha_vec = alpha_vec + (Fj * Tvj / (2 * T1 * (T2 + Tvj))) * ...
                    ((T1 + T2)/2)^2 * tj;

        % beta_vec: -F*Tv*(T1+T2) / (2*T1*(T2+Tv)) * sum_Tv_between
        beta_vec = beta_vec - (Fj * Tvj * (T1 + T2)) / (2 * T1 * (T2 + Tvj)) * ...
                   sum_Tv_between * tj;

        % gamma_vec: F*Tv / (2*T1*(T2+Tv)) * sum_Tv_between^2
        gamma_vec = gamma_vec + (Fj * Tvj / (2 * T1 * (T2 + Tvj))) * ...
                    sum_Tv_between^2 * tj;
    end

    %% --- Contributi degli impulsi precedenti (remaining) ---

    % m1 impulsi trapezoidali (i = 1...m1)
    for i = 1:m1
        blk = k - i + 1;
        Fi  = Fk(blk);
        Tvi = Tv(blk);
        ti  = t_dir(blk, :);

        % Somma Tv tra blk+1 e k
        if i == 1
            sum_Tv_between = 0;
        else
            sum_Tv_between = sum(Tv(blk+1:k));
        end

        % Contributi con segno negativo (remaining si sottrae)
        alpha_vec = alpha_vec - (Fi * Tvi / 2) * ti;

        beta_vec = beta_vec + (Fi * Tvi / (2 * T1)) * (Tvi + 2 * sum_Tv_between) * ti;
    end

    % m2 impulsi triangolari (i = m1+1 ... m1+m2)
    for ii = 1:m2
        i = m1 + ii;
        blk = k - i + 1;
        Fi  = Fk(blk);
        Tvi = Tv(blk);
        ti  = t_dir(blk, :);

        % Somma Tv tra blk+1 e k
        if i == 1
            sum_Tv_between = 0;
        else
            sum_Tv_between = sum(Tv(blk+1:k));
        end

        % Contributi triangolari con segno negativo
        alpha_vec = alpha_vec - (Fi * Tvi / (2 * T1 * (T2 + Tvi))) * ...
                    ((T1 + T2)/2)^2 * ti;

        beta_vec = beta_vec + (Fi * Tvi * (T1 + T2)) / (2 * T1 * (T2 + Tvi)) * ...
                   sum_Tv_between * ti;

        gamma_vec = gamma_vec - (Fi * Tvi / (2 * T1 * (T2 + Tvi))) * ...
                    sum_Tv_between^2 * ti;
    end

    %% ===== Costruzione coefficienti polinomio (Eq. 26-27) =====
    % a*α^4 + b*α^3 + c*α^2 + d*α + e = 0
    % dove:
    %   a = ||alpha_vec||^2 - eps_tol^2
    %   b = 2 * (alpha_vec · beta_vec)
    %   c = ||beta_vec||^2 + 2 * (alpha_vec · gamma_vec)
    %   d = 2 * (beta_vec · gamma_vec)
    %   e = ||gamma_vec||^2

    a_coeff = dot(alpha_vec, alpha_vec) - eps_tol^2;
    b_coeff = 2 * dot(alpha_vec, beta_vec);
    c_coeff = dot(beta_vec, beta_vec) + 2 * dot(alpha_vec, gamma_vec);
    d_coeff = 2 * dot(beta_vec, gamma_vec);
    e_coeff = dot(gamma_vec, gamma_vec);

    coeffs = [a_coeff, b_coeff, c_coeff, d_coeff, e_coeff];
end
