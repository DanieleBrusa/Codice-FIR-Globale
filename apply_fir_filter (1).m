function points_final = apply_fir_filter(P, O, Fk, Tv, omega, t_dir, r_dir, T1, T2, Ts)
% APPLY_FIR_FILTER Applica il filtro FIR passa-basso di 2° ordine al treno
%   di impulsi di velocità per generare il toolpath interpolato liscio.
%
%   Costruisce il treno di impulsi rettangolari di velocità (TCP e ORI),
%   li proietta sugli assi cartesiani/sferici, e applica l'equazione alle
%   differenze del filtro FIR (Eq. 6). Integra per ottenere posizioni.
%
%   Input:
%     P       - matrice posizioni TCP (M x 3)
%     O       - matrice orientation vectors (M x 3)
%     Fk      - vettore feedrate per blocco (Nblocks x 1) [mm/s]
%     Tv      - vettore durate impulsi (Nblocks x 1) [s]
%     omega   - vettore velocità angolari (Nblocks x 1) [rad/s]
%     t_dir   - matrice feed directions TCP (Nblocks x 3)
%     r_dir   - matrice feed directions ORI (Nblocks x 3)
%     T1, T2  - costanti di tempo filtro FIR [s]
%     Ts      - tempo di campionamento [s]
%
%   Output:
%     points_final - matrice (N_samples x 6) [x, y, z, i, j, k] interpolata
%
%   Riferimento: Eq. 1-6

    Nblocks = length(Fk);
    N1 = round(T1 / Ts);
    N2 = round(T2 / Ts);

    %% ===== Calcolo durata totale del moto =====
    % Durata totale = somma di tutti i Tv + ritardo filtro (T1 + T2)
    total_time = sum(Tv) + T1 + T2;
    N_samples = ceil(total_time / Ts) + 1;

    %% ===== Costruzione treno impulsi di velocità TCP (3 assi) =====
    % Per ogni blocco k, l'impulso rettangolare di velocità è attivo dal
    % suo istante di inizio per una durata Tv(k).
    % La velocità è proiettata sugli assi: v_xyz = F_k * t_k

    v_tcp = zeros(N_samples, 3);   % treno impulsi TCP [vx, vy, vz]
    v_ori = zeros(N_samples, 3);   % treno impulsi ORI [wi, wj, wk]

    % Calcolare gli istanti di inizio di ciascun blocco
    t_start = zeros(Nblocks, 1);
    for blk = 2:Nblocks
        t_start(blk) = t_start(blk-1) + Tv(blk-1);
    end

    for blk = 1:Nblocks
        % Campioni di inizio e fine dell'impulso
        n_start = round(t_start(blk) / Ts) + 1;  % +1 per indice MATLAB
        n_end   = round((t_start(blk) + Tv(blk)) / Ts);
        n_end   = min(n_end, N_samples);
        n_start = max(n_start, 1);

        if n_start <= n_end
            % Impulso rettangolare TCP: v = F_k * t_k
            for ax = 1:3
                v_tcp(n_start:n_end, ax) = Fk(blk) * t_dir(blk, ax);
            end

            % Impulso rettangolare ORI: w = omega_k * r_k
            for ax = 1:3
                v_ori(n_start:n_end, ax) = omega(blk) * r_dir(blk, ax);
            end
        end
    end

    %% ===== Applicazione filtro FIR (Eq. 6) =====
    % v'(n) = 2*v'(n-1) - v'(n-2) + (1/(N1*N2)) * [v(n) - v(n-N1) - v(n-N2) + v(n-N1-N2)]
    %
    % Necessario padding per indici negativi

    vf_tcp = zeros(N_samples, 3);  % velocità filtrata TCP
    vf_ori = zeros(N_samples, 3);  % velocità filtrata ORI

    for ax = 1:3
        vf_tcp(:, ax) = fir_filter_1d(v_tcp(:, ax), N1, N2);
        vf_ori(:, ax) = fir_filter_1d(v_ori(:, ax), N1, N2);
    end

    %% ===== Integrazione posizioni TCP =====
    % p(n) = p(n-1) + v'(n) * Ts
    pos_tcp = zeros(N_samples, 3);
    pos_tcp(1, :) = P(1, :); % partire dal primo punto

    for n = 2:N_samples
        pos_tcp(n, :) = pos_tcp(n-1, :) + vf_tcp(n, :) * Ts;
    end

    %% ===== Integrazione orientamento ORI =====
    % O(n) = O(n-1) + ω'(n) * Ts
    % Poi rinormalizzare sul cerchio unitario
    pos_ori = zeros(N_samples, 3);
    pos_ori(1, :) = O(1, :); % partire dal primo orientamento

    for n = 2:N_samples
        pos_ori(n, :) = pos_ori(n-1, :) + vf_ori(n, :) * Ts;
        % Rinormalizzare per mantenere sulla sfera unitaria
        nrm = norm(pos_ori(n, :));
        if nrm > 1e-15
            pos_ori(n, :) = pos_ori(n, :) / nrm;
        end
    end

    %% ===== Assemblaggio output =====
    points_final = [pos_tcp, pos_ori];
end


function vf = fir_filter_1d(v, N1, N2)
% FIR_FILTER_1D Applica il filtro FIR 2° ordine a un segnale 1D.
%
%   Implementa l'equazione alle differenze (Eq. 6):
%   v'(n) = 2*v'(n-1) - v'(n-2) + (1/(N1*N2)) * [v(n) - v(n-N1) - v(n-N2) + v(n-N1-N2)]
%
%   Input:
%     v  - segnale di input (N x 1)
%     N1 - primo parametro filtro (intero)
%     N2 - secondo parametro filtro (intero)
%
%   Output:
%     vf - segnale filtrato (N x 1)

    N = length(v);
    vf = zeros(N, 1);
    coeff = 1 / (N1 * N2);

    for n = 1:N
        % Termini ricorsivi
        if n >= 2
            vf_nm1 = vf(n-1);
        else
            vf_nm1 = 0;
        end
        if n >= 3
            vf_nm2 = vf(n-2);
        else
            vf_nm2 = 0;
        end

        % Termini del segnale di input con indici ritardati
        v_n = v(n);

        if n - N1 >= 1
            v_nN1 = v(n - N1);
        else
            v_nN1 = 0;
        end

        if n - N2 >= 1
            v_nN2 = v(n - N2);
        else
            v_nN2 = 0;
        end

        if n - (N1 + N2) >= 1
            v_nN1N2 = v(n - N1 - N2);
        else
            v_nN1N2 = 0;
        end

        % Eq. 6
        vf(n) = 2 * vf_nm1 - vf_nm2 + coeff * (v_n - v_nN1 - v_nN2 + v_nN1N2);
    end
end
