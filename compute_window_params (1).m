function [m, n, m1, m2, n1, n2] = compute_window_params(k, Tv, T1, T2, Nblocks)
% COMPUTE_WINDOW_PARAMS Calcola i parametri della finestra di blending per il corner k.
%
%   Determina quanti impulsi precedenti (m) e successivi (n) contribuiscono
%   all'errore di blending al corner k, e suddivide in:
%     m1 = impulsi precedenti con contributo trapezoidale (Σ Tv ≤ (T1-T2)/2)
%     m2 = impulsi precedenti con contributo triangolare  (Σ Tv > (T1-T2)/2)
%     n1 = impulsi successivi con contributo trapezoidale
%     n2 = impulsi successivi con contributo triangolare
%
%   Input:
%     k       - indice del corner (2 ... Nblocks)
%     Tv      - vettore (Nblocks x 1) durate impulsi di velocità
%     T1, T2  - costanti di tempo del filtro FIR (T1 > T2)
%     Nblocks - numero totale di blocchi CL (= M-1 dove M = numero punti)
%
%   Output:
%     m, n          - numero totale impulsi precedenti/successivi nella finestra
%     m1, m2, n1, n2 - suddivisione trapezoidale/triangolare
%
%   Riferimento: Sezione 3.1, condizioni su Σ T_v vs (T1-T2)/2 e (T1+T2)/2

    Td_half = (T1 + T2) / 2;       % metà ritardo totale filtro
    thresh  = (T1 - T2) / 2;       % soglia trapezoidale/triangolare

    %% ===== Impulsi precedenti (remaining) =====
    % Scorrere all'indietro da k: blocchi k, k-1, k-2, ...
    % Il blocco k è il primo che contribuisce (i=1 in Eq.18 corrisponde a blocco k)
    m = 0;
    cumsum_prev = 0;
    for idx = k:-1:1
        cumsum_prev = cumsum_prev + Tv(idx);
        if cumsum_prev > Td_half
            break;
        end
        m = m + 1;
    end

    %% ===== Impulsi successivi (added) =====
    % Scorrere in avanti da k+1: blocchi k+1, k+2, ...
    n = 0;
    cumsum_next = 0;
    for idx = (k+1):Nblocks
        cumsum_next = cumsum_next + Tv(idx);
        if cumsum_next > Td_half
            break;
        end
        n = n + 1;
    end

    %% ===== Suddivisione m1/m2 (precedenti: trapezoidale/triangolare) =====
    % m1: impulsi dove Σ_{k-i+1}^{k} Tv ≤ thresh (forma trapezoidale)
    % m2: impulsi dove Σ_{k-i+1}^{k} Tv > thresh (forma triangolare)
    m1 = 0;
    m2 = 0;
    cumsum_check = 0;
    for i = 1:m
        idx = k - i + 1; % indice del blocco
        cumsum_check = cumsum_check + Tv(idx);
        if cumsum_check <= thresh
            m1 = m1 + 1;
        else
            m2 = m + 1 - m1 - 1; % NOTA: m2 = rimanenti = m - m1
            % Ma dobbiamo includere anche quello corrente
            m2 = m - m1;
            break;
        end
    end
    % Se il loop finisce senza break, tutti sono trapezoidali
    if m1 + m2 ~= m
        m2 = m - m1;
    end

    %% ===== Suddivisione n1/n2 (successivi: trapezoidale/triangolare) =====
    n1 = 0;
    n2 = 0;
    cumsum_check = 0;
    for j = 1:n
        idx = k + j; % indice del blocco
        cumsum_check = cumsum_check + Tv(idx);
        if cumsum_check <= thresh
            n1 = n1 + 1;
        else
            n2 = n - n1;
            break;
        end
    end
    if n1 + n2 ~= n
        n2 = n - n1;
    end
end
