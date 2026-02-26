function [alpha_out, level_used] = solve_alpha_poly(coeffs, corner_idx, err_func, eps_tol)
% SOLVE_ALPHA_POLY Risolve il polinomio di 4° grado per trovare il fattore
%   di override alpha che confina l'errore di blending sotto tolleranza.
%
%   Solver con 4 livelli di priorità:
%     Livello 1: Newton-Raphson con guess multipli
%     Livello 2: roots() - radici reali pure (|Im| < 1e-10)
%     Livello 3: roots() - radici quasi-reali (|Im| < 0.01)
%     Livello 4: Bisection fallback su epsilon(alpha)
%
%   Input:
%     coeffs     - [a, b, c, d, e] coefficienti del polinomio a*α^4+b*α^3+c*α^2+d*α+e=0
%     corner_idx - indice del corner (per messaggi di warning)
%     err_func   - function handle @(alpha) che restituisce l'errore in funzione di alpha
%     eps_tol    - tolleranza errore (per bisection fallback)
%
%   Output:
%     alpha_out  - fattore di override in (0, 1]
%     level_used - livello del solver che ha trovato la soluzione (1-4)

    a = coeffs(1);
    b = coeffs(2);
    c = coeffs(3);
    d = coeffs(4);
    e = coeffs(5);

    % Funzione polinomiale e sua derivata
    f  = @(x) a*x.^4 + b*x.^3 + c*x.^2 + d*x + e;
    fp = @(x) 4*a*x.^3 + 3*b*x.^2 + 2*c*x + d;

    alpha_out = NaN;
    level_used = 0;

    %% ===== LIVELLO 1: Newton-Raphson con guess multipli =====
    guesses = [0.1, 0.3, 0.5, 0.7, 0.9];
    nr_max_iter = 30;
    nr_tol = 1e-10;
    nr_solutions = [];

    for ig = 1:length(guesses)
        x = guesses(ig);
        converged = false;
        for iter = 1:nr_max_iter
            fx = f(x);
            fpx = fp(x);
            if abs(fpx) < 1e-15
                break; % derivata troppo piccola, skip
            end
            x_new = x - fx / fpx;
            if abs(x_new - x) < nr_tol && abs(f(x_new)) < 1e-8
                converged = true;
                x = x_new;
                break;
            end
            x = x_new;
        end
        % Accettare solo se converge a radice reale in (0, 1]
        if converged && isreal(x) && x > 1e-10 && x <= 1.0 + 1e-10
            x = min(x, 1.0); % clamp a 1
            nr_solutions = [nr_solutions, x]; %#ok<AGROW>
        end
    end

    if ~isempty(nr_solutions)
        alpha_out = min(nr_solutions);
        level_used = 1;
        return;
    end

    %% ===== LIVELLO 2: roots() - radici reali pure =====
    r = roots([a, b, c, d, e]);

    % Filtrare radici reali pure (|Im| < 1e-10) in (0, 1]
    real_mask = abs(imag(r)) < 1e-10;
    real_roots = real(r(real_mask));
    valid_mask = real_roots > 1e-10 & real_roots <= 1.0 + 1e-10;
    valid_roots = min(real_roots(valid_mask), 1.0);

    if ~isempty(valid_roots)
        alpha_out = min(valid_roots);
        level_used = 2;
        warning('Corner %d: N-R fallito, usando roots() reali.', corner_idx);
        return;
    end

    %% ===== LIVELLO 3: roots() - radici quasi-reali (|Im| < 0.01) =====
    quasi_mask = abs(imag(r)) < 0.01;
    quasi_roots = real(r(quasi_mask));
    valid_mask2 = quasi_roots > 1e-10 & quasi_roots <= 1.0 + 1e-10;
    valid_quasi = min(quasi_roots(valid_mask2), 1.0);

    if ~isempty(valid_quasi)
        alpha_out = min(valid_quasi);
        level_used = 3;
        warning('Corner %d: usando radice quasi-reale (|Im|<0.01).', corner_idx);
        return;
    end

    %% ===== LIVELLO 4: Bisection fallback =====
    warning('Corner %d: fallback bisection, nessuna radice analitica trovata.', corner_idx);
    level_used = 4;

    % Ricerca binaria: trovare alpha tale che err_func(alpha) <= eps_tol
    a_lo = 1e-6;
    a_hi = 1.0;
    bisect_max_iter = 60;
    bisect_tol = 1e-8;

    % Verificare che a_lo dia errore sotto tolleranza
    if err_func(a_lo) > eps_tol
        % Se anche alpha molto piccolo non basta, restituire il minimo possibile
        alpha_out = a_lo;
        warning('Corner %d: anche alpha=%.1e non sufficiente!', corner_idx, a_lo);
        return;
    end

    for iter = 1:bisect_max_iter
        a_mid = (a_lo + a_hi) / 2;
        err_mid = err_func(a_mid);
        if err_mid <= eps_tol
            a_lo = a_mid; % possiamo andare più veloci
        else
            a_hi = a_mid; % dobbiamo rallentare
        end
        if (a_hi - a_lo) < bisect_tol
            break;
        end
    end

    alpha_out = a_lo; % valore conservativo (errore sotto tolleranza)
end
