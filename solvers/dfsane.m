function result = dfsane(problem, x0, options)
%DFSANE Derivative-free spectral residual method of La Cruz, Martinez and Raydan.
%
%   RESULT = DFSANE(PROBLEM, X0, OPTIONS) implements Algorithm DF-SANE of
%   W. La Cruz, J. M. Martinez and M. Raydan, Math. Comp. 75 (2006)
%   1429-1448, with the implementation choices of their Section 4:
%     f(x) = ||F(x)||^nexp with nexp = 2,
%     d = -sigma_k F(x_k),
%     fbar_k = max{ f(x_k), ..., f(x_max{0,k-M+1}) },
%     accept x_k + alpha_+ d if  f(x_k + alpha_+ d) <= fbar_k + eta_k - gamma alpha_+^2 f(x_k),
%     else   x_k - alpha_- d if  f(x_k - alpha_- d) <= fbar_k + eta_k - gamma alpha_-^2 f(x_k),
%     else reduce both steps by the safeguarded parabolic rule
%       alpha_t = alpha^2 f(x_k) / ( f(x_k + alpha d) + (2 alpha - 1) f(x_k) ),
%       alpha_new = min(max(alpha_t, tauMin*alpha), tauMax*alpha)
%     (alpha_- uses f(x_k - alpha_- d)), starting from alpha_+ = alpha_- = 1.
%   Spectral coefficient: sigma_0 = 1 and, for k >= 1,
%     sigma_k = <s,s>/<s,y>,  s = x_k - x_{k-1},  y = F(x_k) - F(x_{k-1});
%   if |sigma_k| is not in [sigmaMin, sigmaMax] (or is undefined), it is
%   replaced by 1 if ||F(x_k)|| > 1, by 1/||F(x_k)|| if
%   1e-5 <= ||F(x_k)|| <= 1, and by 1e5 if ||F(x_k)|| < 1e-5.
%
%   Options (defaults = the values printed in Section 4 of the paper):
%     sigmaMin = 1e-10, sigmaMax = 1e10, sigma0 = 1, tauMin = 0.1,
%     tauMax = 0.5, gamma = 1e-4, M = 10,
%     etaFcn = @(k, normF0) normF0 ./ (1 + k).^2   (eta_k = ||F(x_0)||/(1+k)^2,
%              as printed, although f is the SQUARED norm),
%   plus the protocol options of BM_COMMON_DEFAULTS. The stopping rule of the
%   benchmark replaces the rule (49) of the paper, so that every solver is
%   stopped identically. A trial point at which F is undefined or not
%   finite is rejected (its merit value is taken as Inf).

if nargin < 3, options = struct(); end
solverName = 'dfsane';
defaults = bm_common_defaults();
defaults.sigmaMin = 1e-10;
defaults.sigmaMax = 1e10;
defaults.sigma0 = 1;
defaults.tauMin = 0.1;
defaults.tauMax = 0.5;
defaults.gamma = 1e-4;
defaults.M = 10;
defaults.etaFcn = @(k, normF0) normF0 ./ (1 + k).^2;
options = bm_merge_options(options, defaults, solverName);
[x, oracle] = bm_validate_common(problem, x0, options, solverName);

bm_require_scalar(options.sigmaMin, 'sigmaMin', solverName, 0, Inf);
bm_require_scalar(options.sigmaMax, 'sigmaMax', solverName, 0, Inf);
if ~(options.sigmaMin < options.sigmaMax)
    error('bm:invalidOptions', '%s: require sigmaMin < sigmaMax.', solverName);
end
bm_require_scalar(options.sigma0, 'sigma0', solverName, 0, Inf);
bm_require_scalar(options.tauMin, 'tauMin', solverName, 0, 1);
bm_require_scalar(options.tauMax, 'tauMax', solverName, 0, 1);
if ~(options.tauMin < options.tauMax)
    error('bm:invalidOptions', '%s: require tauMin < tauMax.', solverName);
end
bm_require_scalar(options.gamma, 'gamma', solverName, 0, 1);
if ~(isnumeric(options.M) && isscalar(options.M) && options.M >= 1 && ...
        options.M == floor(options.M))
    error('bm:invalidOptions', '%s: M must be a positive integer.', solverName);
end
if ~isa(options.etaFcn, 'function_handle')
    error('bm:invalidOptions', '%s: etaFcn must be a function handle.', solverName);
end

history = bm_history('init', options.maxIterations, options.recordHistory);
k = 0;
status = ''; %#ok<NASGU> defensive default; every exit path sets it
message = '';
F = [];

try
    [F, valid] = oracle.evaluate(x);
    if ~valid
        result = bm_make_result(solverName, x, [], 'invalid_initial_point', ...
            'F(x0) is not a finite real vector.', 0, oracle, 0, history, options);
        return;
    end
    history = bm_history('record', history, 0, norm(F), NaN, false);
    normF0 = norm(F);
    fk = F' * F;                                  % f = ||F||^2 (nexp = 2)
    recent = fk;                                  % last M merit values
    sigmaK = options.sigma0;

    while true
        if norm(F) <= options.tolerance
            status = 'success';
            break;
        end
        if k >= options.maxIterations
            status = 'max_iterations';
            message = 'iteration limit reached.';
            break;
        end
        etaK = options.etaFcn(k, normF0);
        if ~(isscalar(etaK) && isreal(etaK) && isfinite(etaK) && etaK > 0)
            error('bm:invalidOptions', '%s: etaFcn(%d) must be finite and positive.', ...
                solverName, k);
        end

        if k > 0
            sigmaK = (s' * s) / (s' * y);
            if ~(isfinite(sigmaK) && abs(sigmaK) >= options.sigmaMin && ...
                    abs(sigmaK) <= options.sigmaMax)
                normF = norm(F);
                if normF > 1
                    sigmaK = 1;
                elseif normF >= 1e-5
                    sigmaK = 1 / normF;
                else
                    sigmaK = 1e5;
                end
            end
        end
        d = -sigmaK * F;
        if any(~isfinite(d))
            status = 'numerical_error';
            message = 'search direction contains NaN or Inf.';
            break;
        end

        fbar = max(recent);
        alphaPlus = 1;
        alphaMinus = 1;
        accepted = false;
        while ~accepted
            [Fp, validP] = oracle.evaluate(x + alphaPlus * d);
            fPlus = merit(Fp, validP);
            if fPlus <= fbar + etaK - options.gamma * alphaPlus^2 * fk
                accepted = true;
                xNew = x + alphaPlus * d; Fnew = Fp; fNew = fPlus; alpha = alphaPlus;
                break;
            end
            [Fm, validM] = oracle.evaluate(x - alphaMinus * d);
            fMinus = merit(Fm, validM);
            if fMinus <= fbar + etaK - options.gamma * alphaMinus^2 * fk
                accepted = true;
                xNew = x - alphaMinus * d; Fnew = Fm; fNew = fMinus; alpha = alphaMinus;
                break;
            end
            alphaPlus = parabolic(alphaPlus, fk, fPlus, options);
            alphaMinus = parabolic(alphaMinus, fk, fMinus, options);
            if alphaPlus == 0 && alphaMinus == 0
                break;
            end
        end
        if ~accepted
            status = 'line_search_failure';
            message = 'step lengths underflowed to zero.';
            break;
        end

        s = xNew - x;
        y = Fnew - F;
        x = xNew; F = Fnew; fk = fNew;
        recent = [recent(max(1, end - options.M + 2):end), fk];
        k = k + 1;
        history = bm_history('record', history, k, norm(F), alpha, false);
    end
catch err
    if strcmp(err.identifier, 'bm:budgetExhausted')
        status = 'max_function_evaluations';
        message = err.message;
    else
        rethrow(err);
    end
end

result = bm_make_result(solverName, x, F, status, message, k, oracle, 0, ...
    history, options);
end

function f = merit(Ft, valid)
if valid
    f = Ft' * Ft;
else
    f = Inf;
end
end

function alphaNew = parabolic(alpha, fk, fTrial, options)
% Safeguarded parabolic reduction of Section 4 of the paper. When the test
% failed, the denominator exceeds fk*alpha*(2 - gamma*alpha) > 0; a rejected
% (invalid) trial has fTrial = Inf, so alpha_t = 0 and the lower safeguard
% tauMin*alpha applies.
alphaT = alpha^2 * fk / (fTrial + (2 * alpha - 1) * fk);
alphaNew = min(max(alphaT, options.tauMin * alpha), options.tauMax * alpha);
end
