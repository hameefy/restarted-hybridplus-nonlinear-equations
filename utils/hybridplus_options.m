function options = hybridplus_options(P, withClipping)
%HYBRIDPLUS_OPTIONS Solver options of the hybridplus methods from a parameter set.
%
%   OPTIONS = HYBRIDPLUS_OPTIONS(P, WITHCLIPPING) converts a parameter
%   structure P (fields initialStep, t, sigma, rho, eta, stepMin, stepMax
%   and, if WITHCLIPPING is true, ell and u; see HYBRIDPLUS_PARAMETERS)
%   into the option structure of RESTARTED_HYBRIDPLUS (WITHCLIPPING =
%   false) or DS_RESTARTED_HYBRIDPLUS (WITHCLIPPING = true).

options = struct('t', P.t, 'sigma', P.sigma, 'rho', P.rho, ...
    'tauFcn', hybridplus_eta(P.eta), 'initialStep', P.initialStep, ...
    'stepMin', P.stepMin, 'stepMax', P.stepMax);
if withClipping
    options.ell = P.ell;
    options.u = P.u;
end
end
