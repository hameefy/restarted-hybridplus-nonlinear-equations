function result = ds_restarted_hybridplus(problem, x0, options)
%DS_RESTARTED_HYBRIDPLUS Diagonally scaled restarted hybridplus.
%
%   RESULT = DS_RESTARTED_HYBRIDPLUS(PROBLEM, X0, OPTIONS) solves
%   PROBLEM.F(x) = 0 from X0 with the generalisation of restarted
%   hybridplus in which the residual is scaled by the clipped diagonal
%   secant matrix B_k with entries in [1/u, 1/ell]. See HYBRIDPLUS_CORE for
%   the method and the options, HYBRIDPLUS_PARAMETERS for the defaults,
%   and BM_MAKE_RESULT for the result fields.
%   (Until 14 Oct 2026 this method was called restarted_hybridplus.)
if nargin < 3, options = struct(); end
result = hybridplus_core(problem, x0, options, 'diagonal');
end
