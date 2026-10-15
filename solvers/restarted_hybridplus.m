function result = restarted_hybridplus(problem, x0, options)
%RESTARTED_HYBRIDPLUS Restarted hybridplus (B_k = I), the main method.
%
%   RESULT = RESTARTED_HYBRIDPLUS(PROBLEM, X0, OPTIONS) solves
%   PROBLEM.F(x) = 0 from X0 with the identity-scaled method. The options
%   ell and u are accepted for interface uniformity and are not used. See
%   HYBRIDPLUS_CORE for the method and the options, HYBRIDPLUS_PARAMETERS
%   for the defaults, and BM_MAKE_RESULT for the result fields.
%   (Until 14 Oct 2026 this method was called hybridplus_cr.)
if nargin < 3, options = struct(); end
result = hybridplus_core(problem, x0, options, 'identity');
end
