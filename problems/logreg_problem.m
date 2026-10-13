function [problem, constants] = logreg_problem(A, b, lambda)
%LOGREG_PROBLEM Gradient equation of l2-regularised logistic regression.
%
%   [PROBLEM, CONSTANTS] = LOGREG_PROBLEM(A, B, LAMBDA) with data A
%   (m-by-n, rows a_i'; include a column of ones for an intercept, which is
%   then regularised like every other weight), labels B in {-1,+1}^m and
%   LAMBDA > 0 returns the problem F(x) = grad phi(x) = 0, where
%     phi(x) = (1/m) sum_i log(1 + exp(-b_i a_i'x)) + (lambda/2) ||x||^2,
%     F(x)   = -(1/m) A' (b .* s(-b .* (A x))) + lambda x,  s(t) = 1/(1+e^{-t}).
%   PROBLEM has the fields F (for the equation solvers) and objective
%   ([phi, F] = objective(x), for L-BFGS); one evaluation of either costs
%   one product with A and one with A'.
%
%   Jacobian: J(x) = (1/m) A' D(x) A + lambda I with D diagonal, entries
%   s(1-s) in (0, 1/4]. Hence J is symmetric and, for EVERY x,
%     c2 I <= J(x) <= c1 I,   c2 = lambda,   c1 = lambda + ||A||_2^2/(4m).
%   CONSTANTS (all computable before any run):
%     c2            lambda
%     LUpper        min(||A||_F^2, ||A||_1 ||A||_inf) / (4m), a guaranteed
%                   upper bound for ||A||_2^2/(4m)
%     c1Upper       lambda + LUpper (an upper bound for c1)
%     LEstimate     normest(A)^2/(4m) (estimate only; reported, not used)
%     ellAdmissible 1/(1 + c2/(2 c1Upper)): with u = 1 it gives
%                   u/ell = 1 + c2/(2 c1Upper) < 1 + c2/c1, i.e. the
%                   compatibility condition, with delta >= c2/2 > 0.
%     m, n, nnz     size of the data

[m, n] = size(A);
if ~(isscalar(lambda) && isreal(lambda) && lambda > 0 && isfinite(lambda))
    error('bm:invalidProblem', 'lambda must be a positive finite scalar.');
end
b = double(b(:));
if numel(b) ~= m || any(abs(b) ~= 1)
    error('bm:invalidProblem', 'b must be an m-vector with entries in {-1,+1}.');
end
At = A';                                       % stored once; products are At*v
problem.F = @(x) grad_only(x);
problem.objective = @(x) objective(x);

normF2 = full(sum(nonzeros(A).^2));
norm1 = full(max(sum(abs(A), 1)));
normInf = full(max(sum(abs(A), 2)));
LUpper = min(normF2, norm1 * normInf) / (4 * m);
constants = struct('m', m, 'n', n, 'nnz', nnz(A), 'lambda', lambda, ...
    'c2', lambda, 'LUpper', LUpper, 'c1Upper', lambda + LUpper, ...
    'LEstimate', normest(A)^2 / (4 * m), ...
    'ellAdmissible', 1 / (1 + lambda / (2 * (lambda + LUpper))));

    function g = grad_only(x)
        z = b .* (A * x);
        g = -(At * (b .* sigmoid_neg(z))) / m + lambda * x;
    end

    function [phi, g] = objective(x)
        z = b .* (A * x);
        phi = sum(softplus_neg(z)) / m + 0.5 * lambda * (x' * x);
        g = -(At * (b .* sigmoid_neg(z))) / m + lambda * x;
    end
end

function s = sigmoid_neg(z)
% s(-z) = 1/(1 + e^z), evaluated without overflow.
s = zeros(size(z));
pos = z >= 0;
e = exp(-z(pos));
s(pos) = e ./ (1 + e);
s(~pos) = 1 ./ (1 + exp(z(~pos)));
end

function v = softplus_neg(z)
% log(1 + e^{-z}), evaluated without overflow.
v = max(-z, 0) + log1p(exp(-abs(z)));
end
