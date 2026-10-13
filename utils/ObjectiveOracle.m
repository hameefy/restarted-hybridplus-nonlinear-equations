classdef ObjectiveOracle < handle
%OBJECTIVEORACLE Counted, budget-enforcing wrapper around [phi, grad phi].
%
%   ORACLE = OBJECTIVEORACLE(FUN, N, BUDGET) wraps FUN, which must return
%   [PHI, G] = FUN(X) with a real scalar PHI and a vector G in R^N. It is
%   the counterpart of RESIDUALORACLE for solvers that minimise phi (here
%   L-BFGS on problems with F = grad phi).
%
%   [PHI, G, VALID] = ORACLE.evaluate(X) counts ONE evaluation per call, so
%   that one joint evaluation of (phi, grad phi) costs the same as one
%   evaluation of F = grad phi in RESIDUALORACLE. For the logistic
%   regression problems both cost one product with A and one with A'
%   (phi is a by-product of A*x). VALID is false when PHI or G is not
%   finite and real; the solver must reject the trial.
%
%   As in RESIDUALORACLE, a call after the budget is exhausted throws
%   'bm:budgetExhausted' without evaluating FUN.

    properties (SetAccess = private)
        Fun
        Dimension
        Budget
        Count = 0
        InvalidCount = 0
    end

    methods
        function obj = ObjectiveOracle(fun, n, budget)
            if ~isa(fun, 'function_handle')
                error('bm:invalidOracle', 'FUN must be a function handle.');
            end
            if ~(isscalar(n) && isnumeric(n) && n >= 1 && n == floor(n))
                error('bm:invalidOracle', 'N must be a positive integer.');
            end
            if ~(isscalar(budget) && isnumeric(budget) && budget >= 1 && ...
                    budget == floor(budget))
                error('bm:invalidOracle', 'BUDGET must be a positive integer.');
            end
            obj.Fun = fun;
            obj.Dimension = n;
            obj.Budget = budget;
        end

        function [phi, g, valid] = evaluate(obj, x)
            if obj.Count >= obj.Budget
                error('bm:budgetExhausted', ...
                    'Objective-evaluation budget of %d reached.', obj.Budget);
            end
            obj.Count = obj.Count + 1;
            [phi, g] = obj.Fun(x);
            valid = isnumeric(phi) && isscalar(phi) && isreal(phi) && isfinite(phi) && ...
                isnumeric(g) && isreal(g) && numel(g) == obj.Dimension && all(isfinite(g(:)));
            if valid
                g = double(g(:));
            else
                phi = Inf; g = [];
                obj.InvalidCount = obj.InvalidCount + 1;
            end
        end
    end
end
