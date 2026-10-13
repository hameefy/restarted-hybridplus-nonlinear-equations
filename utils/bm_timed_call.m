function [result, wall, cpu] = bm_timed_call(solver, problem, x0, options, cfg)
%BM_TIMED_CALL Run one solver on one case, timed, never losing a failure.
%
%   [RESULT, WALL, CPU] = BM_TIMED_CALL(SOLVER, PROBLEM, X0, OPTIONS, CFG)
%   calls SOLVER.fun(PROBLEM, X0, OPTIONS) and returns its result with the
%   wall-clock time (tic/toc) and process CPU time (cputime) of the call.
%   With cfg.timingRepeats > 1 the call is repeated and the median times
%   are returned; counters and status come from the first call (all
%   solvers are deterministic). An exception is recorded as status
%   'implementation_error' (rethrown if cfg.stopOnError is true). The final
%   iterate is dropped from RESULT to keep memory small.

walls = zeros(cfg.timingRepeats, 1);
cpus = zeros(cfg.timingRepeats, 1);
result = [];
for rep = 1:cfg.timingRepeats
    try
        c0 = cputime;
        t0 = tic;
        current = solver.fun(problem, x0, options);
        walls(rep) = toc(t0);
        cpus(rep) = cputime - c0;
    catch err
        if cfg.stopOnError
            rethrow(err);
        end
        result = failure_result(solver.name, err);
        wall = NaN; cpu = NaN;
        return;
    end
    if rep == 1
        result = current;
    end
    clear current
end
check_result(result, solver.name);
result.x = [];
wall = median(walls);
cpu = median(cpus);
end

function result = failure_result(solverName, err)
msg = sprintf('%s: %s', err.identifier, err.message);
result = struct('solver', solverName, 'x', [], 'finalResidual', Inf, ...
    'status', 'implementation_error', 'success', false, 'message', msg, ...
    'iterations', 0, 'functionEvaluations', NaN, 'invalidEvaluations', NaN, ...
    'jacobianEvaluations', 0, 'restarts', 0, ...
    'history', struct('enabled', false, 'residualNorm', NaN, ...
    'stepLength', NaN, 'restarted', false));
end

function check_result(result, solverName)
required = {'status', 'success', 'iterations', 'functionEvaluations', ...
    'invalidEvaluations', 'restarts', 'finalResidual', 'message', 'history'};
missing = setdiff(required, fieldnames(result));
if ~isempty(missing)
    error('bm:resultSchema', '%s returned a result without field(s): %s.', ...
        solverName, strjoin(missing, ', '));
end
end
