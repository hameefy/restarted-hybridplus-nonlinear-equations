function out = hybridplus_eta(label)
%HYBRIDPLUS_ETA Summable sequences eta_k of the hybridplus line search.
%
%   FCN = HYBRIDPLUS_ETA(LABEL) returns the function handle k -> eta_k
%   (k = 0, 1, ...) for one of the labels
%     '2^-k'        eta_k = 2^(-k)
%     '(k+1)^-2'    eta_k = (k+1)^(-2)
%     '0.01*2^-k'   eta_k = 0.01 * 2^(-k)
%   LABELS = HYBRIDPLUS_ETA() returns the list of labels.
%   (The solver option holding this handle is called tauFcn.)

labels = {'2^-k', '(k+1)^-2', '0.01*2^-k'};
if nargin == 0
    out = labels;
    return;
end
switch label
    case '2^-k',      out = @(k) 2.^(-k);
    case '(k+1)^-2',  out = @(k) 1 ./ (k + 1).^2;
    case '0.01*2^-k', out = @(k) 0.01 * 2.^(-k);
    otherwise
        error('bm:invalidOptions', 'Unknown eta sequence "%s"; use one of: %s.', ...
            label, strjoin(labels, ', '));
end
end
