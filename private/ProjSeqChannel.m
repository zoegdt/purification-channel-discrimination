function projected = ProjSeqChannel(X, dims, order)
% Project onto the linear span of sequential channels in the given causal order.
% Registers alternate input, output. Adapted from Marco Túlio Quintino (github.com/mtcq).
parties = numel(dims)/2;
if nargin < 3 || isempty(order)
    order = 1:parties;
end
projected = X;
later = [];
for step = parties:-1:1
    party = order(step);
    withOutput = [later, 2*party];
    projected = projected - TR(projected,withOutput,dims) ...
                          + TR(projected,[2*party-1, withOutput],dims);
    later = [withOutput, 2*party-1];
end
end
