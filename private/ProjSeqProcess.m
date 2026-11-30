function projected = ProjSeqProcess(X, dims, order)
% Project onto the sequential tester span, dual to the channel normalization.
% Adapted from Marco Túlio Quintino (github.com/mtcq).
if nargin < 3
    order = [];
end
dimension = prod(dims);
projected = X - ProjSeqChannel(X,dims,order) + trace(X)*eye(dimension)/dimension;
end
