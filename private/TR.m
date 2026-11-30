function out = TR(X, positions, dims)
% Trace out the specified registers and replace them with normalized identities.
% From Marco Tulio Quintino's trace-and-replace routine (github.com/mtcq).
% PartialTrace and PermuteSystems are supplied by QETLAB.
if numel(positions) == numel(dims)
    out = trace(X) * eye(prod(dims)) / prod(dims);
    return
end
remaining = setdiff(1:numel(dims), positions);
dTraced = prod(dims(positions));
reduced = PartialTrace(X, positions, dims);
replaced = kron(eye(dTraced)/dTraced, reduced);
[~, restoreOrder] = sort([positions, remaining]);
out = PermuteSystems(replaced, restoreOrder, dims([positions, remaining]));
end
