function projected = ProjParSuperChannel(X, dims)
% Project onto the parallel superchannel span with explicit past and future registers.
% Adapted from Marco Túlio Quintino (github.com/mtcq).
future = numel(dims);
outputs = 3:2:future-1;
afterPast = 2:future;
dimension = prod(dims);
dAfterPast = prod(dims(afterPast));
pastMarginal = PartialTrace(X,afterPast,dims);
projected = X - TR(X,future,dims) + TR(X,[outputs future],dims) ...
              - kron(pastMarginal,eye(dAfterPast)/dAfterPast) ...
              + trace(X)*eye(dimension)/dimension;
end
