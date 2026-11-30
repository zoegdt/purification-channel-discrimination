function projected = ProjSeqSuperChannel(X, dims, order)
% dims = [past, input1, output1, ..., inputK, outputK, future].
% Adapted from Marco Túlio Quintino (github.com/mtcq).
if nargin < 3 || isempty(order)
    extendedOrder = [];
else
    extendedOrder = [1, order+1, max(order)+2];
end
projected = ProjSeqProcess(X,[1 dims 1],extendedOrder);
end
