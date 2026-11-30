function [results, parallelPurified] = solve_points(indices)
%SOLVE_POINTS Recompute the two-query SDPs at selected points of the paper's grid.
%   R = solve_points() solves all 50 points. R = solve_points(25) solves one.
%   [R, parallelPurified] also runs the parallel SDP on the averaged-purification pair.
%   Returned values stay in memory. Requires QETLAB, YALMIP and SCS.
if nargin == 0
    indices = 1:50;
end
validateattributes(indices, {'numeric'}, {'real','finite','integer','vector','nonempty','>=',1,'<=',50});
assert(numel(unique(indices)) == numel(indices), 'Use distinct grid indices.');
t = sort(indices(:)) / (51 * 2 * sqrt(5));
n = numel(t);
parallelBare = zeros(n,1);
sequentialBare = zeros(n,1);
sequentialPurified = zeros(n,1);
purifiedLower = zeros(n,1);
bareUpper = zeros(n,1);
if nargout > 1
    parallelPurified = zeros(n,1);
end

% C_+/C_- are unnormalized Choi operators on input x output, with equal priors.
id = eye(2);
X = [0 1; 1 0];
Y = [0 -1i; 1i 0];
Z = diag([1 -1]);
H = kron(X,Z) - kron(Y,Y) - kron(id,X);
% Both IO and E have dimension 4. The same swap projectors act on the two pairs.
pSym = SymmetricProjection(4,2);
pAsym = AntisymmetricProjection(4,2);
for j = 1:n
    fprintf('Solving point %d/%d (t = %.10g)\n', j, n, t(j));
    channels = cat(3, eye(4)/2 + t(j)*H, eye(4)/2 - t(j)*H);
    bare = zeros(16,16,2);
    purified = zeros(256,256,2);
    for h = 1:2
        C = channels(:,:,h);
        assert(min(eig(C)) > 0 && norm(PartialTrace(C,2,[2 2])-id,'fro') < 1e-12);
        bare(:,:,h) = kron(C,C);
        symBlock = pSym * bare(:,:,h) * pSym;
        asymBlock = pAsym * bare(:,:,h) * pAsym;
        % Raw order I1 O1 I2 O2 E1 E2, then I1 O1 E1 I2 O2 E2.
        raw = kron(symBlock,pSym/10) + kron(asymBlock,pAsym/6);
        purified(:,:,h) = PermuteSystems(raw,[1 2 5 3 4 6],[2 2 2 2 4 4]);
    end
    [~, parallelBare(j)] = Nchannels_2copy_parallel_discrimination(bare,[2 2]);
    [~, sequentialBare(j)] = Nchannels_2copy_sequential_discrimination(bare,[2 2]);
    [tester, sequentialPurified(j)] = Nchannels_2copy_sequential_discrimination(purified,[2 8]);
    assert(all(isfinite([parallelBare(j), sequentialBare(j), sequentialPurified(j)])) ...
        && all(isfinite(tester(:))), 'Nonfinite two-copy primal result.');
    if nargout > 1
        [~, parallelPurified(j)] = Nchannels_2copy_parallel_discrimination(purified,[2 8]);
        assert(isfinite(parallelPurified(j)), 'Nonfinite parallel purification score.');
    end
    purifiedLower(j) = (real(trace(tester(:,:,1)*purified(:,:,1))) + ...
                        real(trace(tester(:,:,2)*purified(:,:,2)))) / 2;
    bareUpper(j) = bare_dual(bare);
end
numericalGap = purifiedLower - bareUpper;
analyticalGap = t * (7-3*sqrt(5))/6;
results = table(t, parallelBare, sequentialBare, sequentialPurified, ...
    purifiedLower, bareUpper, numericalGap, analyticalGap, ...
    'VariableNames', {'t','ParallelBare','SequentialBare','SequentialPurified', ...
    'PurifiedLower','BareUpper','NumericalGap','AnalyticalGap'});
end

function upper = bare_dual(pair)
% Sequential dual on I1 O1 I2 O2, using the stored study's feasibility checks.
yalmip('clear');
dims = [2 2 2 2];
W = sdpvar(16,16,'hermitian','complex');
lambda = sdpvar(1);
constraints = [lambda >= 0, W == ProjSeqChannel(W,dims,[1 2]), ...
    trace(W) == 4*lambda, W-pair(:,:,1)/2 >= 0, W-pair(:,:,2)/2 >= 0];
options = sdpsettings('solver','scs','verbose',0,'cachesolvers',1, ...
    'scs.max_iters',500000,'scs.eps_abs',1e-9,'scs.eps_rel',1e-9);
solution = optimize(constraints,lambda,options);
assert(solution.problem == 0,'Dual solve failed: %s',solution.info);
upper = real(value(lambda));
assert(isfinite(upper) && upper > 0, 'Invalid dual score.');
W = value(W);
W = (W+W')/2;
normalized = W/upper;
tolerance = 1e-7;
for h = 1:2
    assert(min(eig(W-pair(:,:,h)/2)) >= -tolerance, 'Dual slack exceeds tolerance.');
end
assert(norm(normalized-ProjSeqChannel(normalized,dims,[1 2]),'fro') <= tolerance);
assert(abs(trace(normalized)-4) <= tolerance);
assert(norm(TR(normalized,4,dims)-TR(normalized,[3 4],dims),'fro') <= tolerance);
assert(norm(TR(normalized,[2 3 4],dims)-TR(normalized,1:4,dims),'fro') <= tolerance);
end
