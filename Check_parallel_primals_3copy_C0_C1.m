%% THREE-COPY PRIMAL DISCRIMINATION OF C_0 AND C_1
%
% C_0 = |00><00| + |11><11|,
%
% C_1 = (1/2)|-0><-0| + |+1><+1| + (1/2)|-1><-1|.
%
% The Choi ordering is I,O.  The three-copy bare objects are ordered
%
%   I1,O1,I2,O2,I3,O3,
%
% and the averaged three-combs are ordered
%
%   I1,O1,E1,I2,O2,E2,I3,O3,E3.

if ~exist('runSDPs','var')
    runSDPs = true;
end

if ~exist('saveResults','var')
    saveResults = false;
end

if ~exist('runBareSDPs','var')
    runBareSDPs = runSDPs;
end

if ~exist('runReducedScalPrimal','var')
    runReducedScalPrimal = runSDPs;
end

clearvars -except runSDPs saveResults runBareSDPs runReducedScalPrimal;
clc;

scriptDirectory = fileparts(mfilename('fullpath'));
if isempty(scriptDirectory)
    scriptDirectory = pwd;
end

%% Basic data

din = 2;
dout = 2;
dE = 3;
N = 2;
priors = ones(1,N)/N;

assert(dE >= 3, 'The k = 3 Weingarten formula requires dE >= 3.');

zero = [1;0];
one = [0;1];
plus = (zero + one)/sqrt(2);
minus = (zero - one)/sqrt(2);

ketbra = @(v) v*v';

% The first tensor factor is the input and the second is the output.
C0 = ketbra(kron(zero,zero)) + ketbra(kron(one,one));
C1 = (1/2)*ketbra(kron(minus,zero)) ...
   + ketbra(kron(plus,one)) ...
   + (1/2)*ketbra(kron(minus,one));

C0 = full((C0 + C0')/2);
C1 = full((C1 + C1')/2);

Iin = eye(din);

for hypothesis = 1:N
    if hypothesis == 1
        C = C0;
    else
        C = C1;
    end

    assert(min(real(eig(C))) >= -1e-12, ...
        'Hypothesis %d is not positive semidefinite.',hypothesis);

    traceOutput = PartialTrace(C,2,[din,dout]);
    assert(norm(traceOutput - Iin,'fro') <= 1e-12, ...
        'Hypothesis %d is not trace preserving.',hypothesis);
end

%% Three-copy bare and averaged objects

dimC3 = (din*dout)^3;
dimScal3 = (din*dout*dE)^3;

Cbare = complex(zeros(dimC3,dimC3,N));
CScal = complex(zeros(dimScal3,dimScal3,N));
environmentTraceResidual = zeros(N,1);

for hypothesis = 1:N
    if hypothesis == 1
        C = C0;
    else
        C = C1;
    end

    C3 = kron(kron(C,C),C);
    C3 = full((C3 + C3')/2);

    Scal3 = Scal3FromChoiPower(C3,din,dout,dE);
    Scal3 = full((Scal3 + Scal3')/2);

    traceEnvironment = PartialTrace( ...
        Scal3,[3,6,9],repmat([din,dout,dE],1,3));

    environmentTraceResidual(hypothesis) = ...
        norm(traceEnvironment - C3,'fro');

    assert(environmentTraceResidual(hypothesis) <= 1e-10, ...
        ['Tracing out E1,E2,E3 did not recover C^{tensor 3} for ', ...
         'hypothesis %d.'],hypothesis);

    Cbare(:,:,hypothesis) = C3;
    CScal(:,:,hypothesis) = Scal3;
end

fprintf('size(Cbare) = [%s]\n',num2str(size(Cbare)));
fprintf('size(CScal) = [%s]\n',num2str(size(CScal)));
fprintf('||Tr_E Scal_0^(3) - C_0^(x3)||_F = %.3e\n', ...
    environmentTraceResidual(1));
fprintf('||Tr_E Scal_1^(3) - C_1^(x3)||_F = %.3e\n', ...
    environmentTraceResidual(2));

%% Parallel and sequential primal values

if runBareSDPs
    % Parallel primal with the bare three-copy channels.
    [TbareParallel,psucc_bare_parallel] = ...
        Nchannels_3copy_parallel_discrimination(Cbare,[din,dout]);

    % Sequential primal with the bare three-copy channels.
    [TbareSequential,psucc_bare_sequential] = ...
        Nchannels_3copy_sequential_discrimination(Cbare,[din,dout]);

else

    TbareParallel = [];
    TbareSequential = [];
    psucc_bare_parallel = nan;
    psucc_bare_sequential = nan;

    fprintf('Bare three-copy SDPs were skipped.\n');
end

if runReducedScalPrimal
    % Reduced sequential primal with the averaged three-combs.  The
    % explicit filtered-support certificate avoids the dense 1728-by-1728
    % generic sequential SDP.
    [TScalSequential,M0ScalSequential,M1ScalSequential, ...
        psucc_Scal_sequential,ScalSequentialCertificate] = ...
        ReducedSequentialScal3Primal_C0_C1(CScal,[din,dout,dE]);

else

    TScalSequential = [];
    M0ScalSequential = [];
    M1ScalSequential = [];
    psucc_Scal_sequential = nan;
    ScalSequentialCertificate = struct();

    fprintf('Reduced Scal three-copy primal was skipped.\n');
end

sequentialBareMinusParallel = ...
    psucc_bare_sequential - psucc_bare_parallel;

sequentialScalMinusBareSequential = ...
    psucc_Scal_sequential - psucc_bare_sequential;


primalResults = table( ...
    psucc_bare_parallel, ...
    psucc_bare_sequential, ...
    psucc_Scal_sequential, ...
    sequentialBareMinusParallel, ...
    sequentialScalMinusBareSequential, ...
    environmentTraceResidual(1), ...
    environmentTraceResidual(2), ...
    'VariableNames',{ ...
        'BareThreeCopyParallel', ...
        'BareThreeCopySequential', ...
        'ScalThreeCopySequential', ...
        'BareSequentialMinusParallel', ...
        'ScalSequentialMinusBareSequential', ...
        'EnvironmentTraceResidualC0', ...
        'EnvironmentTraceResidualC1'});

disp(primalResults);

if saveResults
    outputDirectory = fullfile(scriptDirectory,'output');
    if ~isfolder(outputDirectory)
        mkdir(outputDirectory);
    end
    save(fullfile(outputDirectory,'C0_C1_3copy_primal_results.mat'), ...
        'C0','C1','Cbare','CScal', ...
        'TbareParallel','TbareSequential','TScalSequential', ...
        'M0ScalSequential','M1ScalSequential', ...
        'ScalSequentialCertificate', ...
        'psucc_bare_parallel','psucc_bare_sequential', ...
        'psucc_Scal_sequential', ...
        'sequentialBareMinusParallel', ...
        'sequentialScalMinusBareSequential', ...
        'primalResults','environmentTraceResidual', ...
        'din','dout','dE','N','priors','-v7.3');

    writetable(primalResults,fullfile( ...
        outputDirectory,'C0_C1_3copy_primal_results.csv'));
end

%% Build Scal^(3)(C) from the three-copy Weingarten formula

function Scal3 = Scal3FromChoiPower(C3,din,dout,dE)

    dA = din*dout;
    permutationList = perms(1:3);
    numberPermutations = size(permutationList,1);

    w_e = (dE^2 - 2)/(dE*(dE^2 - 1)*(dE^2 - 4));
    w_t = -1/((dE^2 - 1)*(dE^2 - 4));
    w_c = 2/(dE*(dE^2 - 1)*(dE^2 - 4));

    WA = cell(1,numberPermutations);
    WE = cell(1,numberPermutations);
    centralEnvironmentOperator = w_e*speye(dE^3);

    for a = 1:numberPermutations
        permutation = permutationList(a,:);
        WA{a} = sparse(PermutationOperator( ...
            dA*ones(1,3),permutation,0,1));
        WE{a} = sparse(PermutationOperator( ...
            dE*ones(1,3),permutation,0,1));

        numberCycles = NumberOfCycles(permutation);
        if numberCycles == 2
            centralEnvironmentOperator = centralEnvironmentOperator ...
                + w_t*WE{a};
        elseif numberCycles == 1
            centralEnvironmentOperator = centralEnvironmentOperator ...
                + w_c*WE{a};
        end
    end

    % Raw order: I1,O1,I2,O2,I3,O3,E1,E2,E3.
    ScalRaw = sparse((dA*dE)^3,(dA*dE)^3);
    for a = 1:numberPermutations
        ScalRaw = ScalRaw + kron( ...
            sparse(C3)*WA{a}, ...
            WE{a}*centralEnvironmentOperator);
    end

    ScalRaw = sparse((ScalRaw + ScalRaw')/2);

    % Interleave E_r with I_r,O_r.
    Scal3 = PermuteSystems(ScalRaw,[1,2,7,3,4,8,5,6,9], ...
        [din,dout,din,dout,din,dout,dE,dE,dE]);
end

function numberCycles = NumberOfCycles(permutation)

    numberSystems = numel(permutation);
    visited = false(1,numberSystems);
    numberCycles = 0;

    for start = 1:numberSystems
        if ~visited(start)
            numberCycles = numberCycles + 1;
            current = start;

            while ~visited(current)
                visited(current) = true;
                current = permutation(current);
            end
        end
    end
end
