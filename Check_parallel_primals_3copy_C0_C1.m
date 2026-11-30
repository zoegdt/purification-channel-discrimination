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

if ~exist('runFullScalSDPs','var')
    runFullScalSDPs = false;
end

clearvars -except runSDPs saveResults runBareSDPs runReducedScalPrimal runFullScalSDPs;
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

    [Scal3,C3] = AveragedPurification3(C,din,dout,dE);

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

    % Bare and averaged access have equal parallel optima. Lift the bare
    % tester with the identity on E1,E2,E3 and score it on each averaged Choi.
    correctParallel = zeros(N,1);
    for h = 1:N
        lifted = kron(sparse(TbareParallel(:,:,h)),speye(dE^3));
        lifted = PermuteSystems(lifted,[1,4,2,5,3,6], ...
            [(din*dout)*ones(1,3),dE*ones(1,3)]);
        correctParallel(h) = real(full(sum(sum(lifted.*CScal(:,:,h).'))));
    end
    psucc_Scal_parallel = priors*correctParallel;
    assert(abs(psucc_Scal_parallel-psucc_bare_parallel) < 1e-7, ...
        'Parallel tester scores disagree for bare and averaged access.');

    % Sequential primal with the bare three-copy channels.
    [TbareSequential,psucc_bare_sequential] = ...
        Nchannels_3copy_sequential_discrimination(Cbare,[din,dout]);

else

    TbareParallel = [];
    TbareSequential = [];
    psucc_bare_parallel = nan;
    psucc_Scal_parallel = nan;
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

% Optional unreduced SDPs. Each purified query outputs both O and E.
% For the paper pair the two tester elements are 1728-by-1728.
if runFullScalSDPs
    [TScalParallelFull,psucc_Scal_parallel_full] = ...
        Nchannels_3copy_parallel_discrimination(CScal,[din,dout*dE]);
    [TScalSequentialFull,psucc_Scal_sequential_full] = ...
        Nchannels_3copy_sequential_discrimination(CScal,[din,dout*dE]);
    assert(all(isfinite([psucc_Scal_parallel_full,psucc_Scal_sequential_full])), ...
        'A full averaged-purification SDP did not return a finite score.');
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
    psucc_Scal_parallel, ...
    'VariableNames',{ ...
        'BareThreeCopyParallel', ...
        'BareThreeCopySequential', ...
        'ScalThreeCopySequential', ...
        'BareSequentialMinusParallel', ...
        'ScalSequentialMinusBareSequential', ...
        'EnvironmentTraceResidualC0', ...
        'EnvironmentTraceResidualC1', ...
        'ScalThreeCopyParallel'});

if runFullScalSDPs
    primalResults.ScalThreeCopyParallelFull = psucc_Scal_parallel_full;
    primalResults.ScalThreeCopySequentialFull = psucc_Scal_sequential_full;
end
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
        'psucc_Scal_parallel','psucc_Scal_sequential', ...
        'sequentialBareMinusParallel', ...
        'sequentialScalMinusBareSequential', ...
        'primalResults','environmentTraceResidual', ...
        'din','dout','dE','N','priors','-v7.3');

    writetable(primalResults,fullfile( ...
        outputDirectory,'C0_C1_3copy_primal_results.csv'));
end
