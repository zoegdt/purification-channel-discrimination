function [T,M0,M1,psucc,certificate] = ...
    ReducedSequentialScal3Primal_C0_C1(CScal,d)
%REDUCEDSEQUENTIALSCAL3PRIMAL_C0_C1 Exact reduced primal for Scal^(3).
%
% The two hypotheses are the C_0,C_1 pair in Check_parallel_primals_3copy_C0_C1.
% CScal is ordered I1,O1,E1,I2,O2,E2,I3,O3,E3.  This routine constructs
% the sparse deterministic sequential tester T = M0 + M1 from the explicit
% filtered-support certificate, rather than optimizing a dense 1728-by-1728
% SDP variable.

    din = d(1);
    dout = d(2);
    dE = d(3);
    dOutFlagged = dout*dE;
    D = (din*dOutFlagged)^3;

    assert(isequal(size(CScal),[D,D,2]), ...
        'CScal must have size %d-by-%d-by-2.',D,D);
    assert(din == 2 && dout == 2 && dE == 3, ...
        ['This reduced certificate is the explicit three-copy ', ...
         'certificate for din = dout = 2 and dE = 3.']);

    zero = sparse([1;0]);
    one = sparse([0;1]);
    P0 = zero*zero';
    P1 = one*one';

    % R acts from E1,E2 to I3,O2,I2,O1,E1,E2, in that order.
    ket0001 = kron(kron(kron(zero,zero),zero),one);
    ket1110 = kron(kron(kron(one,one),one),zero);
    F_E12 = sparse(PermutationOperator([dE,dE],[2,1],0,1));
    identityE12 = speye(dE^2);

    R = kron(ket0001,identityE12) - kron(ket1110,F_E12);
    Bstar = R*R';

    ket0101 = kron(kron(kron(zero,one),zero),one);
    ket1010 = kron(kron(kron(one,zero),one),zero);
    Gstar = kron(ket0101*ket0101' + ket1010*ket1010', ...
        identityE12);

    % Raw order for T and M0:
    % O3,E3,I3,O2,I2,O1,E1,E2,I1.
    Nstar = kron(Bstar + Gstar,P1);
    Traw = kron(speye(dOutFlagged),Nstar);
    M0raw = kron(kron(kron(P0,speye(dE)),Bstar),P1);
    M1raw = Traw - M0raw;

    rawDimensions = [dout,dE,din,dout,din,dout,dE,dE,din];
    targetPermutation = [9,6,7,5,4,8,3,1,2];

    T = sparse(PermuteSystems(Traw,targetPermutation,rawDimensions));
    M0 = sparse(PermuteSystems(M0raw,targetPermutation,rawDimensions));
    M1 = sparse(PermuteSystems(M1raw,targetPermutation,rawDimensions));

    T = sparse((T + T')/2);
    M0 = sparse((M0 + M0')/2);
    M1 = sparse((M1 + M1')/2);

    % Check the deterministic sequential normalization in the same affine
    % representation used by Nchannels_3copy_sequential_discrimination.
    projectedT = ProjSeqSuperChannel(T, ...
        [1,din,dOutFlagged,din,dOutFlagged,din,dOutFlagged,1]);
    deterministicResidual = norm(T - projectedT,'fro');
    traceResidual = abs(full(trace(T)) - dOutFlagged^3);

    probabilities = zeros(2,2);
    for outcome = 1:2
        if outcome == 1
            M = M0;
        else
            M = M1;
        end

        for hypothesis = 1:2
            probabilities(outcome,hypothesis) = real(full( ...
                sum(sum(M.*CScal(:,:,hypothesis).'))));
        end
    end

    normalizationResidual = max(abs(sum(probabilities,1) - 1));
    crossError = max(abs([probabilities(1,2),probabilities(2,1)]));
    correctOutcomeError = max(abs([ ...
        probabilities(1,1) - 1,probabilities(2,2) - 1]));

    assert(deterministicResidual <= 1e-10, ...
        'The reduced tester failed the sequential normalization check.');
    assert(traceResidual <= 1e-10, ...
        'The reduced tester has the wrong trace normalization.');
    assert(normalizationResidual <= 1e-10, ...
        'The tester does not normalize the two comb hypotheses.');
    assert(crossError <= 1e-10 && correctOutcomeError <= 1e-10, ...
        'The reduced tester did not perfectly discriminate the two combs.');

    psucc = (probabilities(1,1) + probabilities(2,2))/2;

    certificate = struct();
    certificate.probabilities = probabilities;
    certificate.deterministicResidual = deterministicResidual;
    certificate.traceResidual = traceResidual;
    certificate.normalizationResidual = normalizationResidual;
    certificate.crossError = crossError;
    certificate.correctOutcomeError = correctOutcomeError;
    certificate.successProbability = psucc;
end
