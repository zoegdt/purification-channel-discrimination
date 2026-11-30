function [Scal3,C3] = AveragedPurification3(C,din,dout,dE)
%AVERAGEDPURIFICATION3 Haar average of three uses of a common purification.
% C is one unnormalized Choi operator in input-output order, of rank <= dE.
% The Weingarten coefficients below apply for dE >= 3. The output registers
% are I1,O1,E1,I2,O2,E2,I3,O3,E3. The optional C3 is the bare tensor cube.

    dA = din*dout;
    validateattributes(din,{'numeric'},{'scalar','integer','positive'});
    validateattributes(dout,{'numeric'},{'scalar','integer','positive'});
    validateattributes(dE,{'numeric'},{'scalar','integer','>=',3});
    assert(isequal(size(C),[dA,dA]), ...
        'C must be one Choi matrix of size din*dout by din*dout.');
    assert(rank(full(C)) <= dE,'The environment dimension must be at least the Choi rank.');
    C3 = kron(kron(C,C),C);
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
