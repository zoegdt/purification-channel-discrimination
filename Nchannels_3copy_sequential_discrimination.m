function [T,psucc] = Nchannels_3copy_sequential_discrimination(Ck,d)

din  = d(1);
dout = d(2);
N    = size(Ck,3);

yalmip('clear');

T = sdpvar(din*dout*din*dout*din*dout, ...
           din*dout*din*dout*din*dout,N,'hermitian','complex');
%T in L(Ai Ao Bi Bo Ci Co)

F = [trace(sum(T,3))==dout^3,
    sum(T,3)==ProjSeqSuperChannel(sum(T,3),[1 din dout din dout din dout 1])];

psucc = 0;
for i=1:N
    F = F + [T(:,:,i)>=0];
    %p_succ = p_seq + (1/N)*real(trace(T(:,:,i)*kron(kron(C(:,:,i),C(:,:,i)),C(:,:,i))));
    psucc = psucc + (1/N)*real(trace(T(:,:,i)*Ck(:,:,i)));
end

%solution = solvesdp(F,-psucc,sdpsettings('solver','scs','verbose',1,'cachesolvers',0,'scs.max_iters',50000));
solution = solvesdp(F,-psucc,sdpsettings('solver','scs','verbose',1,'cachesolvers',1,'scs.max_iters',50000,'scs.eps_abs',1e-7,'scs.eps_rel',1e-7));


T = double(T);
psucc = double(psucc);
