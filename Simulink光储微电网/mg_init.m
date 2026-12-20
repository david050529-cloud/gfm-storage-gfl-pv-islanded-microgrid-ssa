function x0=mg_init(p)
% Solve the pre-step equilibrium, then rotate from PCC to GFM coordinates.
Z=.02+1j*.08;
emf=@(U) U+Z*((.8-p-1j*.2)/U+1j*.04*U);
U=fzero(@(r) abs(emf(r))-1.02,[.85 1.15],optimset('TolX',1e-14));
delta=-angle(emf(U)); v=U*exp(1j*delta);
g=(1.02-v)/Z; il=(.8-1j*.2)/conj(v);
x0=[0;1.02*real(g)-.4;real(g);imag(g);real(v);imag(v); ...
    real(il);imag(il);delta;0;p/U;0];
end
