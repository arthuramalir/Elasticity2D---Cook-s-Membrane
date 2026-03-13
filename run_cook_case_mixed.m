function UyC = run_cook_case_mixed(E, nu, Nel_edge)
% run_cook_case_mixed  Solve Cook membrane with mixed Q1-P0 formulation.
%
%   UyC = run_cook_case_mixed(E, nu, Nel_edge)
%       returns vertical displacement at point C for given (E,nu,Nel_edge).

include_flags;

% Preprocess mixed system (sets globals and mesh)
[K,f,d] = preprocessor_cook_mixed(E, nu, Nel_edge);

% Displacement DOFs and pressure DOFs
ndof_u = nnp * ndof;   % first part of global vectors is displacement

% Assembly over all elements
for e = 1:nel
    [ke, fe] = elast2Delem_mixed(e);
    sctr_u = getsctr(e, IEN);   % 1x8, displacement DOFs
    sctr_p = ndof_u + e;        % scalar index for pressure DOF of element e
    sctr   = [sctr_u, sctr_p];  % 1x9

    K(sctr, sctr) = K(sctr, sctr) + ke;
    f(sctr)       = f(sctr)       + fe;
end

% Add point loads and tractions on displacement DOFs only
f = point_and_trac(f);

% Apply essential boundary conditions on displacement DOFs only.
for n = 1:ndof_u
    if (flags(n) == 2)
        f = f - K(:,n) * e_bc(n);
        K(n,:) = 0.0;
        K(:,n) = 0.0;
        K(n,n) = 1.0;
        f(n)   = e_bc(n);
    end
end

% No Dirichlet conditions on pressure DOFs (n > ndof_u).

% Solve linear system
d = K \ f;

% Extract displacement part (ignore pressures for post-processing)
ud = d(1:ndof_u);

% Find node closest to point C (48,60)
Lx   = 48.0;
Ytop = 60.0;

% Use same convention as in run_cook_case: coords is (nnp x 2)
coords  = [x(:), y(:)];
Ctarget = [Lx, Ytop];
[~, idC] = min(sum((coords - Ctarget).^2, 2));

UyC = ud(2*idC);   % DOF ordering: [ux1; uy1; ux2; uy2; ...]
