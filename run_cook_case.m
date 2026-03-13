function UyC = run_cook_case(E, nu, Nel_edge, do_plots)
% run_cook_case  Solve Cook membrane with Q1 elements for given (E,nu,Nel_edge).
%
%   UyC = run_cook_case(E, nu, Nel_edge, do_plots)
%       returns the vertical displacement at point C.

include_flags;

% Preprocess: material, mesh, BCs
[K,f,d] = preprocessor_cook(E, nu, Nel_edge, do_plots);

% Assembly over all elements
for e = 1:nel
    [ke, fe] = elast2Delem(e);
    sctr = getsctr(e, IEN);
    K(sctr(:), sctr(:)) = K(sctr(:), sctr(:)) + ke;
    f(sctr(:))          = f(sctr(:)) + fe;
end

% Add point loads and tractions
f = point_and_trac(f);

% Apply essential boundary conditions (same procedure as in elasticity2d.m)
for n = 1:neq
    if (flags(n) == 2)
        f = f - K(:,n) * e_bc(n);
        K(n,:) = 0.0;
        K(:,n) = 0.0;
        K(n,n) = 1.0;
        f(n)   = e_bc(n);
    end
end

% Solve linear system
d = K \ f;

% Optionally run full postprocessing/plots for this case
if do_plots
    postprocessor(d);
end

% Extract vertical displacement at point C (top-right corner)
% Point C coordinates are (x=48, y=60).
Lx   = 48.0;
Ytop = 60.0;

include_flags;  %#ok<NASGU> to access x,y

% Find node closest to (48,60)
coords = [x(:), y(:)];
Ctarget = [Lx, Ytop];
[~, idC] = min(sum((coords - Ctarget).^2, 2));

UyC = d(2*idC);   % DOF ordering: [ux1; uy1; ux2; uy2; ...]
