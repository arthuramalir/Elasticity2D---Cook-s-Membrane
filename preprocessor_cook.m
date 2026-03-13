function [K,f,d] = preprocessor_cook(E, nu, Nel_edge, do_plots)
% preprocessor_cook  Set up globals, material, mesh, and BCs for Cook membrane.
%
%   [K,f,d] = preprocessor_cook(E, nu, Nel_edge, do_plots)
%       E        : Young's modulus
%       nu       : Poisson ratio (plane strain)
%       Nel_edge : number of elements per edge (Nel_edge x Nel_edge Q1 mesh)
%       do_plots : logical flag to enable mesh/deformation/stress plots

include_flags;

% ---- Material: plane strain elasticity matrix ----
mu     = E/(2*(1+nu));
lambda = E*nu/((1+nu)*(1-2*nu));
D      = [lambda+2*mu, lambda,        0; ...
          lambda,      lambda+2*mu,   0; ...
          0,           0,             2*mu];

% ---- Basic mesh specs ----
nsd  = 2;                 % number of space dimensions
nel  = Nel_edge^2;        % number of elements
nen  = 4;                 % Q1 quad
nee  = 4;                 % element edges (unused but kept for consistency)
ndof = 2;                 % DOFs per node
nnp  = (Nel_edge+1)^2;    % total nodes
neq  = nnp * ndof;        % total equations

% ---- Allocate global arrays ----
K = zeros(neq);      % global stiffness
f = zeros(neq,1);    % global force
d = zeros(neq,1);    % global displacement (initially zero)

counter    = zeros(nnp,1);
nodestress = zeros(nnp,3);

flags = zeros(neq,1);
e_bc  = zeros(neq,1);

P   = zeros(neq,1);            % point loads
b   = zeros(nen*ndof, nel);    % body forces (zero)

ngp = 2;                       % 2x2 Gauss integration

% ---- Essential boundary conditions: clamp left edge (x=0) ----
Nx = Nel_edge + 1;
Ny = Nel_edge + 1;

left_nodes = zeros(Ny,1);
for j = 1:Ny
    left_nodes(j) = (j-1)*Nx + 1;
end

for k = 1:numel(left_nodes)
    node = left_nodes(k);
    ix = (node-1)*ndof + 1;
    iy = ix + 1;
    flags(ix) = 2;  e_bc(ix) = 0.0;
    flags(iy) = 2;  e_bc(iy) = 0.0;
end

nd = numel(left_nodes)*ndof;   %#ok<NASGU> % number of essential BCs (for completeness)

% ---- Natural boundary conditions: shear traction on right edge ----
% Right boundary is x = 48, with vertical traction tau in +y direction.
Lx  = 48.0; %#ok<NASGU>
Y_top = 60.0; %#ok<NASGU>
Y_bot_left = 0.0; %#ok<NASGU>
Y_bot_right = 16.0; %#ok<NASGU>

nbe = Nel_edge;        % number of boundary edges along right side
n_bc = zeros(6, nbe);

% Node indices on right edge: i = Nx, j = 1..Ny
right_nodes = zeros(Ny,1);
for j = 1:Ny
    right_nodes(j) = j * Nx;  % (j-1)*Nx + Nx
end

% Shear traction value (given in the assignment)
tau = 100.0;

for e = 1:nbe
    node1 = right_nodes(e);
    node2 = right_nodes(e+1);
    n_bc(1,e) = node1;
    n_bc(2,e) = node2;
    % traction (tx, ty) at node1 and node2
    n_bc(3,e) = 0.0;   % tx at node1
    n_bc(4,e) = tau;   % ty at node1
    n_bc(5,e) = 0.0;   % tx at node2
    n_bc(6,e) = tau;   % ty at node2
end

% ---- Plot control flags ----
if do_plots
    plot_mesh      = 'yes';
    plot_disp      = 'yes';
    compute_stress = 'yes';
    plot_stress_xx = 'no';
    plot_mises     = 'no';
    % when plotting, also show node numbers so element sizes/shape are visible
    plot_nod       = 'yes';
else
    plot_mesh      = 'no';
    plot_disp      = 'no';
    compute_stress = 'no';
    plot_stress_xx = 'no';
    plot_mises     = 'no';
    plot_nod       = 'no';
end

fact     = 1.0;   % displacement scale factor for any plotting

% ---- Generate Cook membrane mesh ----
mesh2d_cook(Nel_edge);
