function [K,f,d] = preprocessor_cook_mixed(E, nu, Nel_edge)
% preprocessor_cook_mixed  Setup for Cook membrane with mixed Q1-P0 (u-p).
%
%   [K,f,d] = preprocessor_cook_mixed(E, nu, Nel_edge)
%       E        : Young's modulus
%       nu       : Poisson ratio (3D, used to define lambda, mu, K)
%       Nel_edge : number of Q1 elements per edge
%
% This builds the global system with 2 displacement DOFs per node and
% 1 pressure DOF per element (piecewise constant P0 pressure).

include_flags;

% ---- Material parameters (3D isotropic, used in plane strain) ----
mu     = E/(2*(1+nu));
lambda = E*nu/((1+nu)*(1-2*nu));
Kbulk  = lambda + 2*mu/3;   % bulk modulus

% Save for element routines
global Cdev Kbulk_global

% Deviatoric elasticity tensor in 2D plane strain Voigt form
% using strain vector [exx, eyy, gxy] with gxy = 2*exy.
% Cdev = mu * [ 4/3  -2/3   0;
%              -2/3   4/3   0;
%               0      0    1];
Cdev = mu * [ 4/3, -2/3, 0; ...
             -2/3,  4/3, 0; ...
              0,    0,   1];
Kbulk_global = Kbulk;

% ---- Mesh and DOF counts ----
nsd  = 2;                 % space dimensions
nel  = Nel_edge^2;        % number of elements
nen  = 4;                 % Q1 quad nodes per element
nee  = 4;                 %#ok<NASGU> element edges (unused)
ndof = 2;                 % displacement DOFs per node
nnp  = (Nel_edge+1)^2;    % total nodes

ndof_u = nnp * ndof;      % total displacement DOFs
ndof_p = nel;             % one pressure DOF per element
neq    = ndof_u + ndof_p; % total equations

% ---- Allocate global arrays ----
K = zeros(neq);         % global stiffness (u and p)
f = zeros(neq,1);       % global force (loads only on u part)
d = zeros(neq,1);       % global unknowns [u; p]

counter    = zeros(nnp,1);
nodestress = zeros(nnp,3);

flags = zeros(neq,1);
e_bc  = zeros(neq,1);

P   = zeros(neq,1);            % point loads (only u entries used)
b   = zeros(nen*ndof, nel);    % body forces (only for u)

ngp = 2;                       % 2x2 Gauss integration

% ---- Essential BCs: clamp left edge (x=0) for displacements only ----
Nx = Nel_edge + 1;
Ny = Nel_edge + 1;

left_nodes = zeros(Ny,1);
for j = 1:Ny
    left_nodes(j) = (j-1)*Nx + 1;
end

for k = 1:numel(left_nodes)
    node = left_nodes(k);
    ix = (node-1)*ndof + 1;     % x-DOF index in global u block
    iy = ix + 1;                % y-DOF index
    flags(ix) = 2;  e_bc(ix) = 0.0;
    flags(iy) = 2;  e_bc(iy) = 0.0;
end

% No essential BCs on pressure DOFs (last ndof_p entries in d).

nd = numel(left_nodes)*ndof;   %#ok<NASGU>

% ---- Natural BCs: vertical shear traction on right edge (x=48) ----
Lx = 48.0; %#ok<NASGU>

nbe = Nel_edge;        % number of boundary edges along right side
n_bc = zeros(6, nbe);

% Node indices on right edge: i = Nx, j = 1..Ny
right_nodes = zeros(Ny,1);
for j = 1:Ny
    right_nodes(j) = j * Nx;
end

% Shear traction value (in +y)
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

% ---- Plot flags ----
plot_mesh      = 'no';
plot_disp      = 'no';
compute_stress = 'no';
plot_stress_xx = 'no';
plot_mises     = 'no';
plot_nod       = 'no';

fact = 1.0; %#ok<NASGU>

% ---- Generate Cook membrane mesh ----
mesh2d_cook(Nel_edge);
