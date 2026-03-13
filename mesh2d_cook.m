function mesh2d_cook(Nel_edge)
% mesh2d_cook  Generate a structured Q1 mesh for the Cook membrane.
%   Nel_edge : number of elements per edge (Nel_edge x Nel_edge elements).
%
% The Cook membrane geometry (units consistent with E, tau):
%   Bottom-left : (0,  0)
%   Top-left    : (0, 44)
%   Bottom-right: (48,44)
%   Top-right C : (48,60)
%   So the left edge height is 44 and point C is 16 above the clamped
%   top on the left; both bottom and top edges are slanted.
%
% Node numbering is structured:
%   i = 1..Nx, j = 1..Ny,  Nx = Ny = Nel_edge+1
%   id(i,j) = (j-1)*Nx + i

include_flags;

Nx = Nel_edge + 1;           % nodes per edge in x-direction
Ny = Nel_edge + 1;           % nodes per edge in y-direction
nnp = Nx * Ny;               %#ok<NASGU> % total number of nodes (also global)
nel = Nel_edge * Nel_edge;   %#ok<NASGU> % total number of elements (also global)

% NOTE: original code stores nodal coordinates as row vectors (1 x nnp).
% We keep the same convention so that C = [x(je); y(je)]' in elast2Delem
% has size 4x2 and GN*C in BmatElast2D is well-defined.
x = zeros(1,nnp); %#ok<NASGU>
y = zeros(1,nnp); %#ok<NASGU>

Lx = 48.0;   % length in x
Y_bot_left  = 0.0;   % left bottom  (0,0)
Y_top_left  = 44.0;  % left top     (0,44)
Y_bot_right = 44.0;  % right bottom (48,44)
Y_top_right = 60.0;  % right top C  (48,60)

% Generate nodal coordinates using bilinear mapping
for j = 1:Ny
    eta = (j-1)/Nel_edge;            % 0 -> bottom, 1 -> top
    % Linear interpolation of y along left (x=0) and right (x=48) edges
    y_left  = Y_bot_left  + (Y_top_left  - Y_bot_left)  * eta;
    y_right = Y_bot_right + (Y_top_right - Y_bot_right) * eta;
    for i = 1:Nx
        xi = (i-1)/Nel_edge;         % 0 -> left, 1 -> right
        id = (j-1)*Nx + i;
        x(id) = Lx * xi;
        y(id) = (1-xi) * y_left + xi * y_right;
    end
end

% Generate connectivity IEN (Q1 elements)
IEN = zeros(4, nel); %#ok<NASGU>
e = 0;
for j = 1:(Ny-1)
    for i = 1:(Nx-1)
        e = e + 1;
        n1 = (j-1)*Nx + i;
        n2 = n1 + 1;
        n3 = n1 + Nx + 1;
        n4 = n1 + Nx;
        IEN(:,e) = [n1; n2; n3; n4];
    end
end

% Plot mesh and natural boundary conditions (if enabled)
plotmesh;
