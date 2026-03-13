function cook_show_mesh(Nel_edge)
% cook_show_mesh  Plot the Cook membrane mesh for a given Nel_edge.
%
%   cook_show_mesh(Nel_edge)
%      generates the Q1 mesh, plots element edges and node numbers so you
%      can visually confirm the geometry and element sizes.
%
%   cook_show_mesh()  (no arguments)
%      uses a default Nel_edge = 4.
%
%   This uses a dummy material/nu since we only care about the mesh.

if nargin < 1
	Nel_edge = 4;
end

clearvars -global
include_flags;

E  = 250.0;     % dummy
nu = 0.3;       % dummy

% do_plots = true turns on plot_mesh and node labels in preprocessor_cook
[~,~,~] = preprocessor_cook(E, nu, Nel_edge, true); %#ok<ASGLU>

title(sprintf('Cook membrane mesh, Nel = %d elements per edge', Nel_edge));
axis equal;
