%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% 2D Elasticity  (chapter 9)                 %
% Haim Waisman, Columbia University 2008     %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
clear all;       % remove all variables from workspace
close all;       % close all figure windows

global ff        % declare global variable 'ff' (used elsewhere for logging/results)
ff = [];         % initialize global to empty

% include global variables and flags (must set e.g. neq, flags, nel, IEN, e_bc, ...)
include_flags;   % user script/function that defines problem flags and global constants

% Preprocessing: build initial K, f, and d and set up mesh/BCs/materials
[K,f,d] = preprocessor;  
% Expected outputs from preprocessor:
% K  - initialized global stiffness matrix (neq x neq)
% f  - initialized global load vector (neq x 1)
% d  - initial displacement vector (usually zeros) (neq x 1)
% preprocessor typically also defines: nel, IEN, ndof, neq, coords, material props, e_bc, flags

% Assembly over all elements
for e = 1:nel
    % compute element stiffness matrix and element load vector
    [ke, fe] = elast2Delem(e);   
    % get scatter vector: mapping from local DOFs to global DOFs
    [ sctr ] = getsctr(e, IEN);
    % assemble element stiffness into global stiffness matrix
    K(sctr(:), sctr(:)) = K(sctr(:), sctr(:)) + ke;
    % assemble element load into global load vector
    f(sctr(:)) = f(sctr(:)) + fe;    
end

% Compute and assemble nodal boundary force vector and traction contributions
% point_and_trac should add point loads and integrate traction on element edges,
% returning the updated global load vector f.
f = point_and_trac(f);

% Apply essential (Dirichlet) boundary conditions
% Convention used here: flags(n) == 2 means DOF n has a prescribed displacement e_bc(n)
for n = 1:neq
   if (flags(n) == 2)
         % Modify RHS to account for known displacement:
         % move K(:,n)*u_known to RHS so the unknowns remain on left-hand side
         f = f - K(:,n) * e_bc(n);                  
         % Zero row and column of K corresponding to this DOF
         K(n, :) = zeros(1, neq);
         K(:, n) = zeros(neq, 1);
         % Set diagonal to 1 to fix the equation for this DOF
         K(n, n) = 1.0;
         % Set RHS to the prescribed displacement value; solution d(n) = e_bc(n)
         f(n) = e_bc(n);
   end
end

% Solve the linear system for nodal displacements
% After BC modification, solving K*d = f gives displacements where prescribed DOFs
% equal their specified values and other DOFs are solved.
d = K \ f;

% Postprocessor: compute strains/stresses, plot deformed mesh, export results
postprocessor(d);
