function [ke, fe] = elast2Delem_mixed(e)
% elast2Delem_mixed  Element matrix for mixed Q1-P0 (u-p) Cook membrane.
%
%   [ke, fe] = elast2Delem_mixed(e)
%     returns the element stiffness ke (9x9: 8 disp DOFs + 1 pressure DOF)
%     and element load fe (9x1) for element e.

include_flags;

% Access deviatoric elasticity and bulk modulus
global Cdev Kbulk_global

ke  = zeros(nen*ndof+1);   % 8 u-DOFs + 1 p-DOF
fe  = zeros(nen*ndof+1,1);

% coordinates of element nodes (row vectors x,y)
je = IEN(:,e);
C  = [x(je); y(je)]';

[w,gp] = gauss(ngp);   % Gauss weights and points

% For pressure, use a constant shape function over the element.
% In Voigt form, volumetric strain uses [1 1 0]*eps, so take Np as:
Np_vec = [1; 1; 0];   % 3x1

for i = 1:ngp
    for jg = 1:ngp
        eta = gp(i);
        psi = gp(jg);

        N          = NmatElast2D(eta,psi);       % 2x8 shape function matrix
        [B, detJ]  = BmatElast2D(eta,psi,C);     % 3x8 B-matrix

        dV = w(i)*w(jg)*detJ;

        % u-u deviatoric stiffness contribution
        kuu = B' * Cdev * B * dV;

        % u-p and p-u coupling
        kup = - B' * Np_vec * dV;      % 8x1
        kpu = - Np_vec' * B * dV;      % 1x8

        % p-p block (penalty term)
        kpp = - (1/Kbulk_global) * (Np_vec' * Np_vec) * dV;  % scalar

        % assemble into element matrix (9x9)
        ke(1:nen*ndof, 1:nen*ndof) = ke(1:nen*ndof, 1:nen*ndof) + kuu;
        ke(1:nen*ndof, end)        = ke(1:nen*ndof, end)        + kup;
        ke(end, 1:nen*ndof)        = ke(end, 1:nen*ndof)        + kpu;
        ke(end, end)               = ke(end, end)               + kpp;

        % body forces (only on displacement DOFs; pressure RHS = 0)
        be = N * b(:,e);                   % interpolate body forces
        fe(1:nen*ndof) = fe(1:nen*ndof) + N' * be * dV;
    end
end
