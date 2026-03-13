function p_elem = cook_compute_pressure_Q1(d, E, nu)
% cook_compute_pressure_Q1  Compute element-averaged pressure for Q1 solution.
%
%   p_elem = cook_compute_pressure_Q1(d, E, nu)
%     d  : displacement vector (size neq = nnp*ndof)
%     E, nu : material parameters (3D, consistent with plane strain)
%
%   Returns a nel x 1 vector of element-averaged pressures p = -K * theta
%   where theta = eps_xx + eps_yy.

include_flags;

% Material parameters
mu     = E/(2*(1+nu));
lambda = E*nu/((1+nu)*(1-2*nu));
Kbulk  = lambda + 2*mu/3;

p_elem = zeros(nel,1);

[w,gp] = gauss(ngp);

for e = 1:nel
    sctr = getsctr(e, IEN);
    ue   = d(sctr);              % 8x1 element displacement vector

    je = IEN(:,e);
    C  = [x(je); y(je)]';        % 4x2 nodal coordinates

    p_sum = 0.0;
    w_sum = 0.0;

    for i = 1:ngp
        for j = 1:ngp
            eta = gp(i);
            psi = gp(j);

            [B, detJ] = BmatElast2D(eta, psi, C);   % 3x8

            eps = B * ue;          % [eps_xx; eps_yy; gamma_xy]
            theta = eps(1) + eps(2);
            p_gp  = -Kbulk * theta;

            wt = w(i) * w(j) * detJ;
            p_sum = p_sum + p_gp * wt;
            w_sum = w_sum + wt;
        end
    end

    p_elem(e) = p_sum / w_sum;
end
