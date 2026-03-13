function cook_plot_deformed_pressure(d, p_elem, plot_title)
% cook_plot_deformed_pressure  Plot deformed Cook membrane colored by pressure.
%
%   cook_plot_deformed_pressure(d, p_elem, plot_title)
%       d          : displacement vector for all nodes (size nnp*ndof)
%       p_elem     : nel x 1 vector of element pressure values
%       plot_title : title string for the figure

include_flags;

% Scale displacements
u = d * fact;

% Deformed nodal coordinates
xnew = zeros(1, nnp);
ynew = zeros(1, nnp);

j = 1;
for i = 1:ndof:nnp*ndof
    xnew(j) = x(j) + u(i);
    ynew(j) = y(j) + u(i+1);
    j = j + 1;
end

% Plot deformed mesh with element-wise pressure as color
hold on;
for e = 1:nel
    nodes = IEN(:,e);
    XX = xnew(nodes);
    YY = ynew(nodes);
    patch(XX, YY, p_elem(e), 'EdgeColor', 'k');
end

axis equal;
xlabel('X'); ylabel('Y');
title(plot_title);
colorbar;
colormap('jet');
end
