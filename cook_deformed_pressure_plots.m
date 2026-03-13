% % cook_deformed_pressure_plots
% Plot deformed Cook membrane with pressure field for Q1 and Q1-P0
% using a 32x32 mesh and nu = 0.3, 0.499999.

clear; close all;

global ff
ff = [];

E        = 250.0;
nu_list  = [0.3, 0.499999];
Nel_edge = 32;

for in = 1:numel(nu_list)
    nu = nu_list(in);

    %% Standard Q1 element (pressure recovered from volumetric strain)
    include_flags;
    [K,f,d] = preprocessor_cook(E, nu, Nel_edge, false);

    % Assembly
    for e = 1:nel
        [ke, fe] = elast2Delem(e);
        sctr = getsctr(e, IEN);
        K(sctr(:), sctr(:)) = K(sctr(:), sctr(:)) + ke;
        f(sctr(:))          = f(sctr(:)) + fe;
    end

    % Natural BCs and BCs on displacements
    f = point_and_trac(f);

    for n = 1:neq
        if (flags(n) == 2)
            f = f - K(:,n) * e_bc(n);
            K(n,:) = 0.0; K(:,n) = 0.0; K(n,n) = 1.0;
            f(n)   = e_bc(n);
        end
    end

    d = K \ f;

    % Compute element pressures and plot
    p_elem_Q1 = cook_compute_pressure_Q1(d, E, nu);

    figure;
    cook_plot_deformed_pressure(d, p_elem_Q1, ...
        sprintf('Cook membrane Q1, Nel=%d, \\nu=%.6f', Nel_edge, nu));

    %% Mixed Q1-P0 element (pressure DOF per element)
    include_flags;
    [K,f,d] = preprocessor_cook_mixed(E, nu, Nel_edge);

    ndof_u = nnp * ndof;

    for e = 1:nel
        [ke, fe] = elast2Delem_mixed(e);
        sctr_u = getsctr(e, IEN);
        sctr_p = ndof_u + e;
        sctr   = [sctr_u, sctr_p];

        K(sctr, sctr) = K(sctr, sctr) + ke;
        f(sctr)       = f(sctr)       + fe;
    end

    f = point_and_trac(f);

    for n = 1:ndof_u
        if (flags(n) == 2)
            f = f - K(:,n) * e_bc(n);
            K(n,:) = 0.0; K(:,n) = 0.0; K(n,n) = 1.0;
            f(n)   = e_bc(n);
        end
    end

    d = K \ f;

    ud        = d(1:ndof_u);
    p_elem_Q1P0 = d(ndof_u+1 : ndof_u+nel);

    figure;
    cook_plot_deformed_pressure(ud, p_elem_Q1P0, ...
        sprintf('Cook membrane Q1-P0, Nel=%d, \\nu=%.6f', Nel_edge, nu));
end
