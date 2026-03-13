% cook_deformed_pressure_plots_scaled
% Cook membrane study with scaled linear solution for plotting.

clear; close all;

global ff
ff = [];

E        = 250.0;
nu_list  = [0.3, 0.499999];
Nel_edge = 32;
max_disp_target = .2;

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

    p_elem_Q1 = cook_compute_pressure_Q1(d, E, nu);

    max_disp_comp = max(abs(d));
    if max_disp_comp > max_disp_target
        scale_Q1 = max_disp_target / max_disp_comp;
    else
        scale_Q1 = 1.0;
    end

    d_scaled_Q1 = scale_Q1 * d;
    p_scaled_Q1 = scale_Q1 * p_elem_Q1;

    fprintf('Q1: nu = %.6f, max |d| = %.3e, scale = %.3g\n', ...
            nu, max_disp_comp, scale_Q1);

    figure;
    cook_plot_deformed_pressure(d_scaled_Q1, p_scaled_Q1, ...
        sprintf('Cook membrane Q1 (scaled), Nel=%d, \\nu=%.6f, scale=%.3g', ...
                Nel_edge, nu, scale_Q1));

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

    ud           = d(1:ndof_u);
    p_elem_Q1P0 = d(ndof_u+1 : ndof_u+nel);

    max_disp_comp_mixed = max(abs(ud));
    if max_disp_comp_mixed > max_disp_target
        scale_Q1P0 = max_disp_target / max_disp_comp_mixed;
    else
        scale_Q1P0 = 1.0;
    end

    ud_scaled     = scale_Q1P0 * ud;
    p_scaled_Q1P0 = scale_Q1P0 * p_elem_Q1P0;

    fprintf('Q1-P0: nu = %.6f, max |u| = %.3e, scale = %.3g\n', ...
            nu, max_disp_comp_mixed, scale_Q1P0);

    figure;
    cook_plot_deformed_pressure(ud_scaled, p_scaled_Q1P0, ...
        sprintf('Cook membrane Q1-P0 (scaled), Nel=%d, \\nu=%.6f, scale=%.3g', ...
                Nel_edge, nu, scale_Q1P0));
end
