% cook_membrane_Q1_study
% Study of the Cook membrane using standard Q1 plane-strain elements.
% Sweeps over Poisson ratio and mesh refinement, reporting u_y at point C.

clear; close all;

global ff
ff = [];

E        = 250.0;                     % Young's modulus (Pa)
nu_list  = [0.3, 0.499999];           % Poisson ratios
Nel_list = [2, 4, 8, 16, 32];         % elements per edge

UyC_Q1   = zeros(numel(nu_list), numel(Nel_list));
UyC_Q1P0 = zeros(numel(nu_list), numel(Nel_list));

for in = 1:numel(nu_list)
    nu = nu_list(in);
    for im = 1:numel(Nel_list)
        Nel_edge = Nel_list(im);

        fprintf('Running Cook membrane Q1:    nu = %.6f, Nel_edge = %d\n', nu, Nel_edge);
        % Standard displacement-based Q1 element
        do_plots = false;
        UyC_Q1(in, im) = run_cook_case(E, nu, Nel_edge, do_plots);

        fprintf('Running Cook membrane Q1-P0: nu = %.6f, Nel_edge = %d\n', nu, Nel_edge);
        % Mixed Q1-P0 (u-p) element
        UyC_Q1P0(in, im) = run_cook_case_mixed(E, nu, Nel_edge);
    end
end

% Build results table
Nel_col        = Nel_list(:);
Uy_Q1_nu_03    = UyC_Q1(1,:).';
Uy_Q1_nu_inc   = UyC_Q1(2,:).';
Uy_Q1P0_nu_03  = UyC_Q1P0(1,:).';
Uy_Q1P0_nu_inc = UyC_Q1P0(2,:).';

Results = table(Nel_col, Uy_Q1_nu_03, Uy_Q1_nu_inc, ...
                        Uy_Q1P0_nu_03, Uy_Q1P0_nu_inc, ...
    'VariableNames', {'Nel_per_edge', ...
                      'uyC_Q1_nu_03', 'uyC_Q1_nu_0499999', ...
                      'uyC_Q1P0_nu_03', 'uyC_Q1P0_nu_0499999'});

disp('Vertical displacement at point C (u_y(C)) for Cook membrane:');
disp(Results);

% Plot convergence of u_y(C) for both formulations
figure;
plot(Nel_list, UyC_Q1(1,:),   '-o', 'LineWidth', 1.5, 'DisplayName', 'Q1, \nu = 0.3'); hold on;
plot(Nel_list, UyC_Q1(2,:),   '-s', 'LineWidth', 1.5, 'DisplayName', 'Q1, \nu = 0.499999');
plot(Nel_list, UyC_Q1P0(1,:), '--o', 'LineWidth', 1.5, 'DisplayName', 'Q1-P0, \nu = 0.3');
plot(Nel_list, UyC_Q1P0(2,:), '--s', 'LineWidth', 1.5, 'DisplayName', 'Q1-P0, \nu = 0.499999');

xlabel('Elements per edge (Nel)');
ylabel('Vertical displacement at C, u_y(C)');
legend('Location','best');
grid on;

title('Cook membrane: Q1 vs Q1-P0, u_y(C) vs mesh refinement');
