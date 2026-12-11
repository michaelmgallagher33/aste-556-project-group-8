classdef fem
    methods (Static)
        function el = get_element(elements, idx)
            % GET_ELEMENT Helper to retrieve an element struct from either a
            % cell array of structs or a legacy struct array.
            if iscell(elements)
                el = elements{idx};
            else
                el = elements(idx);
            end
        end

        %% ===============================================================================
        
        function model = generate_fem_matrices(model)
            % GENERATE_FEM_MATRICES Assembles global M, K, and C matrices, mass properties,
            % natural frequencies, mode shapes, modal participation factors, and element
            % modal strain energy percentages.
            %
            % SYNTAX:
            %   model = fem.generate_fem_matrices(model)
            %
            % INPUTS:
            %   model - Struct containing structural definitions:
            %     .nodes (1xN struct array) with fields:
            %       - id          : String unique node identifier
            %       - x, y        : Node coordinates [m]
            %       - mass        : Point translational mass [kg]
            %       - inertia     : Point rotational mass moment of inertia [kg*m^2]
            %       - constraints : 1x3 binary array [x, y, theta] (1 = fixed, 0 = free)
            %       - k_rot       : Point rotational stiffness [N*m/rad]
            %     .elements (1xM cell array of structs or struct array) with fields:
            %       - id          : String unique element identifier
            %       - type        : String ("beam" or "spring")
            %       - nodes       : 1x2 string array of connecting node IDs
            %       - E           : Young's Modulus [Pa] (beam)
            %       - I           : Area Moment of Inertia [m^4] (beam)
            %       - A           : Cross-sectional Area [m^2] (beam)
            %       - rho         : Mass density per unit length [kg/m] (beam)
            %       - k_spring    : 1x3 local stiffness [ka, ks, kt] [N/m, N/m, N*m/rad] (spring)
            %       - c_damping   : Optional 1x3 array [x_damp, y_damp, theta_damp]
            %                       in local element coordinates that overrides model.z.
            %                       Use [] or omit to use global z; NaN entries also
            %                       fall back to global z.
            %     .z     - Global damping ratio (e.g., 0.01 for 1%, 0.25 for 25%).
            %              Defaults to 0 if omitted or empty.
            %     .f_ref - Optional reference frequency [Hz] for scaling incremental
            %              c_damping overrides. Defaults to the first flexible mode.
            %
            % OUTPUTS:
            %   model - Updated input struct with appended fields (N = num nodes,
            %           M = num elements, n_f = num free DOFs / modes):
            %     .z                         : Applied global damping ratio (scalar)
            %     .mapping                   : 1xN struct array linking node IDs to global DOF indices
            %                                  Fields: .node_id, .global_dofs (1x3 array: [x, y, theta])
            %     .free_dofs                 : Unconstrained global DOF indices (n_f x 1)
            %     .fixed_dofs                : Constrained global DOF indices ((3N - n_f) x 1)
            %     .K                         : Global Stiffness Matrix (3N x 3N) [N/m, N*m/rad]
            %     .M                         : Global Consistent Mass Matrix (3N x 3N) [kg, kg*m^2]
            %     .C                         : Global Damping Matrix (3N x 3N) [N/(m/s), N*m/(rad/s)]
            %     .phi_matrix                : Rigid-body transformation matrix (3N x 3) [X, Y, Z_rot]
            %     .M_total                   : Total system mass [kg]
            %     .I_total                   : Total rotational inertia about CG [kg*m^2]
            %     .CG                        : Center of gravity coordinates [X_cg, Y_cg] (1 x 2) [m]
            %     .fn                        : Natural frequencies of all free-DOF modes (n_f x 1) [Hz]
            %     .modes                     : Mass-normalized mode shapes, 0 at fixed DOFs (3N x n_f)
            %     .participation_factors     : Modal participation factors (n_f x 3) [X, Y, theta]
            %     .effective_mass            : Modal effective mass (n_f x 3) [kg, kg, kg*m^2]
            %     .effective_mass_pct        : Modal effective mass percentages (n_f x 3) [%]
            %     .element_strain_energy_pct : Percent modal strain energy per element (n_f x M) [%]
            %                                  Row m = mode m, Column i = element i
            %                                  (0 for rigid-body modes with fn <= 1e-4 Hz)
            %
            % DEPENDENCIES:
            %   None (Built-in MATLAB functions only)

        % Extract arrays for easier referencing
        nodes = model.nodes;
        elements = model.elements;
        
        num_nodes = length(nodes);
        num_elements = length(elements);
        num_dofs = num_nodes * 3; % 3 DOFs per node in 2D: [x, y, theta]
        
        if isfield(model, 'z') && ~isempty(model.z)
            z_global = model.z;
        else
            z_global = 0;
        end
        
        % 1. Create DOF Mapping and Identify Constrained / Free DOFs
        node_ids = [nodes.id];
        dof_map = struct('node_id', {}, 'global_dofs', {});
        fixed_mask = false(num_dofs, 1);
        
        for i = 1:num_nodes
            dofs = [3*i-2, 3*i-1, 3*i];
            dof_map(i).node_id = nodes(i).id;
            dof_map(i).global_dofs = dofs;
            
            if isfield(nodes(i), 'constraints') && ~isempty(nodes(i).constraints)
                if length(nodes(i).constraints) ~= 3
                    error('Node "%s" constraints must be a 1x3 vector [x, y, theta].', nodes(i).id);
                end
                fixed_mask(dofs) = logical(nodes(i).constraints(:));
            end
        end
        
        free_dofs = find(~fixed_mask);
        fixed_dofs = find(fixed_mask);
        
        if isempty(free_dofs)
            error('All degrees of freedom are constrained. At least one free DOF is required.');
        end
        
        model.mapping = dof_map;
        
        % 2. Initialize Global Matrices and Element Caches (for damping & strain energy)
        K_global = zeros(num_dofs, num_dofs);
        M_global = zeros(num_dofs, num_dofs);
        
        el_k_local = cell(1, num_elements);
        el_K_global = cell(1, num_elements);
        el_T = cell(1, num_elements);
        el_dofs = cell(1, num_elements);
        
        % 3. Assemble Element Matrices
        for i = 1:num_elements
            el = fem.get_element(elements, i);
            
            % Find indices for connecting nodes
            n1_idx = find(node_ids == el.nodes(1));
            n2_idx = find(node_ids == el.nodes(2));
    
            n1 = nodes(n1_idx);
            n2 = nodes(n2_idx);
    
            % Element Geometry & Transformation
            dx = n2.x - n1.x;
            dy = n2.y - n1.y;
            L = sqrt(dx^2 + dy^2);
            
            if L > 1e-12
                c = dx / L;
                s = dy / L;
            else
                c = 1; s = 0; % Fallback for coincident nodes if they exist
            end
            
            T = [ c,  s,  0,  0,  0,  0;
                 -s,  c,  0,  0,  0,  0;
                  0,  0,  1,  0,  0,  0;
                  0,  0,  0,  c,  s,  0;
                  0,  0,  0, -s,  c,  0;
                  0,  0,  0,  0,  0,  1 ];
        
            if el.type == "beam"
                % Local Stiffness Matrix
                E = el.E; I = el.I; A = el.A;
                k_local = [ E*A/L, 0,          0,         -E*A/L, 0,          0;
                    0,     12*E*I/L^3, 6*E*I/L^2, 0,     -12*E*I/L^3, 6*E*I/L^2;
                    0,     6*E*I/L^2,  4*E*I/L,   0,     -6*E*I/L^2,  2*E*I/L;
                    -E*A/L, 0,          0,          E*A/L, 0,          0;
                    0,    -12*E*I/L^3,-6*E*I/L^2, 0,      12*E*I/L^3,-6*E*I/L^2;
                    0,     6*E*I/L^2,  2*E*I/L,   0,     -6*E*I/L^2,  4*E*I/L ];
        
                % Local Consistent Mass Matrix
                rho = el.rho;
                m_local = (rho*L / 420) * ...
                    [ 140, 0,      0,       70,  0,      0;
                    0,   156,    22*L,    0,   54,    -13*L;
                    0,   22*L,   4*L^2,   0,   13*L,  -3*L^2;
                    70,  0,      0,       140, 0,      0;
                    0,   54,     13*L,    0,   156,   -22*L;
                    0,  -13*L,  -3*L^2,   0,  -22*L,   4*L^2 ];
                    
            elseif el.type == "spring"
                % Local Stiffness Matrix (Uncoupled Axial, Shear, Torsion)
                ka = el.k_spring(1);
                ks = el.k_spring(2);
                kt = el.k_spring(3);
                
                k_local = [ ka,  0,  0, -ka,  0,  0;
                             0, ks,  0,   0,-ks,  0;
                             0,  0, kt,   0,  0,-kt;
                           -ka,  0,  0,  ka,  0,  0;
                             0,-ks,  0,   0, ks,  0;
                             0,  0,-kt,   0,  0, kt ];
                
                % Springs are considered massless elements
                m_local = zeros(6,6);
            else
                error('Unknown element type "%s" for element "%s". Use "beam" or "spring".', el.type, el.id);
            end
    
            % Transform to Global Frame
            K_e = T' * k_local * T;
            M_e = T' * m_local * T;
    
            % Identify Global DOFs for Assembly
            dofs = [dof_map(n1_idx).global_dofs, dof_map(n2_idx).global_dofs];
            
            % Cache element stiffness, transform, and DOFs for damping & strain energy
            el_k_local{i} = k_local;
            el_K_global{i} = K_e;
            el_T{i} = T;
            el_dofs{i} = dofs;
    
            % Add to Global Matrices
            K_global(dofs, dofs) = K_global(dofs, dofs) + K_e;
            M_global(dofs, dofs) = M_global(dofs, dofs) + M_e;
        end
        
        % 4. Add Nodal Point Masses, Inertias, and Stiffness
        for i = 1:num_nodes
            dofs = dof_map(i).global_dofs;
        
            % Translational Mass
            M_global(dofs(1), dofs(1)) = M_global(dofs(1), dofs(1)) + nodes(i).mass;
            M_global(dofs(2), dofs(2)) = M_global(dofs(2), dofs(2)) + nodes(i).mass;
        
            % Rotational Inertia and Stiffness
            M_global(dofs(3), dofs(3)) = M_global(dofs(3), dofs(3)) + nodes(i).inertia;
            K_global(dofs(3), dofs(3)) = K_global(dofs(3), dofs(3)) + nodes(i).k_rot;
        end
        
        % Enforce exact numerical symmetry on full matrices
        K_global = 0.5 * (K_global + K_global');
        M_global = 0.5 * (M_global + M_global');
        
        % 5. Build Rigid Body Transformation Matrix and Mass Properties
        phi_matrix = zeros(num_dofs, 3);
        for i = 1:num_nodes
            dofs = dof_map(i).global_dofs;
            x = nodes(i).x;
            y = nodes(i).y;
            
            % Rigid body displacement mappings for [X_trans, Y_trans, Z_rot]
            phi_matrix(dofs(1), :) = [1, 0, -y];
            phi_matrix(dofs(2), :) = [0, 1,  x];
            phi_matrix(dofs(3), :) = [0, 0,  1];
        end
        
        % Compute Rigid Body Mass Matrix to extract properties
        M_rb = phi_matrix' * M_global * phi_matrix; 
        
        M_total = M_rb(1, 1); 
        if M_total > 1e-12
            X_cg = M_rb(2, 3) / M_total;
            Y_cg = -M_rb(1, 3) / M_total;
        else
            X_cg = 0;
            Y_cg = 0;
        end
        
        % Total Inertia about the CG using the Parallel Axis Theorem
        I_total = M_rb(3, 3) - M_total * (X_cg^2 + Y_cg^2);
        
        % 6. Calculate Natural Frequencies and Mode Shapes (Reduced to Free DOFs)
        K_ff = K_global(free_dofs, free_dofs);
        M_ff = M_global(free_dofs, free_dofs);
        
        [V_f, D_f] = eig(K_ff, M_ff);
        
        % Explicitly Mass-Normalize the eigenvectors on the free DOFs
        m_modal = real(diag(V_f' * M_ff * V_f));
        V_f_norm = V_f * diag(1 ./ sqrt(m_modal));
    
        evals = real(diag(D_f));
        evals(abs(evals) < 1e-10) = 0; 
    
        omega = sqrt(abs(evals));
        fn_all = omega / (2 * pi);
    
        [fn_sorted, sort_idx] = sort(fn_all);
        V_f_sorted = V_f_norm(:, sort_idx);
        
        % Expand mode shapes back to full DOF space (0 at fixed DOFs)
        modes_sorted = zeros(num_dofs, length(free_dofs));
        modes_sorted(free_dofs, :) = V_f_sorted;
        
        % 7. Assemble Global Damping Matrix (C)
        %    Baseline: Exact modal damping (z_global across all flexible modes on free DOFs)
        %    Overrides: Incremental local stiffness-proportional damping for elements
        %               that explicitly define c_damping
        omega_sorted = fn_sorted * 2 * pi;
        omega_modal_damp = omega_sorted;
        omega_modal_damp(fn_sorted <= 1e-4) = 0; % Keep rigid-body modes undamped
        
        % C_ff_base = M_ff * V_f * diag(2 * z_global * omega_i) * V_f' * M_ff
        M_f_Phi = M_ff * V_f_sorted;
        C_global = zeros(num_dofs, num_dofs);
        C_global(free_dofs, free_dofs) = M_f_Phi * diag(2 * z_global * omega_modal_damp) * M_f_Phi';
        
        % Reference frequency for incremental element damping overrides
        if isfield(model, 'f_ref') && ~isempty(model.f_ref) && model.f_ref > 0
            omega_ref = model.f_ref * 2 * pi;
        else
            flex_fn = fn_sorted(fn_sorted > 1e-4);
            if ~isempty(flex_fn)
                omega_ref = flex_fn(1) * 2 * pi;
            else
                omega_ref = max(omega_sorted);
            end
        end
        
        % Add incremental damping only for elements with a c_damping override
        if omega_ref > 1e-12
            for i = 1:num_elements
                el = fem.get_element(elements, i);
                
                if isfield(el, 'c_damping') && ~isempty(el.c_damping)
                    z_el = el.c_damping;
                    if length(z_el) ~= 3
                        error('Element "%s" c_damping must be a 1x3 vector [x_damp, y_damp, theta_damp].', el.id);
                    end
                    % Fall back to global z for any NaN entries
                    z_el(isnan(z_el)) = z_global;
                    
                    % Incremental damping relative to the modal baseline
                    delta_z = z_el - z_global;
                    if any(abs(delta_z) > 1e-12)
                        beta_delta = (2 .* delta_z) ./ omega_ref;
                        B_mat = diag([beta_delta, beta_delta]);
                        
                        % Symmetric real local incremental damping (handles +/- delta_z)
                        delta_c_local = 0.5 * (B_mat * el_k_local{i} + el_k_local{i} * B_mat);
                        delta_C_e = el_T{i}' * delta_c_local * el_T{i};
                        
                        dofs = el_dofs{i};
                        C_global(dofs, dofs) = C_global(dofs, dofs) + delta_C_e;
                    end
                end
            end
        end
        
        % Enforce exact numerical symmetry
        C_global = 0.5 * (C_global + C_global');
        
        % 8. Calculate Modal Participation and Effective Mass
        % L = Phi_norm^T * M * Phi_rb (fixed DOFs have 0 in modes_sorted)
        participation_factors = modes_sorted' * M_global * phi_matrix; 
        effective_mass = participation_factors.^2;
        
        % Percentages (Handling zero-mass directions safely)
        M_rb_diag = diag(M_rb)';
        M_rb_diag(M_rb_diag < 1e-12) = 1; 
        effective_mass_pct = (effective_mass ./ M_rb_diag) * 100;
        
        % 9. Calculate Percent Modal Strain Energy per Element
        %    Total modal energy for mass-normalized modes: 0.5 * (2*pi*fn)^2
        num_modes = length(fn_sorted);
        total_modal_energy = 0.5 * (omega_sorted).^2;
        valid_modes = fn_sorted > 1e-4; % Exclude rigid-body modes (avoid 0/0)
        
        element_strain_energy_pct = zeros(num_modes, num_elements);
        if any(valid_modes)
            for i = 1:num_elements
                dofs = el_dofs{i};
                K_e = el_K_global{i};
                phi_e = modes_sorted(dofs, valid_modes); % 6 x num_valid_modes
                
                % Vectorized 0.5 * phi_e' * K_e * phi_e across all valid modes
                el_energy = 0.5 * real(sum(phi_e .* (K_e * phi_e), 1))';
                element_strain_energy_pct(valid_modes, i) = ...
                    100 * (el_energy ./ total_modal_energy(valid_modes));
            end
        end
    
        % 10. Pack outputs back into the struct
        model.z = z_global;
        model.free_dofs = free_dofs;
        model.fixed_dofs = fixed_dofs;
        model.K = K_global;
        model.M = M_global;
        model.C = C_global;
        model.phi_matrix = phi_matrix;
        model.M_total = M_total;
        model.I_total = I_total;
        model.CG = [X_cg, Y_cg];
        model.fn = fn_sorted;
        model.modes = modes_sorted;
        model.participation_factors = participation_factors;
        model.effective_mass = effective_mass;
        model.effective_mass_pct = effective_mass_pct;
        model.element_strain_energy_pct = element_strain_energy_pct;
        end
    
    %% ===============================================================================

        function [X_rms, X, V, x_end] = calculate_rms(model, options, x0)
            % CALCULATE_PLOT_RMS Simulates time-domain dynamic response on free DOFs
            % using MATLAB's lsim state-space solver with optional initial state.
            %
            % SYNTAX:
            %   [X_rms, X] = fem.calculate_rms(model, options)
            %   [X_rms, X] = fem.calculate_rms(model, options, x0)
            %   [X_rms, X, V, x_end] = fem.calculate_rms(model, options, x0)
            %
            % INPUTS:
            %   model   - Struct containing assembled system matrices and mapping:
            %             .M       : Mass matrix (n_dof x n_dof)
            %             .K       : Stiffness matrix (n_dof x n_dof)
            %             .C       : Damping matrix (n_dof x n_dof)
            %             .mapping : DOF mapping struct array
            %   options - Dynamic simulation setup struct:
            %             .t      : Time vector [s]
            %             .forces : Struct array of forces with fields:
            %                       - node_id : String node ID target
            %                       - dof     : Direction string ("x", "y", "theta")
            %                       - profile : Time history force vector (1 x length(t))
            %
            % OUTPUTS:
            %   X_rms - RMS displacement vector for all global DOFs (n_dof x 1)
            %   X     - Time-history displacement matrix (n_dof x length(t))
            %
            % Optional Outputs:
            %   V     : [n_dof x N] Full-DOF velocity time history (allocated only if nargout >= 3).
            %   x_end : [2*n_dof x 1] Final full-DOF state [X(:, end); V(:, end)] (nargout >= 4).
            %
            % DEPENDENCIES:
            %   Control System Toolbox (ss, lsim)
            
            % Extract matrices and parameters
            M = model.M;
            K = model.K;
            C = model.C;
            mapping = model.mapping;

            t = options.t(:)';
            if length(t) < 2
                error('options.t must contain at least two time points.');
            end

            n_dof = size(M, 1);

            if isfield(model, 'free_dofs') && ~isempty(model.free_dofs)
                free_dofs = model.free_dofs(:);
            else
                free_dofs = (1:n_dof)';
            end
            n_f = length(free_dofs);

            % Parse, validate, and reduce optional initial state
            if nargin < 3
                x0 = [];
            end
            y0 = fem.reduce_initial_state(model, x0);

            % Build Full Force Matrix
            n_t = length(t);
            F_matrix = zeros(n_dof, n_t);
            if isfield(options, 'forces') && ~isempty(options.forces)
                for i = 1:length(options.forces)
                    f = options.forces(i);

                    node_idx = find([mapping.node_id] == f.node_id);
                    if isempty(node_idx)
                        error('Node ID %s not found in mapping.', f.node_id);
                    end

                    node_dofs = mapping(node_idx).global_dofs;

                    if strcmpi(f.dof, 'x')
                        g_dof = node_dofs(1);
                    elseif strcmpi(f.dof, 'y')
                        g_dof = node_dofs(2);
                    elseif strcmpi(f.dof, 'theta')
                        g_dof = node_dofs(3);
                    else
                        error('Invalid DOF type. Use ''x'', ''y'', or ''theta''.');
                    end

                    F_matrix(g_dof, :) = F_matrix(g_dof, :) + f.profile(:)';
                end
            end

            % Reduce system matrices and forcing to free DOFs
            M_f = M(free_dofs, free_dofs);
            K_f = K(free_dofs, free_dofs);
            C_f = C(free_dofs, free_dofs);
            F_f = F_matrix(free_dofs, :);

            % Convert reduced system to State-Space Formulation outputting full state [q_f; q_f_dot]
            A = [zeros(n_f), eye(n_f);
                -M_f \ K_f, -M_f \ C_f];
            B = [zeros(n_f);
                M_f \ eye(n_f)];
            C_ss = eye(2 * n_f);
            D_ss = zeros(2 * n_f, n_f);

            sys = ss(A, B, C_ss, D_ss);

            % Offset time vector locally for solver numerical conditioning without mutating options.t
            t_local = t - t(1);

            % Simulate full reduced state trajectory [q_f, q_f_dot] directly
            Y_f = lsim(sys, F_f', t_local, y0);

            % Expand displacements back to full DOF space (0 on fixed DOFs)
            X = zeros(n_dof, n_t);
            X(free_dofs, :) = Y_f(:, 1:n_f)';

            % Calculate RMS response
            X_rms = sqrt(mean(X.^2, 2));

            % Conditionally expand velocities (conserve memory for legacy callers)
            if nargout >= 3
                V = zeros(n_dof, n_t);
                V(free_dofs, :) = Y_f(:, (n_f + 1):(2 * n_f))';
            end

            % Conditionally assemble final full-DOF state vector [q_end; q_dot_end]
            if nargout >= 4
                x_end = [X(:, end); V(:, end)];
            end
        end

        %% ===============================================================================

        function combined_model = merge_fem_models(varargin)
            % MERGE_FEM_MODELS Combines multiple sub-structure models based on spatial
            % node coordinates within a 1e-6 tolerance.
            %
            % SYNTAX:
            %   combined_model = fem.merge_fem_models(model_1, model_2, ...)
            %
            % INPUTS:
            %   varargin - Variable number of model structs to combine.
            %
            % BEHAVIOR & CONSTRAINTS:
            %   - Coincident nodes within 1e-6 m are merged.
            %   - Node IDs are joined with "-" if differing; duplicates retained once.
            %   - Node properties default to primary; warnings issued on mismatch.
            %   - Constraints combine using logical OR (most restrictive state).
            %   - Element IDs prepend parent variable name prefix formatted as "Name - ID".
            %
            % OUTPUTS:
            %   combined_model - Merged struct containing consolidated nodes, elements,
            %                    and re-generated global K, M, and mapping matrices.
            %
            % DEPENDENCIES:
            %   fem.generate_fem_matrices
            
            tol = 1e-6;
            merged_nodes = [];
            merged_elements = {}; % Cell array allows heterogeneous element structs
            merged_z = [];
            
            map_old_id = cell(1, nargin);
            map_new_idx = cell(1, nargin);
            
            for i = 1:nargin
                mdl = varargin{i};
                
                % Reconcile global damping factor z across models
                if isfield(mdl, 'z') && ~isempty(mdl.z)
                    if isempty(merged_z)
                        merged_z = mdl.z;
                    elseif abs(merged_z - mdl.z) > tol
                        warning('Global damping z mismatch between models. Keeping primary z: %f', merged_z);
                    end
                end
                
                map_old_id{i} = strings(1, length(mdl.nodes));
                map_new_idx{i} = zeros(1, length(mdl.nodes));
                
                %% 1. Process and Merge Nodes
                for j = 1:length(mdl.nodes)
                    cn = mdl.nodes(j);
                    match_found = false;
                    
                    for k = 1:length(merged_nodes)
                        dx = merged_nodes(k).x - cn.x;
                        dy = merged_nodes(k).y - cn.y;
                        
                        if sqrt(dx^2 + dy^2) <= tol
                            match_found = true;
                            
                            if abs(merged_nodes(k).mass - cn.mass) > tol
                                warning('Mass mismatch at merged node %s. Keeping primary mass: %f', merged_nodes(k).id, merged_nodes(k).mass);
                            end
                            if abs(merged_nodes(k).inertia - cn.inertia) > tol
                                warning('Inertia mismatch at merged node %s. Keeping primary inertia: %f', merged_nodes(k).id, merged_nodes(k).inertia);
                            end
                            
                            merged_nodes(k).constraints = merged_nodes(k).constraints | cn.constraints;
                            
                            if merged_nodes(k).id ~= cn.id
                                if ~contains(merged_nodes(k).id, cn.id)
                                    merged_nodes(k).id = merged_nodes(k).id + "-" + cn.id;
                                end
                            end
                            
                            map_old_id{i}(j) = cn.id;
                            map_new_idx{i}(j) = k;
                            break;
                        end
                    end
                    
                    if ~match_found
                        if isempty(merged_nodes)
                            merged_nodes = cn;
                        else
                            merged_nodes(end+1) = cn;
                        end
                        map_old_id{i}(j) = cn.id;
                        map_new_idx{i}(j) = length(merged_nodes);
                    end
                end
            end
            
            %% 2. Process Elements and Remap to Merged Nodes
            for i = 1:nargin
                mdl = varargin{i};
                
                parent_name = inputname(i);
                if isempty(parent_name)
                    parent_name = "Model " + i; 
                end
                parent_name = strrep(string(parent_name), "_", " ");
                
                for j = 1:length(mdl.elements)
                    ce = fem.get_element(mdl.elements, j);
                    
                    ce.id = parent_name + " - " + ce.id;
                    
                    n1_old_idx = find(map_old_id{i} == ce.nodes(1));
                    new_n1_id = merged_nodes(map_new_idx{i}(n1_old_idx)).id;
                    
                    n2_old_idx = find(map_old_id{i} == ce.nodes(2));
                    new_n2_id = merged_nodes(map_new_idx{i}(n2_old_idx)).id;
                    
                    ce.nodes = [new_n1_id, new_n2_id];
                    
                    merged_elements{end+1} = ce; %#ok<AGROW>
                end
            end
            
            %% 3. Package and Generate Global Matrices
            combined_model.nodes = merged_nodes;
            combined_model.elements = merged_elements;
            if ~isempty(merged_z)
                combined_model.z = merged_z;
            end
            
            combined_model = fem.generate_fem_matrices(combined_model);
        end
        
        %% =============================================================================== 
        function [Fx, Fy, M_theta, end_state, dist_6dof] = generate_rwa_disturbance(t, rpm_start, rpm_end, unbalance, rotor_inertia, init_state)
        % GENERATE_RWA_DISTURBANCE Generates phase-continuous time-domain force and
        % torque profiles for a Reaction Wheel Assembly (RWA) using the 6-DOF static
        % and dynamic unbalance formulation.
        %
        % SYNTAX:
        %   [Fx, Fy, M_theta] = fem.generate_rwa_disturbance(t, rpm_start, rpm_end, unbalance, rotor_inertia)
        %   [Fx, Fy, M_theta, end_state] = fem.generate_rwa_disturbance(t, rpm_start, rpm_end, unbalance, rotor_inertia, init_state)
        %   [Fx, Fy, M_theta, end_state, dist_6dof] = fem.generate_rwa_disturbance(...)
        %
        % INPUTS:
        %   t             - Linearly spaced time vector [s] (supports t(1) >= 0)
        %   rpm_start     - Starting angular velocity [RPM] at t(1)
        %   rpm_end       - Ending angular velocity [RPM] at t(end)
        %   unbalance     - Either a scalar static unbalance U_s [kg*m] (legacy), or
        %                   a struct with fields:
        %                     .U_s   - Static unbalance m*r_s [kg*m] (required)
        %                     .U_d   - Dynamic unbalance [kg*m^2] (default: 0)
        %                     .d_z   - Axial mounting offset [m] (default: 0)
        %                     .phi_s - Static unbalance phase [rad] (default: 0)
        %                     .phi_d - Dynamic unbalance phase [rad] (default: 0)
        %   rotor_inertia - Rotor polar moment of inertia [kg*m^2]
        %   init_state    - (Optional) Struct with field 'phase' [rad], a scalar
        %                   initial phase [rad], or []/omitted (defaults to 0 rad).
        %
        % OUTPUTS:
        %   Fx        - Radial disturbance force along X [N] (1 x length(t))
        %   Fy        - Radial disturbance force along Y [N] (1 x length(t))
        %   M_theta   - Combined rotational disturbance Mx + Mz [N*m] (1 x length(t))
        %               (reduces to spin-axis reaction torque Mz when U_d = 0, d_z = 0)
        %   end_state - (Optional) Struct with fields 'phase' (mod 2*pi [rad]) and
        %               'rpm' (rpm_end) for phase-continuous batch handoff.
        %   dist_6dof - (Optional) Struct containing the full 6-DOF interface vector:
        %               Fx, Fy, Fz [N] and Mx, My, Mz [N*m].
    
        % Parse unbalance parameters (struct or legacy scalar)
            if isstruct(unbalance)
                if ~isfield(unbalance, 'U_s') || ~isnumeric(unbalance.U_s) || ~isscalar(unbalance.U_s) || ~isfinite(unbalance.U_s)
                    error('fem:InvalidUnbalance', 'unbalance struct must contain a finite numeric scalar field ''U_s''.');
                end
                U_s = double(unbalance.U_s);

                opt_fields = {'U_d', 'd_z', 'phi_s', 'phi_d'};
                opt_vals   = zeros(1, numel(opt_fields));
                for k = 1:numel(opt_fields)
                    fname = opt_fields{k};
                    if isfield(unbalance, fname) && ~isempty(unbalance.(fname))
                        val = unbalance.(fname);
                        if ~isnumeric(val) || ~isscalar(val) || ~isfinite(val)
                            error('fem:InvalidUnbalance', 'unbalance.%s must be a finite numeric scalar.', fname);
                        end
                        opt_vals(k) = double(val);
                    end
                end
                U_d   = opt_vals(1);
                d_z   = opt_vals(2);
                phi_s = opt_vals(3);
                phi_d = opt_vals(4);
            elseif isnumeric(unbalance) && isscalar(unbalance) && isfinite(unbalance)
                U_s   = double(unbalance);
                U_d   = 0.0;
                d_z   = 0.0;
                phi_s = 0.0;
                phi_d = 0.0;
            else
                error('fem:InvalidUnbalance', ...
                    'unbalance must be a finite numeric scalar U_s or a struct with field ''U_s''.');
            end

            % Parse optional initial phase state
            if nargin < 6 || isempty(init_state)
                theta0 = 0;
            elseif isstruct(init_state)
                if isfield(init_state, 'phase') && ~isempty(init_state.phase)
                    if ~isnumeric(init_state.phase) || ~isscalar(init_state.phase) || ~isfinite(init_state.phase)
                        error('fem:InvalidInitState', 'init_state.phase must be a finite numeric scalar.');
                    end
                    theta0 = double(init_state.phase);
                else
                    theta0 = 0;
                end
            elseif isnumeric(init_state) && isscalar(init_state)
                if ~isfinite(init_state)
                    error('fem:InvalidInitState', 'Scalar init_state phase must be finite.');
                end
                theta0 = double(init_state);
            else
                error('fem:InvalidInitState', ...
                    'init_state must be empty, a finite scalar phase (rad), or a struct containing a ''phase'' field.');
            end

            % Compute elapsed batch time so sweep rate and phase depend on batch duration
            t_elapsed = t - t(1);
            t_total   = t_elapsed(end);

            omega_start = rpm_start * (pi / 30);
            omega_end   = rpm_end   * (pi / 30);

            if abs(t_total) > 0
                alpha = (omega_end - omega_start) / t_total;
            else
                alpha = 0;
            end

            omega    = omega_start + alpha .* t_elapsed;
            omega_sq = omega.^2;

            % Instantaneous rotor angle starting at theta(t(1)) = theta0
            theta_rot = theta0 + omega_start .* t_elapsed + 0.5 * alpha .* (t_elapsed.^2);
            theta_s   = theta_rot + phi_s;
            theta_d   = theta_rot + phi_d;

            % 6-DOF interface disturbance equations (static + dynamic + axial-offset)
            Fx = omega_sq .* (U_s .* cos(theta_s));
            Fy = omega_sq .* (U_s .* sin(theta_s));
            Fz = zeros(size(t));

            Mx = omega_sq .* (U_d .* cos(theta_d) - d_z .* U_s .* sin(theta_s));
            My = omega_sq .* (U_d .* sin(theta_d) + d_z .* U_s .* cos(theta_s));
            Mz = (rotor_inertia * alpha) .* ones(size(t));

            % Combined rotational output for 2D FEM (equals Mz when U_d = 0, d_z = 0)
            M_theta = Mx + Mz;

            % Optional batch handoff state (phase wrapped mod 2*pi for long-run precision)
            if nargout >= 4
                end_state = struct( ...
                    'phase', mod(theta_rot(end), 2 * pi), ...
                    'rpm',   rpm_end);
            end

            % Optional full 6-DOF breakdown
            if nargout >= 5
                dist_6dof = struct( ...
                    'Fx', Fx, 'Fy', Fy, 'Fz', Fz, ...
                    'Mx', Mx, 'My', My, 'Mz', Mz);
            end
        end

        %% =============================================================================== 
        function [error_total, components] = calculate_optical_pointing_error(model, X, optical_nodes)
            % CALCULATE_OPTICAL_POINTING_ERROR Converts raw global DOF time-history
            % response into the optical pointing error metric (radians).
            %
            % SYNTAX:
            %   [pointing_error, components] = calculate_optical_pointing_error(model, X, optical_nodes)
            %
            % INPUTS:
            %   model         - Struct containing assembled system matrices and mapping:
            %                   .mapping : DOF mapping struct array linking node IDs
            %                              to global matrix indices [x, y, theta].
            %   X             - Time-history displacement matrix (n_dof x length(t))
            %                   outputted by the dynamic simulation.
            %   optical_nodes - Struct defining the relevant optical node IDs:
            %                   .sm_id  : String ID of the Secondary Mirror node
            %                   .pm_ids : 1D Cell Array of String IDs for Primary Mirror nodes
            %
            % OUTPUTS:
            %   pointing_error - Maximum total pointing error over time across all PM paths (1 x length(t))
            %   components     - Struct containing the individual pointing errors:
            %                    .sm    : Error contribution from the SM (1 x length(t))
            %                    .pms   : Error contributions from each PM (num_pms x length(t))
            %                    .total : Total error for each PM/SM path (num_pms x length(t))
            %
            % DEPENDENCIES:
            %   None

            % Extract the mapping dictionary
            mapping = model.mapping;
            nodes = model.nodes;
            all_map_ids = string({mapping.node_id});
            all_node_ids = string({nodes.id});

            function dofs = get_node_dofs(target_id)
                target_str = string(target_id);
                is_match = strcmp(all_map_ids, target_str);

                if ~any(is_match)
                    error('OpticalNode:NotFound', ...
                        'The optical node "%s" was not found in the model mapping. Please check for typos.', target_str);
                end

                matched_node = mapping(is_match);
                dofs = matched_node(1).global_dofs;
            end

            function x_pos = get_node_x(target_id)
                target_str = string(target_id);
                is_match = strcmp(all_node_ids, target_str);

                if ~any(is_match)
                    error('OpticalNode:NotFound', ...
                        'The optical node "%s" was not found in model.nodes. Please check for typos.', target_str);
                end

                matched_node = nodes(is_match);
                x_pos = matched_node(1).x;
            end

            % Secondary mirror pointing error (from rotational DOF)
            sm_dofs = get_node_dofs(optical_nodes.sm_id);
            theta_sm = X(sm_dofs(3), :);
            error_sm = 17 * theta_sm;

            % Primary mirror pointing error (linear least-squares slope of y-displacements)
            num_pms = length(optical_nodes.pm_ids);
            num_time_steps = size(X, 2);

            pm_x = zeros(num_pms, 1);
            y_pms = zeros(num_pms, num_time_steps);
            theta_pms = zeros(num_pms, num_time_steps);

            for i = 1:num_pms
                pm_id = optical_nodes.pm_ids{i};
                pm_dofs = get_node_dofs(pm_id);
                pm_x(i) = get_node_x(pm_id);
                y_pms(i, :) = X(pm_dofs(2), :);
                theta_pms(i, :) = X(pm_dofs(3), :);
            end

            x_centered = pm_x - mean(pm_x);
            denom = sum(x_centered.^2);

            if num_pms >= 2 && denom > 1e-12
                y_centered = y_pms - mean(y_pms, 1);
                pm_slope = (x_centered' * y_centered) / denom;
                theta_pm = atan(pm_slope);
            else
                warning('OpticalNode:SingleOrCollinearPM', ...
                    'Primary mirror requires at least 2 nodes with distinct x-coordinates for linear slope fitting. Falling back to nodal theta.');
                theta_pm = mean(theta_pms, 1);
            end

            error_pm = 2 * theta_pm;
            error_total_rad = abs(error_pm) + abs(error_sm);

            % Convert output to arc-seconds (1 rad = (180/pi)*3600 arc-sec)
            rad_to_arcsec = (180 / pi) * 3600;

            components.sm = error_sm * rad_to_arcsec;
            components.pm = error_pm * rad_to_arcsec;
            components.pms = components.pm; % Retained for backwards compatibility
            components.total = error_total_rad * rad_to_arcsec;

            error_total = components.total;
        end

        %% =============================================================================== 
        function SS_Model = build_state_space(model, disturbance_input, output_node)
            % BUILD_STATE_SPACE Constructs the continuous-time state-space matrices
            % (A, B, C, D) for a single disturbance node (one or more DOFs) and a
            % single output node (one or more DOFs).
            %
            % SYNTAX:
            %   SS_Model = build_state_space(model, disturbance_input, output_node)
            %
            % INPUTS:
            %   model             - System model struct populated by generate_fem_matrices
            %                       (must contain .M, .K, .C, .mapping, and .free_dofs)
            %   disturbance_input - Disturbance node specification in any of these forms:
            %                       * Node ID (String/Char) -> defaults to ["x", "y", "theta"]
            %                       * Scalar struct with .node_id and optional .dof
            %                         (e.g., "x", ["x", "y"], or {'x', 'y', 'theta'})
            %                       * Options struct with .forces entries all sharing one .node_id
            %   output_node       - Output node specification in either of these forms:
            %                       * Node ID (String/Char) -> defaults to ["x", "y", "theta"]
            %                       * Scalar struct with .node_id and optional .dof
            %                         (e.g., "theta", ["x", "y"], or {'x', 'y', 'theta'})
            %
            % OUTPUTS:
            %   SS_Model          - Struct containing continuous-time state-space matrices
            %                       Fields: .A, .B, .C, .D, .input_names, .output_names

            if ~isfield(model, 'M') || ~isfield(model, 'K') || ~isfield(model, 'C')
                error('Model must contain .M, .K, and .C matrices generated by generate_fem_matrices.');
            end

            % Total number of global degrees of freedom
            n_full = size(model.M, 1);

            if isfield(model, 'free_dofs') && ~isempty(model.free_dofs)
                free_dofs = model.free_dofs;
            else
                free_dofs = (1:n_full)';
            end

            % Reduce global mass, stiffness, and pre-assembled damping matrices to free DOFs
            M_f = model.M(free_dofs, free_dofs);
            K_f = model.K(free_dofs, free_dofs);
            C_damp_f = model.C(free_dofs, free_dofs);
            n = length(free_dofs);

            % State transition matrix A (2*n_free x 2*n_free)
            A = [zeros(n, n), eye(n);
                -M_f \ K_f, -M_f \ C_damp_f];

            map_ids = strtrim(string({model.mapping.node_id}));

            % --- Parse single disturbance node (1 to 3 DOFs) ---
            [in_node_id, in_dof_names] = fem.parse_node_spec(disturbance_input, 'disturbance_input');
            [in_dof_indices, in_dof_names] = fem.resolve_node_dofs(model.mapping, map_ids, in_node_id, in_dof_names, 'Disturbance input');

            % Input matrix B (2*n_free x n_in)
            num_inputs = length(in_dof_indices);
            F_mat = zeros(n_full, num_inputs);
            for i = 1:num_inputs
                F_mat(in_dof_indices(i), i) = 1;
            end
            B = [zeros(n, num_inputs);
                M_f \ F_mat(free_dofs, :)];

            % --- Parse single output node (1 to 3 DOFs) ---
            [out_node_id, out_dof_names] = fem.parse_node_spec(output_node, 'output_node');
            [out_dof_indices, out_dof_names] = fem.resolve_node_dofs(model.mapping, map_ids, out_node_id, out_dof_names, 'Output');

            % Output matrix C (n_out x 2*n_free) and feedthrough matrix D (n_out x n_in)
            num_outputs = length(out_dof_indices);
            C_disp_full = zeros(num_outputs, n_full);
            for k = 1:num_outputs
                C_disp_full(k, out_dof_indices(k)) = 1;
            end
            C = [C_disp_full(:, free_dofs), zeros(num_outputs, n)];
            D = zeros(num_outputs, num_inputs);

            % Package matrices and channel labels into a single output struct
            SS_Model = struct( ...
                'A', A, ...
                'B', B, ...
                'C', C, ...
                'D', D, ...
                'input_names', in_node_id + "_" + in_dof_names, ...
                'output_names', out_node_id + "_" + out_dof_names ...
                );
        end

        %% =============================================================================== 
        function rms_error = compute_psd_rms(A, B, C, D, f_range, input_idx)
            % COMPUTE_PSD_RMS Integrates a noise Power Spectral Density (PSD) profile
            % over a frequency range using the system's transfer function to find
            % the 1-sigma RMS pointing error.
            %
            % SYNTAX:
            %   rms_error = compute_psd_rms(A, B, C, D, f_range)
            %   rms_error = compute_psd_rms(A, B, C, D, f_range, input_idx)
            %
            % INPUTS:
            %   A, B, C, D - State-space matrices for the continuous-time system.
            %   f_range    - Frequency vector in Hz (e.g., linspace(10, 100, 1000)).
            %   input_idx  - (Optional) Scalar index specifying which input column of B and D
            %                corresponds to the SM motor disturbance. Defaults to 1.
            %
            % OUTPUTS:
            %   rms_error  - Scalar double representing the 1-sigma RMS pointing error.
            %
            % DEPENDENCIES:
            %   Control System Toolbox (ss, freqresp)

            % Default to the first input if no index is provided
            if nargin < 6
                input_idx = 1;
            end

            if size(B, 2) > 1
                warning('Multiple inputs detected in B matrix. Automatically slicing to use input index %d.', input_idx);
                B = B(:, input_idx);
                D = D(:, input_idx);
            end

            sys = ss(A, B, C, D);
            w_range = 2 * pi * f_range;

            % freqresp returns a 3D array: [outputs x inputs x frequencies]
            H_complex = squeeze(freqresp(sys, w_range));

            % If there's only 1 output, squeeze makes it a column vector, we want it to be 1 x N
            if size(C, 1) == 1
                H_complex = H_complex(:)';
            end

            f_range_row = f_range(:)';
            S_xx = 0.01 ./ f_range_row;

            % Implicit expansion will multiply S_xx across all rows (outputs)
            G_yy = (abs(H_complex).^2) .* S_xx;

            % Integrate across the frequency dimension (dimension 2)
            variance = trapz(f_range_row, G_yy, 2);
            rms_error = sqrt(variance);
        end

        %% ===============================================================================

        function [X_rms, X, V, x_end] = numeric_sim(model, options, x0)
        % NUMERIC_SIM Numerically simulates time-domain dynamic response on free DOFs
        % using MATLAB's ode45 solver with an optional initial state vector.
        %
        % SYNTAX:
        %   [X_rms, X] = fem.numeric_sim(model, options)
        %   [X_rms, X] = fem.numeric_sim(model, options, x0)
        %   [X_rms, X, V, x_end] = fem.numeric_sim(model, options, x0)
        %
        % Optional Initial State (x0):
        %   - Omitted or []   : All-zero initial displacements and velocities.
        %   - [2*n_dof x 1]   : Full state vector [q; q_dot] (auto-reduced to free DOFs).
        %   - [n_dof x 1]     : Full initial displacements [q] with zero initial velocity.
        %   - [2*n_free x 1]  : Pre-reduced free-DOF state vector [q_f; q_f_dot].
        %   - [n_free x 1]    : Pre-reduced free-DOF displacements [q_f] with zero velocity.
        %
        % Outputs [X_rms, X, V, x_end] match fem.calculate_rms and are directly compatible
        % with viz.plot_rms and fem.calculate_optical_pointing_error.
    
            M = model.M;
            K = model.K;
            C = model.C;
            mapping = model.mapping;
    
            t = options.t(:)';
            if length(t) < 2
                error('options.t must contain at least two time points.');
            end
    
            n_dof = size(M, 1);
    
            if isfield(model, 'free_dofs') && ~isempty(model.free_dofs)
                free_dofs = model.free_dofs(:);
            else
                free_dofs = (1:n_dof)';
            end
            n_f = length(free_dofs);
    
            % Parse, validate, and reduce optional initial state via shared helper
            if nargin < 3
                x0 = [];
            end
            y0 = fem.reduce_initial_state(model, x0);
    
            % Build Full Force Matrix
            F_matrix = zeros(n_dof, length(t));
            if isfield(options, 'forces') && ~isempty(options.forces)
                for i = 1:length(options.forces)
                    f = options.forces(i);
    
                    node_idx = find([mapping.node_id] == f.node_id);
                    if isempty(node_idx)
                        error('Node ID %s not found in mapping.', f.node_id);
                    end
    
                    node_dofs = mapping(node_idx).global_dofs;
    
                    if strcmpi(f.dof, 'x')
                        g_dof = node_dofs(1);
                    elseif strcmpi(f.dof, 'y')
                        g_dof = node_dofs(2);
                    elseif strcmpi(f.dof, 'theta')
                        g_dof = node_dofs(3);
                    else
                        error('Invalid DOF type. Use ''x'', ''y'', or ''theta''.');
                    end
    
                    F_matrix(g_dof, :) = F_matrix(g_dof, :) + f.profile(:)';
                end
            end
    
            % Reduce system matrices and forcing to free DOFs
            M_f = M(free_dofs, free_dofs);
            K_f = K(free_dofs, free_dofs);
            C_f = C(free_dofs, free_dofs);
            F_f = F_matrix(free_dofs, :);
    
            % State-space transition matrix A for y = [q_f; q_f_dot]
            A = [zeros(n_f), eye(n_f);
                 -M_f \ K_f, -M_f \ C_f];
    
            has_force = any(F_f(:) ~= 0);
    
            if has_force
                % Precompute M_f \ F_f so the ODE function avoids repeated linear solves
                a_ext = M_f \ F_f;
    
                % Check for uniform time grid to enable fast O(1) linear interpolation
                dt_vec = diff(t);
                is_uniform = max(abs(dt_vec - dt_vec(1))) <= 1e-9 * max(1, abs(dt_vec(1)));
                t0 = t(1);
                dt = dt_vec(1);
                n_t = length(t);
                z_top = zeros(n_f, 1);
    
                ode_fun = @(tau, y) A * y + [z_top; get_accel_forcing(tau)];
            else
                ode_fun = @(tau, y) A * y;
            end
    
            function a_t = get_accel_forcing(tau)
                if is_uniform
                    idx_f = (tau - t0) / dt + 1;
                    if idx_f <= 1
                        a_t = a_ext(:, 1);
                    elseif idx_f >= n_t
                        a_t = a_ext(:, n_t);
                    else
                        i0 = floor(idx_f);
                        frac = idx_f - i0;
                        a_t = a_ext(:, i0) + frac * (a_ext(:, i0 + 1) - a_ext(:, i0));
                    end
                else
                    a_t = interp1(t, a_ext', tau, 'linear', 0)';
                end
            end
    
            % Numerically integrate across [options.t(1), options.t(end)] aligned with options.t
            [~, Y_f] = ode45(ode_fun, t, y0);
    
            % Extract free-DOF displacements and expand to full DOF space
            n_out = size(Y_f, 1);
            X = zeros(n_dof, n_out);
            X(free_dofs, :) = Y_f(:, 1:n_f)';
    
            % Calculate RMS response
            X_rms = sqrt(mean(X.^2, 2));
    
            % Conditionally extract free-DOF velocities and expand to full DOF space
            if nargout >= 3
                V = zeros(n_dof, n_out);
                V(free_dofs, :) = Y_f(:, (n_f + 1):(2 * n_f))';
            end
    
            % Conditionally assemble final full-DOF state vector [q_end; q_dot_end]
            if nargout >= 4
                x_end = [X(:, end); V(:, end)];
            end
        end

    
        %% ===============================================================================

        function run_summary = run_batched_sim(model, propagator, disturbance_config_fn, total_duration, fs, batch_duration, rpm_start, run_name)
        % RUN_BATCHED_SIM Orchestrates long-duration dynamic simulations in
        % bounded-memory sequential batches.
        %
        % SYNTAX:
        %   run_summary = fem.run_batched_sim(model, propagator, disturbance_config_fn, ...
        %       total_duration, fs, batch_duration, rpm_start, run_name)
        %
        % INPUTS:
        %   model                 - Populated System Model Struct (.K, .M, .C, .mapping, .free_dofs)
        %   propagator            - Function handle: [X_rms, X, V, x_end] = propagator(model, options, x0)
        %   disturbance_config_fn - Function handle matching the RWA options config contract:
        %                           [options, srp_info, end_state] = fn(t_sim, fs, rpm_start, init_state)
        %                           (Also supports 2-arg callbacks: [forces, end_state] = fn(t_sim, init_state))
        %   total_duration        - Total simulation duration [s] (> 0)
        %   fs                    - Sampling frequency [Hz] (> 0)
        %   batch_duration        - Nominal per-batch duration [s] (> 0)
        %   rpm_start             - Initial rotor speed [RPM] seeding batch 1
        %   run_name              - Directory name/path for run_manifest.mat and batch_XXXX.mat files
        %
        % OUTPUTS:
        %   run_summary - Lightweight summary struct containing:
        %                 .run_dir, .num_batches, .batches_skipped, .batches_executed,
        %                 .global_X_rms, .x_end, .dist_state_end
    
            % 1. Validate inputs
            if ~isstruct(model) || ~all(isfield(model, {'K', 'M', 'C', 'mapping'}))
                error('fem:InvalidModel', ...
                    'model must be a populated System Model Struct containing K, M, C, and mapping.');
            end
            if ~isa(propagator, 'function_handle')
                error('fem:InvalidPropagator', 'propagator must be a function handle.');
            end
            if ~isa(disturbance_config_fn, 'function_handle')
                error('fem:InvalidDisturbanceConfig', 'disturbance_config_fn must be a function handle.');
            end
            if ~isnumeric(total_duration) || ~isscalar(total_duration) || ~isfinite(total_duration) || total_duration <= 0
                error('fem:InvalidParameter', 'total_duration must be a finite positive scalar.');
            end
            if ~isnumeric(fs) || ~isscalar(fs) || ~isfinite(fs) || fs <= 0
                error('fem:InvalidParameter', 'fs must be a finite positive scalar.');
            end
            if ~isnumeric(batch_duration) || ~isscalar(batch_duration) || ~isfinite(batch_duration) || batch_duration <= 0
                error('fem:InvalidParameter', 'batch_duration must be a finite positive scalar.');
            end
            if ~isnumeric(rpm_start) || ~isscalar(rpm_start) || ~isfinite(rpm_start)
                error('fem:InvalidParameter', 'rpm_start must be a finite numeric scalar.');
            end
            if ~(ischar(run_name) || (isstring(run_name) && isscalar(run_name))) || isempty(strtrim(char(run_name)))
                error('fem:InvalidParameter', 'run_name must be a non-empty string or character vector.');
            end
    
            run_dir = char(strtrim(run_name));
            n_dofs = size(model.K, 1);
            if isfield(model, 'free_dofs') && ~isempty(model.free_dofs)
                n_free_dofs = length(model.free_dofs);
            else
                n_free_dofs = n_dofs;
            end
    
            % 2. Compute drift-free integer sample counts and batch schedule
            N_total = round(double(total_duration) * double(fs));
            N_batch = round(double(batch_duration) * double(fs));
            if N_total < 1
                error('fem:InvalidParameter', 'round(total_duration * fs) must be at least 1 sample.');
            end
            if N_batch < 1
                error('fem:InvalidParameter', 'round(batch_duration * fs) must be at least 1 sample.');
            end
    
            num_batches = ceil(N_total / N_batch);
            pad_width = max(4, floor(log10(num_batches)) + 1);
            batch_fmt = sprintf('batch_%%0%dd.mat', pad_width);
    
            % 3. Prepare run directory and clean up any incomplete *.tmp.mat artifacts
            if ~exist(run_dir, 'dir')
                mkdir(run_dir);
            end
            tmp_files = dir(fullfile(run_dir, '*.tmp.mat'));
            for i = 1:numel(tmp_files)
                delete(fullfile(run_dir, tmp_files(i).name));
            end
    
            % 4. Create or verify run_manifest.mat
            manifest_path = fullfile(run_dir, 'run_manifest.mat');
            expected_manifest = struct( ...
                'total_duration',  double(total_duration), ...
                'fs',              double(fs), ...
                'batch_duration',  double(batch_duration), ...
                'rpm_start',       double(rpm_start), ...
                'num_batches',     double(num_batches), ...
                'propagator_name', func2str(propagator), ...
                'n_dofs',          double(n_dofs), ...
                'n_free_dofs',     double(n_free_dofs));
    
            if exist(manifest_path, 'file') == 2
                fem.verify_manifest(manifest_path, expected_manifest);
            else
                existing_batches = dir(fullfile(run_dir, 'batch_*.mat'));
                if ~isempty(existing_batches)
                    error('fem:ManifestMismatch', ...
                        'Found existing batch files in "%s" without a run_manifest.mat. Aborting to prevent corruption.', ...
                        run_dir);
                end
                tmp_manifest_path = fullfile(run_dir, 'run_manifest.tmp.mat');
                save(tmp_manifest_path, '-struct', 'expected_manifest', '-v7.3');
                movefile(tmp_manifest_path, manifest_path, 'f');
            end
    
            % 5. Scan existing batches for contiguous resume & detect any gaps
            global_sum_sq = zeros(n_dofs, 1);
            global_n_samples = 0;
            batches_skipped = 0;
            x_curr = zeros(2 * n_dofs, 1);
            dist_state_curr = struct('phase', 0.0, 'rpm', double(rpm_start));
    
            first_missing_idx = [];
            for k = 1:num_batches
                batch_path = fullfile(run_dir, sprintf(batch_fmt, k));
                if exist(batch_path, 'file') == 2
                    if ~isempty(first_missing_idx)
                        error('fem:BatchGapDetected', ...
                            'Non-contiguous batch files in "%s": batch %d is missing while batch %d exists.', ...
                            run_dir, first_missing_idx, k);
                    end
                    meta = fem.validate_batch_file(batch_path, n_dofs, k);
                    global_sum_sq = global_sum_sq + double(meta.sum_sq(:));
                    global_n_samples = global_n_samples + double(meta.n_samples);
                    x_curr = double(meta.x_end(:));
                    dist_state_curr = struct( ...
                        'phase', double(meta.dist_state_end.phase), ...
                        'rpm',   double(meta.dist_state_end.rpm));
                    batches_skipped = batches_skipped + 1;
                else
                    if isempty(first_missing_idx)
                        first_missing_idx = k;
                    end
                end
            end
    
            if batches_skipped > 0
                fprintf('[run_batched_sim] Resuming "%s": verified %d/%d existing batches (starting at batch %d).\n', ...
                    run_dir, batches_skipped, num_batches, min(batches_skipped + 1, num_batches));
            end
    
            % Determine disturbance callback calling convention once
            try
                cb_nargin = nargin(disturbance_config_fn);
                cb_nargout = nargout(disturbance_config_fn);
            catch
                cb_nargin = -1;
                cb_nargout = -1;
            end
    
            % 6. Execute remaining batches sequentially with bounded memory
            batches_executed = 0;
            start_batch = batches_skipped + 1;
            exec_tic = tic;
            save_future = parallel.FevalFuture.empty;
            
            try
                for k = start_batch:num_batches
                    % Drift-free integer sample indices; k > 1 overlaps previous final sample for seam continuity
                    if k == 1
                        idx_start = 0;
                    else
                        idx_start = (k - 1) * N_batch;
                    end
                    idx_end = min(k * N_batch, N_total);
                    sample_idx = idx_start:idx_end;
                    t_sim = sample_idx / double(fs);
            
                    % Invoke disturbance configuration wrapper
                    if cb_nargin == 2
                        if cb_nargout == 3
                            [options, ~, dist_state_end] = disturbance_config_fn(t_sim, dist_state_curr);
                        else
                            [dist_out, dist_state_end] = disturbance_config_fn(t_sim, dist_state_curr);
                            if isstruct(dist_out) && isfield(dist_out, 't') && isfield(dist_out, 'forces')
                                options = dist_out;
                            else
                                options = struct('t', t_sim, 'forces', dist_out);
                            end
                        end
                    else
                        [options, ~, dist_state_end] = disturbance_config_fn( ...
                            t_sim, double(fs), dist_state_curr.rpm, dist_state_curr);
                    end
            
                    if ~isstruct(options) || ~isfield(options, 't')
                        error('fem:InvalidDisturbanceOutput', ...
                            'disturbance_config_fn must return a simulation options struct containing field ''t'' (batch %d).', k);
                    end
                    if length(options.t) ~= length(t_sim)
                        error('fem:InvalidDisturbanceOutput', ...
                            'disturbance_config_fn returned options.t of length %d, expected %d (batch %d).', ...
                            length(options.t), length(t_sim), k);
                    end
                    fem.validate_dist_state(dist_state_end, sprintf('disturbance_config_fn output at batch %d', k));
            
                    % Propagate structural response from x_curr (discard V_sim)
                    [~, X_sim, ~, x_end] = propagator(model, options, x_curr);
                    clear options;
            
                    if ~isequal(size(X_sim), [n_dofs, length(t_sim)])
                        error('fem:InvalidPropagatorOutput', ...
                            'Propagator returned unexpected X dimensions at batch %d. Expected %dx%d.', ...
                            k, n_dofs, length(t_sim));
                    end
                    x_end = double(x_end(:));
                    if length(x_end) ~= 2 * n_dofs || ~all(isfinite(x_end))
                        error('fem:InvalidPropagatorOutput', ...
                            'Propagator returned an invalid or non-finite x_end at batch %d.', k);
                    end
            
                    % Deduplicate overlapping seam sample for k > 1 (staggered clears lower peak RAM)
                    if k > 1
                        t = t_sim(2:end); clear t_sim;
                        X = X_sim(:, 2:end); clear X_sim;
                    else
                        t = t_sim; clear t_sim;
                        X = X_sim; clear X_sim;
                    end
            
                    % Compute deduplicated batch metadata without allocating X.^2
                    n_samples = double(size(X, 2));
                    row_norm  = vecnorm(X, 2, 2);
                    sum_sq    = row_norm.^2;
                    X_rms     = row_norm / sqrt(n_samples);
                    t_start   = double(t(1));
                    t_end     = double(t(end));
                    dist_state_end = struct( ...
                        'phase', double(dist_state_end.phase), ...
                        'rpm',   double(dist_state_end.rpm));
            
                    % Pack payload without V (fields become top-level variables in the .mat file)
                    payload = struct( ...
                        'batch_idx',      double(k), ...
                        't_start',        t_start, ...
                        't_end',          t_end, ...
                        't',              t, ...
                        'X',              X, ...
                        'X_rms',          X_rms, ...
                        'sum_sq',         sum_sq, ...
                        'n_samples',      n_samples, ...
                        'x_end',          x_end, ...
                        'dist_state_end', dist_state_end);

                    batch_filename = sprintf(batch_fmt, k);
                    batch_path     = fullfile(run_dir, batch_filename);
                    tmp_batch_path = fullfile(run_dir, [batch_filename(1:end-4), '.tmp.mat']);

                    fem.save_batch_atomic(tmp_batch_path, batch_path, payload);
            
            
                    % Update running global accumulators and next-batch handoff states
                    global_sum_sq    = global_sum_sq + sum_sq;
                    global_n_samples = global_n_samples + n_samples;
                    x_curr           = x_end;
                    dist_state_curr  = dist_state_end;
                    batches_executed = batches_executed + 1;
            
                    % Release main-thread references immediately
                    clear payload t X X_rms sum_sq row_norm;
            
                    % Console progress and wall-clock ETA
                    elapsed_exec      = toc(exec_tic);
                    batches_remaining = num_batches - k;
                    eta_str = fem.format_eta((elapsed_exec / batches_executed) * batches_remaining);
                    fprintf('[Batch %d/%d] t=[%.2f, %.2f]s | RPM=%.2f | Queued %s | ETA: %s\n', ...
                        k, num_batches, t_start, t_end, dist_state_curr.rpm, batch_filename, eta_str);
                end
            
                % Block until the final batch finishes flushing to disk
                if ~isempty(save_future)
                    fetchOutputs(save_future);
                end
            catch ME
                if ~isempty(save_future)
                    cancel(save_future);
                end
                rethrow(ME);
            end
    
            % 7. Assemble lightweight run summary
            global_X_rms = sqrt(global_sum_sq / global_n_samples);
    
            run_summary = struct( ...
                'run_dir',          run_dir, ...
                'num_batches',      double(num_batches), ...
                'batches_skipped',  double(batches_skipped), ...
                'batches_executed', double(batches_executed), ...
                'global_X_rms',     global_X_rms, ...
                'x_end',            x_curr, ...
                'dist_state_end',   dist_state_curr);
        end
    
        %% ===============================================================================
        function pointing_summary = summarize_batched_pointing_error( ...
        model, run_or_summary, optical_nodes, threshold, window_size, bin_dt)
        % SUMMARIZE_BATCHED_POINTING_ERROR Stream-aggregates pointing error from
        % persisted batch_XXXX.mat files without loading full timelines into RAM.
        %
        % If pointing_summary.mat already exists inside the batch folder, it is
        % loaded and returned directly without recalculating. Otherwise, batches
        % are streamed, input disturbance frequency (Hz) is linearly interpolated
        % across each batch for all error bins, and the resulting struct is saved
        % atomically to pointing_summary.mat inside the batch folder.
        
        % --- 1. Defaults & Run Directory Resolution (matches viz.plot_rms) ---
        if nargin < 4 || isempty(threshold),   threshold   = 1.88e-3; end
        if nargin < 5 || isempty(window_size), window_size = 30;      end
        if nargin < 6 || isempty(bin_dt),      bin_dt      = 1.0;     end

        n_dof = length(model.mapping) * 3;

        [run_dir, run_name_str] = fem.resolve_run_dir(run_or_summary);
        
        % --- 2. Check for Cached pointing_summary.mat ---
        summary_path = fullfile(run_dir, 'pointing_summary.mat');
        if exist(summary_path, 'file') == 2
            cached = load(summary_path, 'pointing_summary');
            if isfield(cached, 'pointing_summary') && isstruct(cached.pointing_summary)
                pointing_summary = cached.pointing_summary;
                pointing_summary.run_dir = run_dir; % Keep path current if folder moved
                fprintf('[summarize_pointing_error] Found existing cache "%s". Returning saved summary.\n', ...
                    summary_path);
                return;
            else
                warning('fem:InvalidSummaryCache', ...
                    'Existing "%s" does not contain a valid pointing_summary struct. Recalculating.', ...
                    summary_path);
            end
        end
        
        % --- 3. Discover Batch Files & Manifest Metadata ---
        manifest_path = fullfile(run_dir, 'run_manifest.mat');
        rpm_prev = NaN;
        
        if exist(manifest_path, 'file') == 2
            m_vars = who('-file', manifest_path);
            m_info = load(manifest_path, 'total_duration', 'fs', 'num_batches', 'n_dofs');
            if any(strcmp(m_vars, 'rpm_start'))
                m_rpm = load(manifest_path, 'rpm_start');
                rpm_prev = m_rpm.rpm_start;
            else
                warning('fem:MissingManifestRpmStart', ...
                    'run_manifest.mat does not contain rpm_start; Batch 1 bin_dist_hz will be NaN.');
            end
        
            if isfield(m_info, 'n_dofs') && m_info.n_dofs ~= n_dof
                error('fem:BatchDofMismatch', ...
                    'Model has %d DOFs, but batch run "%s" was generated with %d DOFs.', ...
                    n_dof, run_name_str, m_info.n_dofs);
            end
            total_duration = m_info.total_duration;
            fs             = m_info.fs;
            num_batches    = m_info.num_batches;
            pad_width      = max(4, strlength(string(num_batches)));
            batch_fmt      = sprintf('batch_%%0%dd.mat', pad_width);
        
            batch_files = strings(1, num_batches);
            for k = 1:num_batches
                fpath = fullfile(run_dir, sprintf(batch_fmt, k));
                if exist(fpath, 'file') ~= 2
                    error('fem:MissingBatchFile', ...
                        'Expected batch file "%s" was not found in "%s".', ...
                        sprintf(batch_fmt, k), run_dir);
                end
                batch_files(k) = string(fpath);
            end
        else
            file_list = dir(fullfile(run_dir, 'batch_*.mat'));
            if isempty(file_list)
                error('fem:NoBatchFiles', ...
                    'No batch_*.mat files found in "%s".', run_dir);
            end
            [~, sort_idx] = sort({file_list.name});
            file_list     = file_list(sort_idx);
            num_batches   = length(file_list);
            batch_files   = strings(1, num_batches);
            for k = 1:num_batches
                batch_files(k) = string(fullfile(run_dir, file_list(k).name));
            end
        
            warning('fem:MissingManifestRpmStart', ...
                'run_manifest.mat not found; Batch 1 bin_dist_hz will be NaN.');
        
            % Infer fs and total_duration cheaply from first/last batch files
            mf_first = matfile(char(batch_files(1)), 'Writable', false);
            sz_first = size(mf_first, 't');
            if max(sz_first) >= 2
                if sz_first(1) == 1
                    t_pair = mf_first.t(1, 1:2);
                else
                    t_pair = mf_first.t(1:2, 1);
                end
                fs = 1 / (t_pair(2) - t_pair(1));
            else
                fs = NaN;
            end
        
            last_path = char(batch_files(end));
            last_vars = who('-file', last_path);
            if any(strcmp(last_vars, 't_end'))
                tmp_end = load(last_path, 't_end');
                total_duration = tmp_end.t_end;
            else
                mf_last = matfile(last_path, 'Writable', false);
                sz_last = size(mf_last, 't');
                total_duration = mf_last.t(sz_last(1), sz_last(2));
            end
            clear mf_first mf_last;
        end
        
        % --- 4. Build Minimal Optical Sub-Model for Partial HDF5 Loading ---
        sm_id   = string(optical_nodes.sm_id);
        pm_ids  = string(optical_nodes.pm_ids(:));
        opt_ids = unique([sm_id; pm_ids], 'stable');
        
        node_ids    = string({model.nodes.id});
        mapping_ids = string({model.mapping.node_id});
        
        n_opt_nodes = numel(opt_ids);
        sub_nodes   = repmat(model.nodes(1), 1, n_opt_nodes);
        sub_mapping = struct('node_id', cell(1, n_opt_nodes), 'global_dofs', cell(1, n_opt_nodes));
        
        % Track only the DOF rows actually needed: SM (theta) and PM (y, theta)
        src_dofs = [];
        dst_dofs = [];
        
        for i = 1:n_opt_nodes
            nid   = opt_ids(i);
            n_idx = find(node_ids == nid, 1);
            m_idx = find(mapping_ids == nid, 1);
            if isempty(n_idx) || isempty(m_idx)
                error('fem:UnknownOpticalNode', ...
                    'Optical node "%s" not found in model.nodes or model.mapping.', nid);
            end
        
            sub_nodes(i) = model.nodes(n_idx);
            local_dofs   = (3*(i - 1) + 1) : (3*i);
            sub_mapping(i).node_id     = model.mapping(m_idx).node_id;
            sub_mapping(i).global_dofs = local_dofs;
        
            orig_dofs = model.mapping(m_idx).global_dofs; % [x, y, theta]
            if any(pm_ids == nid)
                src_dofs = [src_dofs, orig_dofs(2), orig_dofs(3)]; %#ok<AGROW>
                dst_dofs = [dst_dofs, local_dofs(2), local_dofs(3)]; %#ok<AGROW>
            elseif nid == sm_id
                src_dofs = [src_dofs, orig_dofs(3)]; %#ok<AGROW>
                dst_dofs = [dst_dofs, local_dofs(3)]; %#ok<AGROW>
            end
        end
        
        sub_model.nodes   = sub_nodes;
        sub_model.mapping = sub_mapping;
        n_sub_dofs        = 3 * n_opt_nodes;
        
        % --- 5. Pre-Allocate Bounded Reduction Buffers ---
        n_bins    = max(1, ceil(total_duration / bin_dt));
        n_windows = max(1, ceil(total_duration / window_size));
        
        bin_t_full   = min(((0:n_bins-1) + 0.5) * bin_dt, total_duration);
        bin_max_err  = -inf(1, n_bins);
        bin_min_err  =  inf(1, n_bins);
        bin_dist_hz  =  nan(1, n_bins);
        bin_has_data = false(1, n_bins);
        
        win_max_err  = -inf(1, n_windows);
        win_has_data = false(1, n_windows);
        
        sum_sq_total    = 0;
        sum_sq_sm       = 0;
        sum_sq_pm       = 0;
        n_total_samples = 0;
        global_max_err  = -inf;
        t_at_max_err    = NaN;
        t_prev_end      = NaN;
        warned_no_dist  = false;
        
        t_wall = tic;
        
        % --- 6. Stream Batches ---
        for k = 1:num_batches
            batch_path = char(batch_files(k));
        
            % Partial HDF5 load: read only t, dist_state_end, and required optical DOF rows
            mf = matfile(batch_path, 'Writable', false);
            x_sz = size(mf, 'X');
            if x_sz(1) ~= n_dof
                error('fem:BatchDofMismatch', ...
                    'Batch %d has %d DOFs, expected %d DOFs.', k, x_sz(1), n_dof);
            end
        
            t_batch = mf.t;
            t_batch = t_batch(:).';
            n_k     = numel(t_batch);
        
            % Extract end RPM for linear disturbance frequency interpolation
            rpm_curr = NaN;
            if any(strcmp(who(mf), 'dist_state_end'))
                ds_end = mf.dist_state_end;
                if isstruct(ds_end) && isfield(ds_end, 'rpm')
                    rpm_curr = ds_end.rpm;
                end
            elseif ~warned_no_dist
                warning('fem:MissingDistStateEnd', ...
                    'Batch file "%s" does not contain dist_state_end; bin_dist_hz will be NaN.', ...
                    batch_path);
                warned_no_dist = true;
            end
        
            X_sub = zeros(n_sub_dofs, n_k);
            for r = 1:numel(src_dofs)
                X_sub(dst_dofs(r), :) = mf.X(src_dofs(r), :);
            end
        
            % Delegate to canonical pointing-error calculation
            [err_batch, comp_batch] = fem.calculate_optical_pointing_error( ...
                sub_model, X_sub, optical_nodes);
        
            % Global exact statistics
            sum_sq_total    = sum_sq_total + sum(err_batch .^ 2);
            sum_sq_sm       = sum_sq_sm    + sum(comp_batch.sm .^ 2);
            sum_sq_pm       = sum_sq_pm    + sum(comp_batch.pm .^ 2);
            n_total_samples = n_total_samples + n_k;
        
            [batch_peak, peak_idx] = max(err_batch);
            if batch_peak > global_max_err
                global_max_err = batch_peak;
                t_at_max_err   = t_batch(peak_idx);
            end
        
            % Envelope-decimate into plot bins (preserves narrow spike violations)
            b_idx = min(floor(t_batch(:) / bin_dt) + 1, n_bins);
            [u_bins, ~, ic_b] = unique(b_idx);
            b_max = accumarray(ic_b, err_batch(:), [], @max);
            b_min = accumarray(ic_b, err_batch(:), [], @min);
            bin_max_err(u_bins)  = max(bin_max_err(u_bins), b_max.');
            bin_min_err(u_bins)  = min(bin_min_err(u_bins), b_min.');
            bin_has_data(u_bins) = true;
        
            % Linearly interpolate input disturbance frequency (Hz) for bins in this batch
            if k == 1
                t_ramp_start = t_batch(1);
            else
                t_ramp_start = t_prev_end;
            end
            t_ramp_end = t_batch(end);
        
            if k < num_batches
                dist_mask = isnan(bin_dist_hz) & (bin_t_full <= t_ramp_end);
            else
                dist_mask = isnan(bin_dist_hz);
            end
        
            if any(dist_mask) && isfinite(rpm_prev) && isfinite(rpm_curr)
                dt_ramp = t_ramp_end - t_ramp_start;
                if dt_ramp > 0
                    frac = max(0, min(1, (bin_t_full(dist_mask) - t_ramp_start) / dt_ramp));
                else
                    frac = ones(1, nnz(dist_mask));
                end
                rpm_bins = rpm_prev + frac .* (rpm_curr - rpm_prev);
                bin_dist_hz(dist_mask) = abs(rpm_bins / 60);
            end
        
            rpm_prev   = rpm_curr;
            t_prev_end = t_ramp_end;
        
            % Exact non-overlapping compliance windows (seam-safe across batches)
            w_idx = min(floor(t_batch(:) / window_size) + 1, n_windows);
            [u_wins, ~, ic_w] = unique(w_idx);
            w_max = accumarray(ic_w, err_batch(:), [], @max);
            win_max_err(u_wins)  = max(win_max_err(u_wins), w_max.');
            win_has_data(u_wins) = true;
        
            clear mf X_sub t_batch err_batch comp_batch b_idx u_bins ic_b b_max b_min ...
                  w_idx u_wins ic_w w_max dist_mask;
        
            if k == 1 || k == num_batches || mod(k, max(1, floor(num_batches / 20))) == 0
                elapsed = toc(t_wall);
                eta_sec = (elapsed / k) * (num_batches - k);
                fprintf('[summarize_pointing_error] Batch %d/%d (%.1f%%) | ETA: %s\n', ...
                    k, num_batches, 100 * k / num_batches, fem.format_eta(eta_sec));
            end
        end
        
        % --- 7. Finalize Summary Struct ---
        win_start = (0:n_windows-1) * window_size;
        win_end   = min((1:n_windows) * window_size, total_duration);
        
        bin_t       = bin_t_full(bin_has_data);
        bin_max_err = bin_max_err(bin_has_data);
        bin_min_err = bin_min_err(bin_has_data);
        bin_dist_hz = bin_dist_hz(bin_has_data);
        
        win_start   = win_start(win_has_data);
        win_end     = win_end(win_has_data);
        win_max_err = win_max_err(win_has_data);
        win_pass    = win_max_err <= threshold;
        
        pointing_summary = struct( ...
            'run_dir',          run_dir, ...
            'total_duration',   total_duration, ...
            'fs',               fs, ...
            'num_batches',      num_batches, ...
            'n_samples',        n_total_samples, ...
            'threshold',        threshold, ...
            'window_size',      window_size, ...
            'bin_dt',           bin_dt, ...
            'bin_t',            bin_t, ...
            'bin_max_err',      bin_max_err, ...
            'bin_min_err',      bin_min_err, ...
            'bin_dist_hz',      bin_dist_hz, ...
            'win_start',        win_start, ...
            'win_end',          win_end, ...
            'win_max_err',      win_max_err, ...
            'win_pass',         win_pass, ...
            'compliance_pct',   100 * mean(win_pass), ...
            'global_rms_err',   sqrt(sum_sq_total / n_total_samples), ...
            'global_sm_rms',    sqrt(sum_sq_sm    / n_total_samples), ...
            'global_pm_rms',    sqrt(sum_sq_pm    / n_total_samples), ...
            'global_max_err',   global_max_err, ...
            't_at_max_err',     t_at_max_err ...
        );
        
        % --- 8. Persist Atomically to Batch Folder ---
        tmp_summary_path = fullfile(run_dir, 'pointing_summary.tmp.mat');
        save(tmp_summary_path, 'pointing_summary', '-v7.3');
        movefile(tmp_summary_path, summary_path, 'f');
        fprintf('[summarize_pointing_error] Saved pointing_summary to "%s".\n', summary_path);
        
        
        end
        %% ===============================================================================
        function [X_rms, X, V, x_end] = calculate_rms_fast(model, options, x0)
        % CALCULATE_RMS_FAST Fast exact First-Order Hold (FOH) time-domain propagator
        % matching fem.calculate_rms for uniformly spaced time vectors.
        %
        % SYNTAX:
        %   [X_rms, X] = fem.calculate_rms_fast(model, options)
        %   [X_rms, X] = fem.calculate_rms_fast(model, options, x0)
        %   [X_rms, X, V, x_end] = fem.calculate_rms_fast(model, options, x0)
        %
        % OPTIONAL FIELD:
        %   options.compute_velocity (logical, default true) - Set false when caller
        %       discards V but still needs x_end (returns V = []).
    
        persistent cache
    
        % 1. Validate inputs and uniform time step
        M = model.M;
        K = model.K;
        C = model.C;
        mapping = model.mapping;
    
        t = options.t(:);
        n_t = numel(t);
        if n_t < 2
            error('fem:InvalidTimeVector', 'options.t must contain at least two time points.');
        end
    
        dt = (t(end) - t(1)) / (n_t - 1);
        dt_vec = diff(t);
        if dt <= 0 || max(abs(dt_vec - dt)) > 1e-6 * dt
            error('fem:NonUniformTime', ...
                'calculate_rms_fast requires a strictly increasing uniformly spaced time vector.');
        end
    
        n_dof = size(M, 1);
        if isfield(model, 'free_dofs') && ~isempty(model.free_dofs)
            free_dofs = model.free_dofs(:);
        else
            free_dofs = (1:n_dof)';
        end
        n_f = numel(free_dofs);
        n_s = 2 * n_f;
    
        if nargin < 3
            x0 = [];
        end
        y0 = fem.reduce_initial_state(model, x0);
    
        % 2. Assemble compact active-input forcing matrix U_in (n_t x m)
        g2f = zeros(n_dof, 1);
        g2f(free_dofs) = 1:n_f;
    
        active_free_idx = zeros(0, 1);
        U_in = zeros(n_t, 0);
    
        if isfield(options, 'forces') && ~isempty(options.forces)
            n_forces = numel(options.forces);
            node_ids = string({mapping.node_id});
            f_free_idx = zeros(n_forces, 1);
            f_keep = false(n_forces, 1);
    
            for i = 1:n_forces
                f = options.forces(i);
                node_idx = find(node_ids == string(f.node_id), 1);
                if isempty(node_idx)
                    error('Node ID %s not found in mapping.', string(f.node_id));
                end
    
                node_dofs = mapping(node_idx).global_dofs;
                if strcmpi(f.dof, 'x')
                    g_dof = node_dofs(1);
                elseif strcmpi(f.dof, 'y')
                    g_dof = node_dofs(2);
                elseif strcmpi(f.dof, 'theta')
                    g_dof = node_dofs(3);
                else
                    error('Invalid DOF type. Use ''x'', ''y'', or ''theta''.');
                end
    
                if numel(f.profile) ~= n_t
                    error('Force profile length (%d) does not match options.t (%d).', ...
                        numel(f.profile), n_t);
                end
    
                fi = g2f(g_dof);
                if fi > 0
                    f_free_idx(i) = fi;
                    f_keep(i) = true;
                end
            end
    
            kept = find(f_keep);
            if ~isempty(kept)
                [active_free_idx, ~, ic] = unique(f_free_idx(kept));
                U_in = zeros(n_t, numel(active_free_idx));
                for j = 1:numel(kept)
                    col = ic(j);
                    U_in(:, col) = U_in(:, col) + options.forces(kept(j)).profile(:);
                end
            end
        end
        m = numel(active_free_idx);
    
        % 3. Build or reuse cached discrete FOH block-diagonal Schur model (frequency-scaled modal coords)
        cache_hit = ~isempty(cache) ...
            && abs(cache.dt - dt) <= 1e-11 * dt ...
            && isequal(cache.free_dofs, free_dofs) ...
            && isequal(cache.active_free_idx, active_free_idx) ...
            && isequal(cache.M, M) ...
            && isequal(cache.K, K) ...
            && isequal(cache.C, C);
    
        if ~cache_hit
            M_f = M(free_dofs, free_dofs);
            K_f = K(free_dofs, free_dofs);
            C_f = C(free_dofs, free_dofs);
    
            % Reuse mass-normalized modes from model (fallback to eig if absent)
            if isfield(model, 'modes') && isfield(model, 'fn') ...
                    && size(model.modes, 1) == n_dof && size(model.modes, 2) == n_f
                Phi_m = model.modes(free_dofs, :);
                omega = 2 * pi * model.fn(:);
            else
                [V_e, D_e] = eig(full(K_f), full(M_f));
                lam = max(real(diag(D_e)), 0);
                [lam, ord] = sort(lam);
                V_e = V_e(:, ord);
                m_norm = sqrt(max(diag(V_e' * M_f * V_e), eps));
                Phi_m = V_e ./ m_norm';
                omega = sqrt(lam);
            end
    
            % Frequency-scaled modal state: q_tilde = W * eta, v_tilde = eta_dot
            w_scale = max(omega, 1.0);
            inv_w   = 1 ./ w_scale;
            C_m     = Phi_m' * C_f * Phi_m;
            Phi_m_M = Phi_m' * M_f;
    
            A_bal = [zeros(n_f), diag(w_scale);
                    -diag((omega.^2) .* inv_w), -C_m];
    
            if m > 0
                B_u_bal = [zeros(n_f, m); Phi_m(active_free_idx, :)'];
    
                % Scale B block inside M_aug for clean Padé scaling-and-squaring
                B_dt = B_u_bal * dt;
                s_b  = max(1, norm(B_dt, 'inf'));
    
                M_aug = zeros(n_s + 2 * m);
                M_aug(1:n_s, 1:n_s)             = A_bal * dt;
                M_aug(1:n_s, n_s+1:n_s+m)       = B_dt / s_b;
                M_aug(n_s+1:n_s+m, n_s+m+1:end) = eye(m);
                E_aug = expm(M_aug);
    
                Phi    = E_aug(1:n_s, 1:n_s);
                Gamma1 = E_aug(1:n_s, n_s+1:n_s+m) * s_b;
                Gamma2 = E_aug(1:n_s, n_s+m+1:end) * s_b;
                G0     = Gamma1 - Gamma2;
                G1     = Gamma2;
            else
                Phi = expm(A_bal * dt);
                G0  = zeros(n_s, 0);
                G1  = zeros(n_s, 0);
            end
    
            % Decouple into well-conditioned Schur blocks (tight condmax = 100)
            if exist('bdschur', 'file')
                [T_sim, B_bd, blks] = bdschur(Phi, 1e2);
            else
                [T_sim, B_bd] = schur(Phi, 'real');
                blks = n_s;
            end
    
            % Ensure every diagonal block is in standardized real Schur form
            pos = 1;
            for b = 1:numel(blks)
                bsz = blks(b);
                idx = pos : (pos + bsz - 1);
                if bsz > 1
                    [U_loc, S_loc] = schur(B_bd(idx, idx), 'real');
                    B_bd(idx, idx) = S_loc;
                    T_sim(:, idx)  = T_sim(:, idx) * U_loc;
                end
                pos = pos + bsz;
            end
    
            G0_zT = (T_sim \ G0)';
            G1_zT = (T_sim \ G1)';
    
            % Map decoupled coordinates directly back to physical [q_f; v_f]
            T_q = (Phi_m .* inv_w') * T_sim(1:n_f, :);
            T_v = Phi_m * T_sim(n_f+1:end, :);
    
            cache = struct( ...
                'M',               M, ...
                'K',               K, ...
                'C',               C, ...
                'free_dofs',       free_dofs, ...
                'dt',              dt, ...
                'active_free_idx', active_free_idx, ...
                'w_scale',         w_scale, ...
                'Phi_m_M',         Phi_m_M, ...
                'T_sim',           T_sim, ...
                'T_q',             T_q, ...
                'T_v',             T_v, ...
                'B_bd',            B_bd, ...
                'blks',            blks, ...
                'G0_zT',           G0_zT, ...
                'G1_zT',           G1_zT);
        end
    
        % 4. Propagate each decoupled block via C-compiled filter (stride-1 columns)
        T_sim = cache.T_sim;
        B_bd  = cache.B_bd;
        blks  = cache.blks;
        G0_zT = cache.G0_zT;
        G1_zT = cache.G1_zT;
    
        y0_bal = [cache.w_scale .* (cache.Phi_m_M * y0(1:n_f)); ...
                  cache.Phi_m_M * y0(n_f+1:end)];
        z0 = T_sim \ y0_bal;
        Z_T = zeros(n_t, n_s);
    
        if m > 0
            U0 = U_in(1:n_t-1, :);
            U1 = U_in(2:n_t, :);
        end
    
        pos = 1;
        for b = 1:numel(blks)
            bsz = blks(b);
            idx_start = pos;
            idx_end   = pos + bsz - 1;
            idx       = idx_start:idx_end;
    
            if m > 0
                R_blk = U0 * G0_zT(:, idx) + U1 * G1_zT(:, idx);
            else
                R_blk = zeros(n_t - 1, bsz);
            end
    
            % Solve Schur sub-blocks bottom-up inside this decoupled block
            loc = bsz;
            while loc >= 1
                g2 = idx_start + loc - 1;
                is_2x2 = (loc > 1) && (B_bd(g2, g2 - 1) ~= 0);
    
                if ~is_2x2
                    % 1x1 real eigenvalue recurrence: z_{k+1} = alpha * z_k + r_k
                    r = R_blk(:, loc);
                    if g2 < idx_end
                        r = r + Z_T(1:n_t-1, g2+1:idx_end) * B_bd(g2, g2+1:idx_end)';
                    end
                    alpha = B_bd(g2, g2);
                    zi = z0(g2);
                    Z_T(1, g2) = zi;
                    Z_T(2:n_t, g2) = filter(1, [1, -alpha], r, alpha * zi);
                    loc = loc - 1;
                else
                    % 2x2 complex-conjugate Schur sub-block
                    g1 = g2 - 1;
                    r_pair = R_blk(:, [loc - 1, loc]);
                    if g2 < idx_end
                        r_pair = r_pair + Z_T(1:n_t-1, g2+1:idx_end) * B_bd([g1, g2], g2+1:idx_end)';
                    end
    
                    t11 = B_bd(g1, g1); t12 = B_bd(g1, g2);
                    t21 = B_bd(g2, g1); t22 = B_bd(g2, g2);
                    p0 = z0(g1);
                    q0 = z0(g2);
    
                    if t12 * t21 < 0 && abs(t11 - t22) <= 1e-12 * max(1, abs(t11))
                        % Exact symmetric complex 1st-order reduction (half memory traffic)
                        a = sqrt(abs(t12));
                        b_s = sqrt(abs(t21));
                        eta = sign(t12);
                        lambda = 0.5 * (t11 + t22) + 1i * (a * b_s);
    
                        c0  = b_s * p0 - (1i * eta * a) * q0;
                        r_c = b_s * r_pair(:, 1) - (1i * eta * a) * r_pair(:, 2);
                        c_out = filter(1, [1, -lambda], r_c, lambda * c0);
    
                        Z_T(1, g1) = p0;
                        Z_T(1, g2) = q0;
                        Z_T(2:n_t, g1) = real(c_out) / b_s;
                        Z_T(2:n_t, g2) = (-eta / a) * imag(c_out);
                    else
                        % General 2x2 Cayley-Hamilton 2nd-order fallback
                        S2 = [t11, t12; t21, t22];
                        z1 = [p0; q0];
                        z2 = S2 * z1 + r_pair(1, :)';
                        Z_T(1, [g1, g2]) = z1';
                        Z_T(2, [g1, g2]) = z2';
                        if n_t > 2
                            tau  = t11 + t22;
                            det2 = t11 * t22 - t12 * t21;
                            M_ch = [-t22, t12; t21, -t11];
                            x_ch = r_pair(2:end, :) + r_pair(1:end-1, :) * M_ch';
                            zi2  = [tau * z2' - det2 * z1'; -det2 * z2'];
                            Z_T(3:n_t, [g1, g2]) = filter(1, [1, -tau, det2], x_ch, zi2, 1);
                        end
                    end
                    loc = loc - 2;
                end
            end
    
            pos = pos + bsz;
        end
    
        % 5. Reconstruct physical outputs (fused BLAS DGEMM: T_q * Z_T')
        X_f = cache.T_q * Z_T';
    
        X_rms = zeros(n_dof, 1);
        X_rms(free_dofs) = vecnorm(X_f, 2, 2) / sqrt(n_t);
    
        if nargout >= 2
            if n_f == n_dof
                X = X_f;
            else
                X = zeros(n_dof, n_t);
                X(free_dofs, :) = X_f;
            end
        end
        clear X_f;
    
        compute_v = (nargout >= 3) && ~(isfield(options, 'compute_velocity') && ~options.compute_velocity);
        if compute_v
            V_f = cache.T_v * Z_T';
            if n_f == n_dof
                V = V_f;
            else
                V = zeros(n_dof, n_t);
                V(free_dofs, :) = V_f;
            end
            clear V_f;
        elseif nargout >= 3
            V = [];
        end
    
        if nargout >= 4
            v_end = zeros(n_dof, 1);
            v_end(free_dofs) = cache.T_v * Z_T(end, :)';
            x_end = [X(:, end); v_end];
        end
    end

    end
    
    methods (Static, Access = private)
        function y0 = reduce_initial_state(model, x0)
            % REDUCE_INITIAL_STATE Validates and reduces an optional initial state vector
            % x0 into a [2*n_free x 1] free-DOF state vector [q_free; q_dot_free].
            n_dof = size(model.M, 1);

            if isfield(model, 'free_dofs') && ~isempty(model.free_dofs)
                free_dofs = model.free_dofs(:);
            else
                free_dofs = (1:n_dof)';
            end
            n_f = length(free_dofs);

            if nargin < 2 || isempty(x0)
                y0 = zeros(2 * n_f, 1);
                return;
            end

            if ~isnumeric(x0) || ~all(isfinite(x0(:)))
                error('fem:InvalidInitialState', ...
                    'Initial state x0 must be a numeric vector containing only finite values (no NaN or Inf).');
            end

            x0 = double(x0(:));

            if length(x0) == 2 * n_dof
                y0 = [x0(free_dofs); x0(n_dof + free_dofs)];
            elseif length(x0) == n_dof
                y0 = [x0(free_dofs); zeros(n_f, 1)];
            elseif length(x0) == 2 * n_f
                y0 = x0;
            elseif length(x0) == n_f
                y0 = [x0; zeros(n_f, 1)];
            else
                error('fem:InvalidInitialState', ...
                    'Invalid initial state length (%d). Expected %d (2*n_dof), %d (n_dof), %d (2*n_free), or %d (n_free).', ...
                    length(x0), 2*n_dof, n_dof, 2*n_f, n_f);
            end
        end
        %% ===============================================================================

        function verify_manifest(manifest_path, expected)
        % VERIFY_MANIFEST Compares an existing run_manifest.mat against expected
        % run parameters and model dimensions, aborting on any conflict.
            try
                actual = load(manifest_path);
            catch ME
                error('fem:ManifestMismatch', ...
                    'Failed to read existing manifest "%s": %s', manifest_path, ME.message);
            end
    
            num_fields = {'total_duration', 'fs', 'batch_duration', 'rpm_start', ...
                          'num_batches', 'n_dofs', 'n_free_dofs'};
            for i = 1:numel(num_fields)
                fname = num_fields{i};
                if ~isfield(actual, fname) || ~isnumeric(actual.(fname)) || ~isscalar(actual.(fname))
                    error('fem:ManifestMismatch', ...
                        'Manifest "%s" is missing or has invalid field ''%s''.', manifest_path, fname);
                end
                exp_val = expected.(fname);
                act_val = double(actual.(fname));
                if abs(act_val - exp_val) > 1e-12 * max(1, abs(exp_val))
                    error('fem:ManifestMismatch', ...
                        'Manifest mismatch for ''%s'': existing=%.12g, requested=%.12g.', ...
                        fname, act_val, exp_val);
                end
            end
    
            if ~isfield(actual, 'propagator_name') || ...
                    ~strcmp(char(actual.propagator_name), char(expected.propagator_name))
                act_prop = '<missing>';
                if isfield(actual, 'propagator_name')
                    act_prop = char(actual.propagator_name);
                end
                error('fem:ManifestMismatch', ...
                    'Manifest mismatch for ''propagator_name'': existing="%s", requested="%s".', ...
                    act_prop, char(expected.propagator_name));
            end
        end
    
        %% ===============================================================================
    
        function meta = validate_batch_file(batch_path, n_dofs, k)
        % VALIDATE_BATCH_FILE Validates a persisted -v7.3 batch file via variable
        % inspection and selective metadata loading (never loading X, V, or t).
            required_vars = {'batch_idx', 't_start', 't_end', 't', 'X', ...
                             'X_rms', 'sum_sq', 'n_samples', 'x_end', 'dist_state_end'};
            try
                file_vars = who('-file', batch_path);
            catch ME
                error('fem:CorruptBatchFile', ...
                    'Batch file "%s" is unreadable or corrupt: %s', batch_path, ME.message);
            end
    
            missing_vars = setdiff(required_vars, file_vars);
            if ~isempty(missing_vars)
                error('fem:CorruptBatchFile', ...
                    'Batch file "%s" is missing required variables: %s.', ...
                    batch_path, strjoin(missing_vars, ', '));
            end
    
            try
                meta = load(batch_path, 'batch_idx', 'x_end', 'dist_state_end', 'sum_sq', 'n_samples');
            catch ME
                error('fem:CorruptBatchFile', ...
                    'Failed to load metadata from batch file "%s": %s', batch_path, ME.message);
            end
    
            if ~isnumeric(meta.batch_idx) || ~isscalar(meta.batch_idx) || meta.batch_idx ~= k
                error('fem:CorruptBatchFile', ...
                    'Batch file "%s" has batch_idx mismatch (expected %d).', batch_path, k);
            end
            if ~isnumeric(meta.x_end) || numel(meta.x_end) ~= 2 * n_dofs || ~all(isfinite(meta.x_end(:)))
                error('fem:CorruptBatchFile', ...
                    'Batch file "%s" has invalid or non-finite x_end (expected length %d).', ...
                    batch_path, 2 * n_dofs);
            end
            if ~isnumeric(meta.sum_sq) || numel(meta.sum_sq) ~= n_dofs || ...
                    ~all(isfinite(meta.sum_sq(:))) || any(meta.sum_sq(:) < 0)
                error('fem:CorruptBatchFile', ...
                    'Batch file "%s" has invalid sum_sq (expected %d non-negative finite values).', ...
                    batch_path, n_dofs);
            end
            if ~isnumeric(meta.n_samples) || ~isscalar(meta.n_samples) || ...
                    ~isfinite(meta.n_samples) || meta.n_samples < 1 || ...
                    meta.n_samples ~= floor(meta.n_samples)
                error('fem:CorruptBatchFile', ...
                    'Batch file "%s" has invalid n_samples.', batch_path);
            end
            fem.validate_dist_state(meta.dist_state_end, sprintf('batch file "%s"', batch_path));
        end
    
        %% ===============================================================================
    
        function validate_dist_state(dist_state, context_label)
        % VALIDATE_DIST_STATE Enforces Section 2.6 schema (finite scalar phase & rpm).
            if ~isstruct(dist_state) || ~isscalar(dist_state) || ...
                    ~isfield(dist_state, 'phase') || ~isfield(dist_state, 'rpm')
                error('fem:InvalidDistState', ...
                    'Invalid dist_state in %s: must be a scalar struct with fields ''phase'' and ''rpm''.', ...
                    context_label);
            end
            if ~isnumeric(dist_state.phase) || ~isscalar(dist_state.phase) || ~isfinite(dist_state.phase)
                error('fem:InvalidDistState', ...
                    'Invalid dist_state.phase in %s: must be a finite numeric scalar.', context_label);
            end
            if ~isnumeric(dist_state.rpm) || ~isscalar(dist_state.rpm) || ~isfinite(dist_state.rpm)
                error('fem:InvalidDistState', ...
                    'Invalid dist_state.rpm in %s: must be a finite numeric scalar.', context_label);
            end
        end
    
        %% ===============================================================================
    
        function eta_str = format_eta(seconds_val)
        % FORMAT_ETA Formats remaining wall-clock duration in seconds as HH:MM:SS.
            if ~isnumeric(seconds_val) || ~isscalar(seconds_val) || ~isfinite(seconds_val)
                eta_str = '--:--:--';
                return;
            end
            secs = max(0, round(double(seconds_val)));
            hrs = floor(secs / 3600);
            mins = floor(mod(secs, 3600) / 60);
            rem_secs = floor(mod(secs, 60));
            eta_str = sprintf('%02d:%02d:%02d', hrs, mins, rem_secs);
        end

        %% ===============================================================================

        function [node_id, dof_names] = parse_node_spec(spec, arg_name)
            % Normalizes a string/char node ID, a 1-element cellstr, a struct (or
            % cell array of structs) with .node_id/.dof, or an options struct with
            % .forces into a single node_id and 1xM DOF string array.

            entries = {};

            if iscell(spec)
                if isempty(spec)
                    error('%s cannot be empty.', arg_name);
                elseif isscalar(spec) && (ischar(spec{1}) || isstring(spec{1}))
                    spec = spec{1};
                elseif all(cellfun(@isstruct, spec))
                    entries = spec;
                else
                    error('%s cell array must contain a single node ID or struct(s) with .node_id.', arg_name);
                end
            end

            if isempty(entries) && (ischar(spec) || isstring(spec))
                spec_str = strtrim(string(spec));
                if numel(spec_str) ~= 1 || strlength(spec_str) == 0
                    error('%s must specify a single non-empty node ID.', arg_name);
                end
                node_id = spec_str;
                dof_names = ["x", "y", "theta"];
                return;
            end

            if isempty(entries) && isstruct(spec)
                if isfield(spec, 'forces')
                    spec = spec.forces;
                end
                if isempty(spec)
                    error('%s cannot be empty.', arg_name);
                end
                if iscell(spec)
                    entries = spec;
                else
                    entries = num2cell(spec);
                end
            end

            if isempty(entries)
                error('%s must be a node ID string/char, struct, or cell array of structs (got %s).', ...
                    arg_name, class(spec));
            end

            % Extract and validate single node_id and DOF list across struct entries
            all_ids = strings(1, numel(entries));
            dof_list = strings(1, 0);

            for i = 1:numel(entries)
                entry = entries{i};
                if ~isstruct(entry) || ~isfield(entry, 'node_id')
                    error('%s entry %d must be a struct containing a .node_id field.', arg_name, i);
                end
                all_ids(i) = strtrim(string(entry.node_id));

                if isfield(entry, 'dof') && ~isempty(entry.dof)
                    dof_list = [dof_list, reshape(lower(strtrim(string(entry.dof))), 1, [])]; %#ok<AGROW>
                end
            end

            unique_ids = unique(all_ids);
            if numel(unique_ids) ~= 1 || strlength(unique_ids) == 0
                error('%s must reference a single node_id.', arg_name);
            end
            node_id = unique_ids(1);

            if isempty(dof_list)
                dof_names = ["x", "y", "theta"];
            else
                dof_names = dof_list;
            end
        end

        %% ===============================================================================

        function [dof_indices, dof_names] = resolve_node_dofs(mapping, map_ids, node_id, dof_names, role_label)
            % Maps validated DOF names ("x", "y", "theta") to global DOF indices for a single node.
            node_idx = find(strcmp(map_ids, node_id), 1);
            if isempty(node_idx)
                error('%s node "%s" not found in model mapping.', role_label, node_id);
            end

            valid_dofs = ["x", "y", "theta"];
            if any(~ismember(dof_names, valid_dofs))
                bad = dof_names(~ismember(dof_names, valid_dofs));
                error('Invalid DOF "%s" for %s node "%s". Use "x", "y", or "theta".', bad(1), lower(role_label), node_id);
            end

            if numel(unique(dof_names)) ~= numel(dof_names)
                error('Duplicate DOFs specified for %s node "%s".', lower(role_label), node_id);
            end

            node_global_dofs = mapping(node_idx).global_dofs;
            dof_indices = zeros(1, numel(dof_names));
            for i = 1:numel(dof_names)
                switch dof_names(i)
                    case "x"
                        dof_indices(i) = node_global_dofs(1);
                    case "y"
                        dof_indices(i) = node_global_dofs(2);
                    case "theta"
                        dof_indices(i) = node_global_dofs(3);
                end
            end
        end

        %% ===============================================================================

        function [run_dir, run_name_str] = resolve_run_dir(run_or_summary)
            % RESOLVE_RUN_DIR Resolves a batch folder name, path, or run_summary struct
            % to a canonical absolute directory path. Searches relative to the calling
            % script/Live Script first, then fem.m, then pwd, then as a direct path.

            if isstruct(run_or_summary) && isfield(run_or_summary, 'run_dir')
                run_name_str = strtrim(string(run_or_summary.run_dir));
            elseif ischar(run_or_summary) || (isstring(run_or_summary) && isscalar(run_or_summary))
                run_name_str = strtrim(string(run_or_summary));
            else
                error('fem:InvalidRunInput', ...
                    'run_or_summary must be a batch folder name/path or a run_summary struct.');
            end

            if strlength(run_name_str) == 0
                error('fem:InvalidRunInput', 'Batch run folder name cannot be empty.');
            end

            % 1. Resolve calling script's folder (supports .m scripts AND .mlx Live Scripts)
            caller_dir = '';
            tmp_root   = strip(tempdir, 'right', filesep);
            fem_file   = mfilename('fullpath');
            fem_dir    = fileparts(fem_file);
            viz_file   = which('viz');

            % Walk up the call stack past fem.m and viz.m to find the external caller
            st = dbstack('-completenames');
            for k = 2:numel(st)
                f = st(k).file;
                if isempty(f)
                    continue;
                end
                if strcmpi(f, [fem_file '.m']) || strcmpi(f, fem_file) || ...
                        (~isempty(viz_file) && strcmpi(f, viz_file))
                    continue;
                end
                candidate_dir = fileparts(f);
                if ~startsWith(candidate_dir, tmp_root, 'IgnoreCase', true)
                    caller_dir = candidate_dir;
                    break;
                end
            end

            % For Live Scripts (.mlx) or Run Section / F9, query the active Editor file
            if isempty(caller_dir)
                try
                    if matlab.desktop.editor.isEditorAvailable
                        active_file = matlab.desktop.editor.getActiveFilename;
                        if ~isempty(active_file) && isfile(active_file)
                            caller_dir = fileparts(active_file);
                        end
                    end
                catch
                end
            end

            % 2. Build ordered candidate paths
            candidates = {};
            if ~isempty(caller_dir)
                candidates{end+1} = fullfile(caller_dir, char(run_name_str));
            end
            if isempty(caller_dir) || ~strcmpi(caller_dir, fem_dir)
                candidates{end+1} = fullfile(fem_dir, char(run_name_str));
            end
            candidates{end+1} = fullfile(pwd, char(run_name_str));
            candidates{end+1} = char(run_name_str);

            % 3. Select the first existing folder and canonicalize to an absolute path
            run_dir = '';
            for idx = 1:numel(candidates)
                if isfolder(candidates{idx})
                    [ok, attr] = fileattrib(candidates{idx});
                    if ok
                        run_dir = attr.Name;
                    else
                        run_dir = candidates{idx};
                    end
                    break;
                end
            end

            if isempty(run_dir)
                error('fem:BatchDirNotFound', ...
                    'Batch run folder "%s" was not found relative to caller ("%s"), fem.m ("%s"), or pwd ("%s").', ...
                    run_name_str, caller_dir, fem_dir, pwd);
            end
        end

        %% ===============================================================================
        function save_batch_atomic(tmp_path, final_path, payload)
            save(tmp_path, '-struct', 'payload', '-v7.3', '-nocompression');
            movefile(tmp_path, final_path, 'f');
        end

        %% ===============================================================================
    end
end


