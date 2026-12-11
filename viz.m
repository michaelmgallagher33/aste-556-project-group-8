classdef viz
    methods (Static)   
    %% ===============================================================================
        
        function figs = plot_fem_model(model)
        % PLOT_FEM_MODEL Visualizes the geometry, relative element stiffness,
        % and relative nodal mass/inertia distribution across 3 subplots.
        %
        % SYNTAX:
        %   fem.plot_fem_model(model)
        %
        % INPUTS:
        %   model - Struct containing:
        %     .nodes    : Array of node structs (x, y, mass, inertia)
        %     .elements : Array of element structs (nodes, E, A, k_discrete)
        %     .mapping  : Mapping struct containing global_dofs per node
        %
        % OUTPUTS:
        %   Generates a figure window containing 3 subplots:
        %     1. Geometry & Mapping (Node IDs, DOFs, Element IDs)
        %     2. Stiffness Mapping (Line width scaled by element axial/discrete stiffness)
        %     3. Mass Mapping (Bubble size scaled by node mass + rotational inertia)
        %
        % DEPENDENCIES:
        %   None (Built-in MATLAB graphics routines)

        % Extract arrays for cleaner referencing
        nodes = model.nodes;
        elements = model.elements;
        num_elements = length(elements);
        num_nodes = length(nodes);
        node_ids = [nodes.id];
    
        % Color palette
        grey_color    = [0.5, 0.5, 0.5];
        axial_color   = '#F9BE08';
        shear_color   = '#E05A47';
        rot_color     = '#7B68EE';
        mass_color    = '#8A9A5B';
        el_mass_color = '#2E8B57';
        royal_blue    = '#4169E1';
    
        % Precompute element midpoints and properties
        k_ax  = zeros(1, num_elements);
        k_sh  = zeros(1, num_elements);
        k_rot = zeros(1, num_elements);
        m_el  = zeros(1, num_elements);
        el_xm = zeros(1, num_elements);
        el_ym = zeros(1, num_elements);
    
        for i = 1:num_elements
            el = fem.get_element(elements, i);
            n1 = nodes(node_ids == el.nodes(1));
            n2 = nodes(node_ids == el.nodes(2));
            L  = hypot(n2.x - n1.x, n2.y - n1.y);
    
            el_xm(i) = 0.5 * (n1.x + n2.x);
            el_ym(i) = 0.5 * (n1.y + n2.y);
    
            if el.type == "beam" && L > 0
                k_ax(i)  = (el.E * el.A) / L;
                k_sh(i)  = (12 * el.E * el.I) / (L^3);
                k_rot(i) = (4 * el.E * el.I) / L;
                m_el(i)  = el.rho * L;
            elseif el.type == "spring"
                k_ax(i)  = el.k_spring(1);
                k_sh(i)  = el.k_spring(2);
                k_rot(i) = el.k_spring(3);
                m_el(i)  = 0;
            end
        end
    
        node_x = [nodes.x];
        node_y = [nodes.y];
        bbox = [min(node_x), max(node_x), min(node_y), max(node_y)];
    
        % Visual scaling
        ax_widths  = scale_visual(k_ax,  1.2, 6.0, true);
        sh_sizes   = scale_visual(k_sh,  30,  220, true);
        rot_sizes  = scale_visual(k_rot, 60,  360, true);
        m_el_width = scale_visual(m_el,  1.2, 6.0, false);
        m_el_sizes = scale_visual(m_el,  30,  200, false);
    
        % Dynamic figure height based on model size (clamped between 600 and 900 px)
        fig_h = min(max(600, 450 + 18 * (num_elements + num_nodes)), 900);
        fig_w = 1050;
    
        %% Figure 1: Pure Geometry & Mapping
        figs.geom = figure('Name', 'FEM - Geometry and Mapping', 'Position', [50, 80, fig_w, fig_h]);
        ax1 = axes;
        hold(ax1, 'on'); grid(ax1, 'on'); axis(ax1, 'equal');
        title(ax1, 'Geometry and Mapping');
        xlabel(ax1, 'X Position (m)'); ylabel(ax1, 'Y Position (m)');
    
        geom_labels = strings(1, num_elements + num_nodes);
        geom_colors = cell(1, num_elements + num_nodes);
    
        for i = 1:num_elements
            el = fem.get_element(elements, i);
            n1 = nodes(node_ids == el.nodes(1));
            n2 = nodes(node_ids == el.nodes(2));
            plot(ax1, [n1.x, n2.x], [n1.y, n2.y], '-', 'Color', grey_color, 'LineWidth', 1.5);
    
            geom_labels(i) = string(el.id);
            geom_colors{i} = grey_color;
        end
    
        for i = 1:num_nodes
            scatter(ax1, nodes(i).x, nodes(i).y, 50, 'filled', 'MarkerFaceColor', royal_blue);
            dofs = model.mapping(i).global_dofs;
            idx = num_elements + i;
            geom_labels(idx) = sprintf('%s\nDOFs: [%d, %d, %d]', nodes(i).id, dofs(1), dofs(2), dofs(3));
            geom_colors{idx} = royal_blue;
        end
    
        draw_callout_labels(ax1, [el_xm, node_x], [el_ym, node_y], geom_labels, geom_colors, bbox);
        hold(ax1, 'off');
    
        %% Figure 2: Element Stiffness Mapping
        figs.stiffness = figure('Name', 'FEM - Element Stiffness', 'Position', [100, 60, fig_w, fig_h]);
        ax2 = axes;
        hold(ax2, 'on'); grid(ax2, 'on'); axis(ax2, 'equal');
        title(ax2, 'Element Stiffness (Axial, Shear, Rotational)');
        xlabel(ax2, 'X Position (m)'); ylabel(ax2, 'Y Position (m)');
    
        h_ax  = plot(ax2, nan, nan, '-', 'Color', axial_color, 'LineWidth', 3, 'DisplayName', 'Axial (Line Width)');
        h_sh  = scatter(ax2, nan, nan, 70, 'd', 'filled', 'MarkerFaceColor', shear_color, 'DisplayName', 'Shear (Diamond)');
        h_rot = scatter(ax2, nan, nan, 100, 'o', 'MarkerEdgeColor', rot_color, 'LineWidth', 1.5, 'DisplayName', 'Rotational (Ring)');
    
        stiff_labels = strings(1, num_elements);
        stiff_colors = cell(1, num_elements);
    
        for i = 1:num_elements
            el = fem.get_element(elements, i);
            n1 = nodes(node_ids == el.nodes(1));
            n2 = nodes(node_ids == el.nodes(2));
    
            line_style = '-';
            if el.type == "spring", line_style = '--'; end
    
            plot(ax2, [n1.x, n2.x], [n1.y, n2.y], line_style, 'Color', axial_color, 'LineWidth', ax_widths(i), 'HandleVisibility', 'off');
            if k_sh(i) > 0
                scatter(ax2, el_xm(i), el_ym(i), sh_sizes(i), 'd', 'filled', ...
                    'MarkerFaceColor', shear_color, 'MarkerFaceAlpha', 0.75, 'HandleVisibility', 'off');
            end
            if k_rot(i) > 0
                scatter(ax2, el_xm(i), el_ym(i), rot_sizes(i), 'o', ...
                    'MarkerEdgeColor', rot_color, 'LineWidth', 1.5, 'HandleVisibility', 'off');
            end
    
            stiff_labels(i) = sprintf('%s\nAx: %.1e | Sh: %.1e\nRot: %.1e', el.id, k_ax(i), k_sh(i), k_rot(i));
            stiff_colors{i} = grey_color;
        end
    
        for i = 1:num_nodes
            scatter(ax2, nodes(i).x, nodes(i).y, 40, 'filled', 'MarkerFaceColor', royal_blue, 'HandleVisibility', 'off');
        end
    
        legend(ax2, [h_ax, h_sh, h_rot], 'Location', 'southoutside', 'Orientation', 'horizontal', 'FontSize', 9);
        draw_callout_labels(ax2, el_xm, el_ym, stiff_labels, stiff_colors, bbox);
        hold(ax2, 'off');
    
        %% Figure 3: Nodal & Element Mass Mapping
        figs.mass = figure('Name', 'FEM - Nodal & Element Mass', 'Position', [150, 40, fig_w, fig_h]);
        ax3 = axes;
        hold(ax3, 'on'); grid(ax3, 'on'); axis(ax3, 'equal');
        title(ax3, 'Nodal & Element Mass Distribution');
        xlabel(ax3, 'X Position (m)'); ylabel(ax3, 'Y Position (m)');
    
        h_nm = scatter(ax3, nan, nan, 90, 'o', 'filled', 'MarkerFaceColor', mass_color, 'MarkerFaceAlpha', 0.6, 'DisplayName', 'Nodal Mass+Inertia');
        h_em = scatter(ax3, nan, nan, 70, 's', 'filled', 'MarkerFaceColor', el_mass_color, 'MarkerFaceAlpha', 0.7, 'DisplayName', 'Element Mass');
    
        mass_labels = strings(1, num_elements + num_nodes);
        mass_colors = cell(1, num_elements + num_nodes);
    
        for i = 1:num_elements
            el = fem.get_element(elements, i);
            n1 = nodes(node_ids == el.nodes(1));
            n2 = nodes(node_ids == el.nodes(2));
    
            if m_el(i) > 0
                plot(ax3, [n1.x, n2.x], [n1.y, n2.y], '-', 'Color', el_mass_color, 'LineWidth', m_el_width(i), 'HandleVisibility', 'off');
                scatter(ax3, el_xm(i), el_ym(i), m_el_sizes(i), 's', 'filled', ...
                    'MarkerFaceColor', el_mass_color, 'MarkerFaceAlpha', 0.7, 'HandleVisibility', 'off');
                mass_colors{i} = el_mass_color;
            else
                plot(ax3, [n1.x, n2.x], [n1.y, n2.y], '--', 'Color', grey_color, 'LineWidth', 1.0, 'HandleVisibility', 'off');
                mass_colors{i} = grey_color;
            end
            mass_labels(i) = sprintf('%s\nm_el: %.2f kg', el.id, m_el(i));
        end
    
        m_mags = arrayfun(@(n) n.mass + n.inertia, nodes);
        node_sizes = scale_visual(m_mags, 30, 300, false);
    
        for i = 1:num_nodes
            scatter(ax3, nodes(i).x, nodes(i).y, node_sizes(i), 'filled', ...
                'MarkerFaceColor', mass_color, 'MarkerFaceAlpha', 0.6, 'HandleVisibility', 'off');
            scatter(ax3, nodes(i).x, nodes(i).y, 30, 'filled', ...
                'MarkerFaceColor', royal_blue, 'HandleVisibility', 'off');
    
            idx = num_elements + i;
            mass_labels(idx) = sprintf('%s\nM: %.1f kg | I: %.1f', nodes(i).id, nodes(i).mass, nodes(i).inertia);
            mass_colors{idx} = royal_blue;
        end
    
        legend(ax3, [h_nm, h_em], 'Location', 'southoutside', 'Orientation', 'horizontal', 'FontSize', 9);
        draw_callout_labels(ax3, [el_xm, node_x], [el_ym, node_y], mass_labels, mass_colors, bbox);
        hold(ax3, 'off');
        end

        %% ===============================================================================
        function plot_rms(model, options, X_or_batch, X_rms, plot_node_ids)
        % PLOT_RMS Generates a 4-panel figure showing X, Y, and Theta time histories
        % along with an RMS displacement summary bar chart.
        %
        % Supports both in-memory simulation outputs and disk-persisted batch runs
        % generated by fem.run_batched_sim, with an optional final argument specifying
        % a subset of node IDs to plot.
        %
        % SYNTAX (In-Memory Mode):
        %   viz.plot_rms(model, options, X)
        %   viz.plot_rms(model, options, X, X_rms)
        %   viz.plot_rms(model, options, X, plot_node_ids)
        %   viz.plot_rms(model, options, X, X_rms, plot_node_ids)
        %
        % SYNTAX (Batch Mode):
        %   viz.plot_rms(model, run_name)
        %   viz.plot_rms(model, run_name, plot_node_ids)
        %   viz.plot_rms(model, options, run_name)
        %   viz.plot_rms(model, options, run_name, plot_node_ids)
        %   viz.plot_rms(model, options, run_name, X_rms)
        %   viz.plot_rms(model, options, run_name, X_rms, plot_node_ids)
        %
        % Optional Final Argument:
        %   plot_node_ids : Cell array of node IDs, string array, or char vector
        %                   (e.g., {"PM Left Tip", "PM Right Tip"}). Omit or pass []
        %                   to plot all nodes in the model.
    
            mapping = model.mapping;
            n_dof = length(mapping) * 3;
    
            % Helper predicates for flexible argument parsing
            is_node_list = @(arg) iscell(arg) || isstring(arg) || ischar(arg);
            is_batch_ref = @(arg) ischar(arg) || isstring(arg) || ...
                (isstruct(arg) && isfield(arg, 'run_dir'));
    
            is_batch_mode = false;
            batch_ref = [];
            X_rms_override = [];
            node_filter = [];
    
            if nargin < 2
                error('viz:InvalidArguments', ...
                    'Expected at least (model, run_name) or (model, options, X, [X_rms], [plot_node_ids]).');
            elseif nargin == 2
                if is_batch_ref(options)
                    is_batch_mode = true;
                    batch_ref = options;
                else
                    error('viz:InvalidArguments', ...
                        '2-argument syntax requires (model, run_name) or (model, run_summary).');
                end
            elseif nargin == 3
                if is_batch_ref(options)
                    % Shorthand batch mode with node filter: (model, run_name, plot_node_ids)
                    is_batch_mode = true;
                    batch_ref = options;
                    node_filter = X_or_batch;
                elseif is_batch_ref(X_or_batch)
                    % Batch mode: (model, options, run_name)
                    is_batch_mode = true;
                    batch_ref = X_or_batch;
                else
                    % In-memory mode: (model, options, X)
                    is_batch_mode = false;
                end
            elseif nargin == 4
                if is_batch_ref(X_or_batch)
                    is_batch_mode = true;
                    batch_ref = X_or_batch;
                    if ~isempty(X_rms) && is_node_list(X_rms)
                        node_filter = X_rms;
                    else
                        X_rms_override = X_rms;
                    end
                else
                    is_batch_mode = false;
                    if ~isempty(X_rms) && is_node_list(X_rms)
                        node_filter = X_rms;
                    else
                        X_rms_override = X_rms;
                    end
                end
            else % nargin >= 5
                node_filter = plot_node_ids;
                X_rms_override = X_rms;
                if is_batch_ref(X_or_batch)
                    is_batch_mode = true;
                    batch_ref = X_or_batch;
                else
                    is_batch_mode = false;
                end
            end
    
            % Resolve optional node filter to subset of model.mapping
            if ~isempty(node_filter)
                if ~is_node_list(node_filter)
                    error('viz:InvalidNodeList', ...
                        'plot_node_ids must be a cell array of node IDs, a string array, or a char vector.');
                end
                target_ids = strtrim(string(node_filter(:)));
                target_ids = target_ids(strlength(target_ids) > 0);
                if isempty(target_ids)
                    plot_mapping = mapping;
                else
                    all_map_ids = strtrim(string({mapping.node_id}));
                    selected_idx = zeros(1, length(target_ids));
                    for k = 1:length(target_ids)
                        match_idx = find(strcmp(all_map_ids, target_ids(k)), 1);
                        if isempty(match_idx)
                            error('viz:NodeNotFound', ...
                                'Node "%s" was not found in model.mapping. Please check the node name.', target_ids(k));
                        end
                        selected_idx(k) = match_idx;
                    end
                    selected_idx = unique(selected_idx, 'stable');
                    plot_mapping = mapping(selected_idx);
                end
            else
                plot_mapping = mapping;
            end
    
            % Extract DOFs and bar-chart labels for the selected nodes
            n_plot_nodes = length(plot_mapping);
            x_dofs = arrayfun(@(m) m.global_dofs(1), plot_mapping);
            y_dofs = arrayfun(@(m) m.global_dofs(2), plot_mapping);
            theta_dofs = arrayfun(@(m) m.global_dofs(3), plot_mapping);
    
            selected_dofs = zeros(n_plot_nodes * 3, 1);
            dof_labels = strings(n_plot_nodes * 3, 1);
            for i = 1:n_plot_nodes
                dofs_i = plot_mapping(i).global_dofs;
                idx_base = 3 * (i - 1);
                selected_dofs(idx_base + 1) = dofs_i(1);
                selected_dofs(idx_base + 2) = dofs_i(2);
                selected_dofs(idx_base + 3) = dofs_i(3);
                dof_labels(idx_base + 1) = plot_mapping(i).node_id + " (X)";
                dof_labels(idx_base + 2) = plot_mapping(i).node_id + " (Y)";
                dof_labels(idx_base + 3) = plot_mapping(i).node_id + " (\theta)";
            end
    
            colors = lines(n_plot_nodes);
    
            if ~is_batch_mode
                % =============================================================
                % STANDARD IN-MEMORY PLOTTING MODE
                % =============================================================
                X = X_or_batch;
                t = options.t;
    
                if isempty(X_rms_override)
                    X_rms_plot = sqrt(mean(X.^2, 2));
                else
                    X_rms_plot = X_rms_override(:);
                end
    
                figure('Name', 'Dynamic Response Analysis', 'Position', [100, 100, 1200, 900]);
    
                %% Subplot 1: X Displacements
                subplot(2, 2, 1);
                hold on; grid on;
                title('X-Translation Time History');
                xlabel('Time (s)'); ylabel('Displacement (m)');
                has_leg = false;
                for i = 1:n_plot_nodes
                    dof = x_dofs(i);
                    if max(abs(X(dof, :))) > 1e-12
                        plot(t, X(dof, :), 'LineWidth', 1.5, 'Color', colors(i, :), ...
                            'DisplayName', plot_mapping(i).node_id);
                        has_leg = true;
                    end
                end
                if has_leg; legend('Location', 'best'); end
                hold off;
    
                %% Subplot 2: Y Displacements
                subplot(2, 2, 2);
                hold on; grid on;
                title('Y-Translation Time History');
                xlabel('Time (s)'); ylabel('Displacement (m)');
                has_leg = false;
                for i = 1:n_plot_nodes
                    dof = y_dofs(i);
                    if max(abs(X(dof, :))) > 1e-12
                        plot(t, X(dof, :), 'LineWidth', 1.5, 'Color', colors(i, :), ...
                            'DisplayName', plot_mapping(i).node_id);
                        has_leg = true;
                    end
                end
                if has_leg; legend('Location', 'best'); end
                hold off;
    
                %% Subplot 3: Theta Rotations
                subplot(2, 2, 3);
                hold on; grid on;
                title('\Theta-Rotation Time History');
                xlabel('Time (s)'); ylabel('Rotation (rad)');
                has_leg = false;
                for i = 1:n_plot_nodes
                    dof = theta_dofs(i);
                    if max(abs(X(dof, :))) > 1e-12
                        plot(t, X(dof, :), 'LineWidth', 1.5, 'Color', colors(i, :), ...
                            'DisplayName', plot_mapping(i).node_id);
                        has_leg = true;
                    end
                end
                if has_leg; legend('Location', 'best'); end
                hold off;
    
                %% Subplot 4: RMS Summary Bar Chart
                subplot(2, 2, 4);
                n_bar = length(selected_dofs);
                bar(1:n_bar, X_rms_plot(selected_dofs), 'FaceColor', [0.8500 0.3250 0.0980]);
                title('RMS Displacement by Node & DOF');
                xlabel('Degree of Freedom');
                ylabel('X_{RMS} (m, rad)');
                xticks(1:n_bar);
                xticklabels(dof_labels);
                xtickangle(45);
                grid on;
                return;
            end
    
            % =================================================================
            % BATCHED SIMULATION STREAMING MODE
            % =================================================================
            if isstruct(batch_ref) && isempty(X_rms_override) && ...
                    isfield(batch_ref, 'global_X_rms') && ~isempty(batch_ref.global_X_rms)
                X_rms_override = batch_ref.global_X_rms;
            end

            [run_dir, run_name_str] = fem.resolve_run_dir(batch_ref);
    
            % Discover batch_XXXX.mat files via run_manifest.mat (or directory scan fallback)
            manifest_path = fullfile(run_dir, 'run_manifest.mat');
            if exist(manifest_path, 'file') == 2
                m_info = load(manifest_path, 'num_batches', 'n_dofs');
                if isfield(m_info, 'n_dofs') && m_info.n_dofs ~= n_dof
                    error('viz:BatchDofMismatch', ...
                        'Model has %d DOFs, but batch run "%s" was generated with %d DOFs.', ...
                        n_dof, run_name_str, m_info.n_dofs);
                end
                num_batches = m_info.num_batches;
                pad_width = max(4, strlength(string(num_batches)));
                batch_fmt = sprintf('batch_%%0%dd.mat', pad_width);
    
                batch_files = strings(1, num_batches);
                for k = 1:num_batches
                    fpath = fullfile(run_dir, sprintf(batch_fmt, k));
                    if exist(fpath, 'file') ~= 2
                        error('viz:MissingBatchFile', ...
                            'Expected batch file "%s" was not found in "%s".', ...
                            sprintf(batch_fmt, k), run_dir);
                    end
                    batch_files(k) = string(fpath);
                end
            else
                file_list = dir(fullfile(run_dir, 'batch_*.mat'));
                if isempty(file_list)
                    error('viz:NoBatchFiles', ...
                        'No batch_*.mat files found in "%s".', run_dir);
                end
                [~, sort_idx] = sort({file_list.name});
                file_list = file_list(sort_idx);
                num_batches = length(file_list);
                batch_files = strings(1, num_batches);
                for k = 1:num_batches
                    batch_files(k) = string(fullfile(run_dir, file_list(k).name));
                end
            end
    
            % Prepare figure and axes for streaming batch plots
            [~, run_label] = fileparts(run_dir);
            if isempty(run_label)
                run_label = char(run_name_str);
            end
    
            figure('Name', sprintf('Dynamic Response Analysis - %s', run_label), ...
                'Position', [100, 100, 1200, 900]);
    
            ax_x = subplot(2, 2, 1);
            hold(ax_x, 'on'); grid(ax_x, 'on');
            title(ax_x, 'X-Translation Time History');
            xlabel(ax_x, 'Time (s)'); ylabel(ax_x, 'Displacement (m)');
    
            ax_y = subplot(2, 2, 2);
            hold(ax_y, 'on'); grid(ax_y, 'on');
            title(ax_y, 'Y-Translation Time History');
            xlabel(ax_y, 'Time (s)'); ylabel(ax_y, 'Displacement (m)');
    
            ax_th = subplot(2, 2, 3);
            hold(ax_th, 'on'); grid(ax_th, 'on');
            title(ax_th, '\Theta-Rotation Time History');
            xlabel(ax_th, 'Time (s)'); ylabel(ax_th, 'Rotation (rad)');
    
            % Stream batches one at a time (skipping V to minimize memory & I/O)
            total_sum_sq = zeros(n_dof, 1);
            total_n_samples = 0;
    
            has_legend_x = false(1, n_plot_nodes);
            has_legend_y = false(1, n_plot_nodes);
            has_legend_th = false(1, n_plot_nodes);
    
            t_prev_end = [];
            X_prev_end = [];
    
            for k = 1:num_batches
                b = load(char(batch_files(k)), 't', 'X', 'sum_sq', 'n_samples');
    
                t_b = b.t(:)';
                X_b = b.X;
    
                if size(X_b, 1) ~= n_dof
                    error('viz:BatchDofMismatch', ...
                        'Batch %d has %d DOFs, expected %d DOFs.', k, size(X_b, 1), n_dof);
                end
    
                % Accumulate exact global RMS statistics
                if isfield(b, 'sum_sq') && isfield(b, 'n_samples')
                    total_sum_sq = total_sum_sq + b.sum_sq(:);
                    total_n_samples = total_n_samples + b.n_samples;
                else
                    total_sum_sq = total_sum_sq + sum(X_b.^2, 2);
                    total_n_samples = total_n_samples + size(X_b, 2);
                end
    
                % Bridge the boundary seam from batch k-1 to batch k for continuous lines
                if ~isempty(t_prev_end)
                    t_plot = [t_prev_end, t_b];
                    X_plot = [X_prev_end, X_b];
                else
                    t_plot = t_b;
                    X_plot = X_b;
                end
    
                % Plot X displacements
                for i = 1:n_plot_nodes
                    dof = x_dofs(i);
                    if max(abs(X_plot(dof, :))) > 1e-12
                        if ~has_legend_x(i)
                            plot(ax_x, t_plot, X_plot(dof, :), 'LineWidth', 1.5, ...
                                'Color', colors(i, :), 'DisplayName', plot_mapping(i).node_id);
                            has_legend_x(i) = true;
                        else
                            plot(ax_x, t_plot, X_plot(dof, :), 'LineWidth', 1.5, ...
                                'Color', colors(i, :), 'HandleVisibility', 'off');
                        end
                    end
                end
    
                % Plot Y displacements
                for i = 1:n_plot_nodes
                    dof = y_dofs(i);
                    if max(abs(X_plot(dof, :))) > 1e-12
                        if ~has_legend_y(i)
                            plot(ax_y, t_plot, X_plot(dof, :), 'LineWidth', 1.5, ...
                                'Color', colors(i, :), 'DisplayName', plot_mapping(i).node_id);
                            has_legend_y(i) = true;
                        else
                            plot(ax_y, t_plot, X_plot(dof, :), 'LineWidth', 1.5, ...
                                'Color', colors(i, :), 'HandleVisibility', 'off');
                        end
                    end
                end
    
                % Plot Theta rotations
                for i = 1:n_plot_nodes
                    dof = theta_dofs(i);
                    if max(abs(X_plot(dof, :))) > 1e-12
                        if ~has_legend_th(i)
                            plot(ax_th, t_plot, X_plot(dof, :), 'LineWidth', 1.5, ...
                                'Color', colors(i, :), 'DisplayName', plot_mapping(i).node_id);
                            has_legend_th(i) = true;
                        else
                            plot(ax_th, t_plot, X_plot(dof, :), 'LineWidth', 1.5, ...
                                'Color', colors(i, :), 'HandleVisibility', 'off');
                        end
                    end
                end
    
                % Save seam sample and release current batch arrays
                t_prev_end = t_b(end);
                X_prev_end = X_b(:, end);
                clear b t_b X_b t_plot X_plot;
            end
    
            if any(has_legend_x);  legend(ax_x, 'Location', 'best');  end
            if any(has_legend_y);  legend(ax_y, 'Location', 'best');  end
            if any(has_legend_th); legend(ax_th, 'Location', 'best'); end
            hold(ax_x, 'off');
            hold(ax_y, 'off');
            hold(ax_th, 'off');
    
            % Finalize global RMS bar chart
            if ~isempty(X_rms_override)
                X_rms_plot = X_rms_override(:);
            else
                X_rms_plot = sqrt(total_sum_sq / max(1, total_n_samples));
            end
    
            subplot(2, 2, 4);
            n_bar = length(selected_dofs);
            bar(1:n_bar, X_rms_plot(selected_dofs), 'FaceColor', [0.8500 0.3250 0.0980]);
            title('RMS Displacement by Node & DOF');
            xlabel('Degree of Freedom');
            ylabel('X_{RMS} (m, rad)');
            xticks(1:n_bar);
            xticklabels(dof_labels);
            xtickangle(45);
            grid on;
        end
    
        %% =============================================================================== 
        function plot_mode_shapes(model, filter_arg, participation_pct)
        % PLOT_MODE_SHAPES Plots mode shapes overlaid on the undeformed structure
        % with nodal rotation indicators, effective mass percentages, and top
        % participating elements by modal strain energy.
        %
        % SYNTAX:
        %   viz.plot_mode_shapes(model)
        %   viz.plot_mode_shapes(model, freq_list)
        %   viz.plot_mode_shapes(model, node_names)
        %   viz.plot_mode_shapes(model, node_names, participation_pct)
        %
        % Optional filter_arg:
        %   [] or omitted        - Plot all modes.
        %   numeric vector       - List of target frequencies (Hz). Plots the closest
        %                          mode to each frequency in the order listed.
        %   string / cellstr     - Plot only modes where the combined modal kinetic
        %                          energy participation of the listed nodes is >=
        %                          participation_pct.
        %
        % Optional participation_pct (used when filter_arg is node names):
        %   scalar in [0, 100]   - Minimum combined participation percentage (default: 90).
        if nargin < 2
            filter_arg = [];
        end
        if nargin < 3 || isempty(participation_pct)
            participation_pct = 90;
        end
    
        fn = model.fn;
        modes = model.modes;
        nodes = model.nodes;
        elements = model.elements;
        num_nodes = length(nodes);
        num_elements = length(elements);
        num_modes_total = size(modes, 2);
        mapping = model.mapping;
        node_ids = [nodes.id];
    
        is_node_filter = false;
        mode_node_part_pct = [];
    
        if isempty(filter_arg)
            modes_to_plot = 1:length(fn);
        elseif isnumeric(filter_arg)
            if ~isvector(filter_arg) || any(~isfinite(filter_arg))
                error('Numeric freq_list must be a finite 1D vector of target frequencies (Hz).');
            end
            freq_list = filter_arg(:);
            modes_to_plot = zeros(1, length(freq_list));
            for k = 1:length(freq_list)
                [~, min_idx] = min(abs(fn - freq_list(k)));
                modes_to_plot(k) = min_idx;
            end
        elseif isstring(filter_arg) || ischar(filter_arg) || iscellstr(filter_arg) || ...
               (iscell(filter_arg) && all(cellfun(@(c) ischar(c) || isstring(c), filter_arg)))
            is_node_filter = true;
    
            if ~isnumeric(participation_pct) || ~isscalar(participation_pct) || ...
               ~isfinite(participation_pct) || participation_pct < 0 || participation_pct > 100
                error('participation_pct must be a finite numeric scalar between 0 and 100.');
            end
    
            % Resolve selected node names to their global DOFs
            selected_names = string(filter_arg);
            selected_names = strtrim(selected_names(:));
            all_map_ids = strtrim(string({mapping.node_id}));
    
            sel_dofs = [];
            for k = 1:length(selected_names)
                match_idx = find(strcmp(all_map_ids, selected_names(k)), 1);
                if isempty(match_idx)
                    error('viz:NodeNotFound', ...
                        'Node "%s" was not found in model.mapping. Please check the node name.', selected_names(k));
                end
                sel_dofs = [sel_dofs, mapping(match_idx).global_dofs]; %#ok<AGROW>
            end
            sel_dofs = unique(sel_dofs);
    
            % Calculate combined modal kinetic energy participation (%) per mode
            mode_node_part_pct = zeros(1, num_modes_total);
            has_M = isfield(model, 'M') && ~isempty(model.M);
    
            for m = 1:num_modes_total
                phi_m = modes(:, m);
                if has_M
                    M_phi = model.M * phi_m;
                    total_ke = phi_m' * M_phi;
                    if total_ke > 1e-12
                        sel_ke = phi_m(sel_dofs)' * M_phi(sel_dofs);
                        mode_node_part_pct(m) = (sel_ke / total_ke) * 100;
                    end
                else
                    total_norm_sq = sum(phi_m.^2);
                    if total_norm_sq > 1e-12
                        mode_node_part_pct(m) = (sum(phi_m(sel_dofs).^2) / total_norm_sq) * 100;
                    end
                end
            end
    
            modes_to_plot = find(mode_node_part_pct >= participation_pct);
            if isempty(modes_to_plot)
                warning('No modes found where the selected nodes have combined participation >= %.1f%% (max observed: %.1f%%).', ...
                    participation_pct, max(mode_node_part_pct));
                return;
            end
        else
            error('Second argument must be empty, a numeric list of frequencies, or a list of node names.');
        end
    
        bg_grey = [0.7 0.7 0.7];
        moss_green = '#8A9A5B';
        
        x_vals = [nodes.x];
        y_vals = [nodes.y];
        max_dim = max(max(x_vals) - min(x_vals), max(y_vals) - min(y_vals));
        if max_dim == 0; max_dim = 1; end 
        
        target_disp = 0.15 * max_dim; 
        rot_line_len = 0.10 * max_dim; 
        
        % Pre-extract element IDs and strain energy availability
        el_ids = strings(1, num_elements);
        for e = 1:num_elements
            el = fem.get_element(elements, e);
            el_ids(e) = string(el.id);
        end
        has_strain_energy = isfield(model, 'element_strain_energy_pct') && ...
                            ~isempty(model.element_strain_energy_pct) && ...
                            num_elements > 0;
        
        % Pre-extract translational DOFs
        trans_dofs = zeros(1, 2 * length(mapping));
        for k = 1:length(mapping)
            trans_dofs(2*k-1 : 2*k) = mapping(k).global_dofs(1:2);
        end
        
        % Compute global bounding box across ALL mode shapes (even unplotted modes)
        global_xmin = min(x_vals);
        global_xmax = max(x_vals);
        global_ymin = min(y_vals);
        global_ymax = max(y_vals);
        
        scale_factors = zeros(1, num_modes_total);
        for m = 1:num_modes_total
            mode_vec = modes(:, m);
            max_trans_val = max(abs(mode_vec(trans_dofs)));
            if max_trans_val > 1e-12
                sf = target_disp / max_trans_val;
            else
                sf = 0;
            end
            scale_factors(m) = sf;
            
            for n = 1:num_nodes
                dofs = mapping(n).global_dofs;
                dx_n = nodes(n).x + mode_vec(dofs(1)) * sf;
                dy_n = nodes(n).y + mode_vec(dofs(2)) * sf;
                th_n = mode_vec(dofs(3)) * sf;
                
                rot_dx = abs((rot_line_len / 2) * cos(th_n));
                rot_dy = abs((rot_line_len / 2) * sin(th_n));
                
                global_xmin = min(global_xmin, dx_n - rot_dx);
                global_xmax = max(global_xmax, dx_n + rot_dx);
                global_ymin = min(global_ymin, dy_n - rot_dy);
                global_ymax = max(global_ymax, dy_n + rot_dy);
            end
        end
        
        % Apply uniform padding and reserve space on the left for the strain energy box
        span_x = global_xmax - global_xmin;
        span_y = global_ymax - global_ymin;
        if span_x < 1e-12; span_x = max_dim; end
        if span_y < 1e-12; span_y = max_dim; end
        
        right_pad = 0.08 * span_x;
        y_pad = 0.10 * span_y;
        if has_strain_energy
            left_pad = max(0.60 * span_x, 0.50 * span_y);
        else
            left_pad = 0.08 * span_x;
        end
        
        fixed_xlim = [global_xmin - left_pad, global_xmax + right_pad];
        fixed_ylim = [global_ymin - y_pad, global_ymax + y_pad];
        
        % Fixed per-tile pixel dimensions so single and multi-mode plots match in size
        tile_w = 500;
        tile_h = 380;
        outer_pad = 30;
        tile_gap = 20;
        
        screen_sz = get(0, 'ScreenSize');
        avail_w = max(tile_w + 2 * outer_pad, screen_sz(3) - 100);
        avail_h = max(tile_h + 2 * outer_pad, screen_sz(4) - 140);
        
        max_cols = max(1, floor((avail_w - 2 * outer_pad + tile_gap) / (tile_w + tile_gap)));
        max_rows = max(1, floor((avail_h - 2 * outer_pad + tile_gap) / (tile_h + tile_gap)));
        max_per_fig = max_cols * max_rows;
        
        num_plots = length(modes_to_plot);
        num_figs = ceil(num_plots / max_per_fig);
        
        for fig_idx = 1:num_figs
            idx_start = (fig_idx - 1) * max_per_fig + 1;
            idx_end = min(fig_idx * max_per_fig, num_plots);
            page_modes = modes_to_plot(idx_start:idx_end);
            k_fig = length(page_modes);
            
            n_cols_fig = min(max_cols, ceil(sqrt(k_fig)));
            n_rows_fig = ceil(k_fig / n_cols_fig);
            if n_rows_fig > max_rows
                n_rows_fig = max_rows;
                n_cols_fig = ceil(k_fig / n_rows_fig);
            end
            
            fig_w = n_cols_fig * tile_w + max(0, n_cols_fig - 1) * tile_gap + 2 * outer_pad;
            fig_h = n_rows_fig * tile_h + max(0, n_rows_fig - 1) * tile_gap + 2 * outer_pad;
            fig_x = max(20, round((screen_sz(3) - fig_w) / 2));
            fig_y = max(60, round((screen_sz(4) - fig_h) / 2));
            
            if num_figs > 1
                fig_name = sprintf('Mode Shapes (%d of %d)', fig_idx, num_figs);
            else
                fig_name = 'Mode Shapes';
            end
            
            figure('Name', fig_name, 'Position', [fig_x, fig_y, fig_w, fig_h]);
            t_layout = tiledlayout(n_rows_fig, n_cols_fig, ...
                'TileSpacing', 'compact', 'Padding', 'compact'); %#ok<NASGU>
            
            for i = 1:k_fig
                m_idx = page_modes(i);
                mode_vec = modes(:, m_idx);
                scale_factor = scale_factors(m_idx);
                
                nexttile;
                hold on; grid on; axis equal;
                
                % Title Generation with Effective Mass Percentage
                title_str = sprintf('Mode %d: %.3f Hz', m_idx, fn(m_idx));
                if isfield(model, 'effective_mass_pct') && ~isempty(model.effective_mass_pct)
                    emp = model.effective_mass_pct(m_idx, :);
                    title_str = [title_str, sprintf('\nEff Mass %% [X:%.1f, Y:%.1f, \\theta:%.1f]', emp(1), emp(2), emp(3))];
                end
                title(title_str);
                
                for e = 1:num_elements
                    el = fem.get_element(elements, e);
                    n1_idx = find(node_ids == el.nodes(1));
                    n2_idx = find(node_ids == el.nodes(2));
                    
                    plot([nodes(n1_idx).x, nodes(n2_idx).x], ...
                         [nodes(n1_idx).y, nodes(n2_idx).y], ...
                         'Color', bg_grey, 'LineWidth', 1);
                end
                for n = 1:num_nodes
                    scatter(nodes(n).x, nodes(n).y, 20, 'MarkerEdgeColor', bg_grey, 'MarkerFaceColor', bg_grey);
                end
                
                def_x = zeros(1, num_nodes);
                def_y = zeros(1, num_nodes);
                def_theta = zeros(1, num_nodes);
                
                for n = 1:num_nodes
                    dofs = mapping(n).global_dofs;
                    def_x(n) = nodes(n).x + mode_vec(dofs(1)) * scale_factor;
                    def_y(n) = nodes(n).y + mode_vec(dofs(2)) * scale_factor;
                    def_theta(n) = mode_vec(dofs(3)) * scale_factor; 
                end
                
                for e = 1:num_elements
                    el = fem.get_element(elements, e);
                    n1_idx = find(node_ids == el.nodes(1));
                    n2_idx = find(node_ids == el.nodes(2));
                    
                    if el.type == "spring"
                        line_style = '--';
                    else
                        line_style = '-';
                    end
                    
                    plot([def_x(n1_idx), def_x(n2_idx)], ...
                         [def_y(n1_idx), def_y(n2_idx)], ...
                         line_style, 'Color', moss_green, 'LineWidth', 2);
                end
                
                for n = 1:num_nodes
                    scatter(def_x(n), def_y(n), 40, 's', 'MarkerEdgeColor', moss_green, 'MarkerFaceColor', moss_green);
                    
                    theta = def_theta(n);
                    dx = (rot_line_len/2) * cos(theta);
                    dy = (rot_line_len/2) * sin(theta);
                    
                    plot([def_x(n) - dx, def_x(n) + dx], ...
                         [def_y(n) - dy, def_y(n) + dy], ...
                         'k-', 'LineWidth', 1.5);
                end
                
                % Lock all mode plots to the unified global bounds
                xlim(fixed_xlim);
                ylim(fixed_ylim);
                
                % Display top 10 elements by modal strain energy on the left side
                if has_strain_energy
                    strain_row = model.element_strain_energy_pct(m_idx, :);
                    [sorted_pct, sort_el_idx] = sort(strain_row, 'descend');
                    top_k = min(10, num_elements);
                    
                    box_lines = cell(top_k + 1, 1);
                    box_lines{1} = 'Top Strain Energy:';
                    for r = 1:top_k
                        box_lines{r + 1} = sprintf('%d. %s: %.1f%%', ...
                            r, el_ids(sort_el_idx(r)), sorted_pct(r));
                    end
                    
                    text(0.02, 0.98, box_lines, ...
                        'Units', 'normalized', ...
                        'VerticalAlignment', 'top', ...
                        'HorizontalAlignment', 'left', ...
                        'BackgroundColor', [1 1 1], ...
                        'EdgeColor', [0.4 0.4 0.4], ...
                        'FontSize', 7.5, ...
                        'Margin', 4, ...
                        'Interpreter', 'none');
                end
                
                hold off;
            end
        end
    end

        %% =============================================================================== 
        function plot_pointing_error_requirement(pointing_summary, time_scale, time_range)
            % PLOT_POINTING_ERROR_REQUIREMENT Plots system pointing error vs requirement
            % and evaluates window compliance over an optional time scale and range.
            %
            % SYNTAX:
            %   viz.plot_pointing_error_requirement(pointing_summary)
            %   viz.plot_pointing_error_requirement(pointing_summary, time_scale)
            %   viz.plot_pointing_error_requirement(pointing_summary, time_scale, time_range)
            %
            % INPUTS:
            %   pointing_summary : Struct returned by fem.summarize_batched_pointing_error
            %   time_scale       : (Optional) 'sec' (default), 'min', 'hrs', or 'days'
            %   time_range       : (Optional) [t_start, t_end] in time_scale units.
            %                      Omit or pass [] to plot the full simulation.

            % --- 1. Validate pointing_summary ---
            if nargin < 1 || ~isstruct(pointing_summary)
                error('viz:InvalidPointingSummary', ...
                    'First argument must be a pointing_summary struct from fem.summarize_batched_pointing_error.');
            end

            req_fields = {'bin_t', 'bin_max_err', 'win_start', 'win_end', 'win_max_err'};
            for f = 1:numel(req_fields)
                if ~isfield(pointing_summary, req_fields{f})
                    error('viz:InvalidPointingSummary', ...
                        'pointing_summary is missing required field "%s".', req_fields{f});
                end
            end

            % --- 2. Resolve time_scale ---
            if nargin < 2 || isempty(time_scale)
                time_scale = 'sec';
            end
            scale_key = lower(strtrim(char(string(time_scale))));
            switch scale_key
                case 'sec'
                    scale_factor = 1;
                    x_label      = 'Time (s)';
                case 'min'
                    scale_factor = 60;
                    x_label      = 'Time (min)';
                case 'hrs'
                    scale_factor = 3600;
                    x_label      = 'Time (hrs)';
                case 'days'
                    scale_factor = 86400;
                    x_label      = 'Time (days)';
                otherwise
                    error('viz:InvalidTimeScale', ...
                        'time_scale must be ''sec'', ''min'', ''hrs'', or ''days'' (got "%s").', scale_key);
            end

            % --- 3. Extract & Scale Summary Data ---
            if isfield(pointing_summary, 'threshold') && ~isempty(pointing_summary.threshold)
                threshold = pointing_summary.threshold;
            else
                threshold = 1.88e-3;
            end

            if isfield(pointing_summary, 'window_size') && ~isempty(pointing_summary.window_size)
                window_size = pointing_summary.window_size;
            else
                window_size = pointing_summary.win_end(1) - pointing_summary.win_start(1);
            end

            t_all         = pointing_summary.bin_t(:).' / scale_factor;
            err_all       = pointing_summary.bin_max_err(:).';
            win_start_all = pointing_summary.win_start(:).' / scale_factor;
            win_end_all   = pointing_summary.win_end(:).' / scale_factor;
            win_max_all   = pointing_summary.win_max_err(:).';

            has_dist_hz = isfield(pointing_summary, 'bin_dist_hz') && ...
                ~isempty(pointing_summary.bin_dist_hz);
            if has_dist_hz
                dist_hz_all = pointing_summary.bin_dist_hz(:).';
                if numel(dist_hz_all) ~= numel(t_all)
                    error('viz:InvalidPointingSummary', ...
                        'pointing_summary.bin_dist_hz length (%d) must match bin_t length (%d).', ...
                        numel(dist_hz_all), numel(t_all));
                end
            end

            % --- 4. Apply Optional time_range Filter ---
            if nargin >= 3 && ~isempty(time_range)
                if ~isnumeric(time_range) || numel(time_range) ~= 2 || ...
                        any(~isfinite(time_range)) || time_range(1) >= time_range(2)
                    error('viz:InvalidTimeRange', ...
                        'time_range must be a finite 2-element vector [t_start, t_end] with t_start < t_end.');
                end
                t_start = time_range(1);
                t_end   = time_range(2);

                bin_mask = (t_all >= t_start) & (t_all <= t_end);
                win_mask = (win_end_all > t_start) & (win_start_all < t_end);

                if ~any(win_mask)
                    error('viz:EmptyTimeRange', ...
                        'No simulation data falls within time_range [%.4g, %.4g] (%s).', ...
                        t_start, t_end, scale_key);
                end

                t_plot        = t_all(bin_mask);
                err_plot      = err_all(bin_mask);
                if has_dist_hz
                    dist_hz_plot = dist_hz_all(bin_mask);
                end
                window_starts = max(win_start_all(win_mask), t_start);
                window_ends   = min(win_end_all(win_mask), t_end);
                win_max_err   = win_max_all(win_mask);
                x_lim         = [t_start, t_end];
            else
                t_plot        = t_all;
                err_plot      = err_all;
                if has_dist_hz
                    dist_hz_plot = dist_hz_all;
                end
                window_starts = win_start_all;
                window_ends   = win_end_all;
                win_max_err   = win_max_all;
                x_lim         = [window_starts(1), window_ends(end)];
            end

            % Compute compliance strictly over the selected timespan
            meets_req      = double(win_max_err <= threshold);
            compliance_pct = mean(meets_req) * 100;

            % --- 5. Labels & Figure Name ---
            if isfield(pointing_summary, 'bin_dt') && ~isempty(pointing_summary.bin_dt)
                trace_label = sprintf('Peak System Error (%g s bins)', pointing_summary.bin_dt);
            else
                trace_label = 'Peak System Error (Envelope)';
            end

            fig_name = 'Optical Pointing Error vs Requirement';
            if isfield(pointing_summary, 'run_dir') && ~isempty(pointing_summary.run_dir)
                [~, run_label] = fileparts(char(pointing_summary.run_dir));
                if ~isempty(run_label)
                    fig_name = sprintf('%s - %s', fig_name, run_label);
                end
            end

            % --- 6. Plotting ---
            figure('Name', fig_name, 'Position', [150, 150, 1000, 700]);

            % Top Plot: Error over time (with optional Disturbance Frequency on right axis)
            ax1 = subplot(2, 1, 1);
            if has_dist_hz
                yyaxis(ax1, 'left');
            end
            hold(ax1, 'on');
            grid(ax1, 'on');
            plot(ax1, t_plot, err_plot, 'b', 'LineWidth', 1.5, 'DisplayName', trace_label);
            yline(ax1, threshold, 'r--', 'LineWidth', 2, ...
                'DisplayName', sprintf('Requirement (%.2e arcsec)', threshold));
            ylabel(ax1, 'Absolute Error (arcsec)');

            if has_dist_hz
                ax1.YColor = [0, 0, 1];

                yyaxis(ax1, 'right');
                dist_color = [0.8500, 0.3250, 0.0980];
                plot(ax1, t_plot, dist_hz_plot, '-', 'Color', dist_color, ...
                    'LineWidth', 1.5, 'DisplayName', 'Disturbance Frequency (Hz)');
                ylabel(ax1, 'Disturbance Frequency (Hz)');
                ax1.YColor = dist_color;

                % Scale right y-axis cleanly to fit the full vertical space
                valid_hz = dist_hz_plot(isfinite(dist_hz_plot));
                if ~isempty(valid_hz)
                    f_min = min(valid_hz);
                    f_max = max(valid_hz);
                    if f_max > f_min
                        f_pad = 0.05 * (f_max - f_min);
                    else
                        f_pad = max(0.1 * abs(f_min), 1);
                    end
                    ylim(ax1, [max(0, f_min - f_pad), f_max + f_pad]);
                end

                yyaxis(ax1, 'left');
            end

            xlim(ax1, x_lim);
            title(ax1, 'Overall System Pointing Error Over Time');
            xlabel(ax1, x_label);
            legend(ax1, 'Location', 'best');
            hold(ax1, 'off');

            % Bottom Plot: Window Compliance
            subplot(2, 1, 2);
            hold on; grid on;

            stairs([window_starts, window_ends(end)], [meets_req, meets_req(end)], 'k', 'LineWidth', 1.5);

            pass_idx = find(meets_req == 1);
            if ~isempty(pass_idx)
                px = [window_starts(pass_idx); window_ends(pass_idx); ...
                      window_ends(pass_idx);   window_starts(pass_idx)];
                py = repmat([0; 0; 1; 1], 1, numel(pass_idx));
                patch(px, py, 'g', 'FaceAlpha', 0.2, 'EdgeColor', 'none');
            end

            fail_idx = find(meets_req == 0);
            if ~isempty(fail_idx)
                fx = [window_starts(fail_idx); window_ends(fail_idx); ...
                      window_ends(fail_idx);   window_starts(fail_idx)];
                fy = repmat([0; 0; 1; 1], 1, numel(fail_idx));
                patch(fx, fy, 'r', 'FaceAlpha', 0.2, 'EdgeColor', 'none');
            end

            xlim(x_lim);
            ylim([-0.2, 1.2]);
            yticks([0, 1]);
            yticklabels({'Fail', 'Pass'});
            title(sprintf('Requirement Compliance (%g-Second Windows)', window_size));
            xlabel(x_label);
            ylabel('Compliance Status');

            text_x = mean(x_lim);
            text(text_x, 0.5, sprintf('Total Compliance: %.1f%%', compliance_pct), ...
                'FontSize', 14, 'FontWeight', 'bold', 'HorizontalAlignment', 'center', ...
                'BackgroundColor', 'w', 'EdgeColor', 'k');

            hold off;
        end

        %% =============================================================================== 
            function rms_vs_freq(model, in_nodes, out_nodes, f_dist, pointing_summary, time_range)
            % RMS_VS_FREQ Plot RMS displacement vs. disturbance frequency for
            % selected output nodes driven by selected input disturbance nodes,
            % with an optional pointing_summary overlay.
            %
            % Usage:
            %   viz.rms_vs_freq(model, in_nodes, out_nodes, f_dist)
            %   viz.rms_vs_freq(model, in_nodes, out_nodes, f_dist, pointing_summary)
            %   viz.rms_vs_freq(model, in_nodes, out_nodes, f_dist, pointing_summary, time_range)
            %
            % Inputs:
            %   model            - FEM model structure/object accepted by fem.build_state_space
            %   in_nodes         - Nx2 cell array: {node_name, dofs; ...}
            %   out_nodes        - Mx2 cell array: {node_name, dofs; ...}
            %   f_dist           - 1xK vector of disturbance frequencies [Hz]
            %   pointing_summary - (Optional) Batched pointing error summary struct from
            %                      fem.summarize_batched_pointing_error (default: [])
            %   time_range       - (Optional) [t_start, t_end] time span in seconds to
            %                      filter pointing_summary bins before plotting (default: [])
        
            arguments
                model
                in_nodes         (:, 2) cell
                out_nodes        (:, 2) cell
                f_dist           (1, :) double {mustBePositive}
                pointing_summary = []
                time_range       double = []
            end
        
            % 0. Validate and unpack optional pointing_summary and time_range
            has_pointing   = ~isempty(pointing_summary);
            has_time_range = ~isempty(time_range);
        
            if has_time_range
                if numel(time_range) ~= 2 || any(~isfinite(time_range)) || time_range(2) < time_range(1)
                    error('viz:InvalidTimeRange', ...
                        'time_range must be a finite 2-element vector [t_start, t_end] with t_start <= t_end.');
                end
                if ~has_pointing
                    warning('viz:UnusedTimeRange', ...
                        'time_range was provided without a pointing_summary and will be ignored.');
                end
            end
        
            if has_pointing
                if ~(isstruct(pointing_summary) && isscalar(pointing_summary))
                    error('viz:InvalidPointingSummary', ...
                        'pointing_summary must be a scalar struct or empty.');
                end
                if ~isfield(pointing_summary, 'bin_dist_hz') || isempty(pointing_summary.bin_dist_hz)
                    error('viz:MissingDistFreq', ...
                        'pointing_summary must contain a non-empty ''bin_dist_hz'' field.');
                end
                if ~isfield(pointing_summary, 'bin_max_err') || isempty(pointing_summary.bin_max_err)
                    error('viz:MissingBinMaxErr', ...
                        'pointing_summary must contain a non-empty ''bin_max_err'' field.');
                end
        
                f_pts   = double(pointing_summary.bin_dist_hz(:));
                pts_rms = abs(double(pointing_summary.bin_max_err(:))) / sqrt(2);
        
                if numel(pts_rms) ~= numel(f_pts)
                    error('viz:PointingSummarySizeMismatch', ...
                        'Length of pointing_summary.bin_dist_hz (%d) does not match bin_max_err (%d).', ...
                        numel(f_pts), numel(pts_rms));
                end
        
                valid_mask = isfinite(f_pts) & isfinite(pts_rms) & (f_pts > 0) & (pts_rms > 0);
        
                if has_time_range
                    if ~isfield(pointing_summary, 'bin_t') || isempty(pointing_summary.bin_t)
                        error('viz:MissingBinTime', ...
                            'pointing_summary must contain a non-empty ''bin_t'' field when time_range is specified.');
                    end
                    t_pts = double(pointing_summary.bin_t(:));
                    if numel(t_pts) ~= numel(f_pts)
                        error('viz:PointingSummarySizeMismatch', ...
                            'Length of pointing_summary.bin_t (%d) does not match bin_dist_hz (%d).', ...
                            numel(t_pts), numel(f_pts));
                    end
                    valid_mask = valid_mask & isfinite(t_pts) & ...
                        (t_pts >= time_range(1)) & (t_pts <= time_range(2));
                end
        
                % Filter to valid bins and sort by disturbance frequency
                f_pts = f_pts(valid_mask);
                pts_rms = pts_rms(valid_mask);
                [f_pts, sort_idx] = sort(f_pts);
                pts_rms = pts_rms(sort_idx);
            end
        
            % 1. Normalize node/DOF definitions (handles ['x','y'], ["x","y"], "theta", etc.)
            in_spec  = viz.parse_node_table(in_nodes);
            out_spec = viz.parse_node_table(out_nodes);
        
            % 2. Build combined state-space model from single-node fem.build_state_space calls
            [~, out_groups] = viz.flatten_node_spec(out_spec);
        
            first_in  = struct('node_id', in_spec(1).name,  'dof', in_spec(1).dofs);
            first_out = struct('node_id', out_spec(1).name, 'dof', out_spec(1).dofs);
            base_sys  = fem.build_state_space(model, first_in, first_out);
        
            B_cells = cell(1, numel(in_spec));
            B_cells{1} = base_sys.B;
            for i = 2:numel(in_spec)
                in_i = struct('node_id', in_spec(i).name, 'dof', in_spec(i).dofs);
                tmp  = fem.build_state_space(model, in_i, first_out);
                B_cells{i} = tmp.B;
            end
        
            C_cells = cell(numel(out_spec), 1);
            C_cells{1} = base_sys.C;
            for j = 2:numel(out_spec)
                out_j = struct('node_id', out_spec(j).name, 'dof', out_spec(j).dofs);
                tmp   = fem.build_state_space(model, first_in, out_j);
                C_cells{j} = tmp.C;
            end
        
            B_all = horzcat(B_cells{:});
            C_all = vertcat(C_cells{:});
            sys = struct( ...
                'A', base_sys.A, ...
                'B', B_all, ...
                'C', C_all, ...
                'D', zeros(size(C_all, 1), size(B_all, 2)) ...
                );
        
            % 3. Compute frequency response and node-level RMS across f_dist
            H = viz.eval_frf(sys, f_dist);
            rms_matrix = viz.compute_node_rms(H, out_groups, numel(f_dist));
        
            % 4. Order curves so largest is plotted first (back) and smallest last (front)
            peak_rms = max(rms_matrix, [], 2);
            [~, plot_order] = sort(peak_rms, 'descend');
        
            % 5. Plot RMS vs. frequency
            fig = figure('Name', 'RMS Response vs. Disturbance Frequency', 'Color', 'w');
            ax = axes(fig);
        
            if has_pointing
                yyaxis(ax, 'left');
            end
            hold(ax, 'on');
        
            labels = viz.build_legend_labels(out_spec);
            for k = 1:numel(plot_order)
                idx = plot_order(k);
                plot(ax, f_dist, rms_matrix(idx, :), ...
                    'LineWidth', 1.5, ...
                    'DisplayName', labels(idx));
            end
        
            ax.YScale = 'log';
            ylabel(ax, 'x_{rms}');
        
            if has_pointing
                yyaxis(ax, 'right');
                hold(ax, 'on');
                if ~isempty(f_pts)
                    if has_time_range
                        pts_label = sprintf('Pointing Error RMS (%.4g–%.4g hrs)', ...
                            time_range(1)/3600, time_range(2)/3600);
                    else
                        pts_label = 'Pointing Error RMS (est. from bin_max_err)';
                    end
                    plot(ax, f_pts, pts_rms, '--', ...
                        'LineWidth', 1.75, ...
                        'DisplayName', pts_label);
                else
                    warning('viz:EmptyPointingBins', ...
                        'No positive finite pointing_summary bins available to plot in the selected range.');
                end
                ax.YScale = 'log';
                ylabel(ax, 'Pointing Error RMS (arcsec)');
                yyaxis(ax, 'left');
            end
        
            grid(ax, 'on');
            xlabel(ax, 'Disturbance Frequency (Hz)');
            title(ax, 'Node RMS Response vs. Disturbance Frequency');
            legend(ax, 'Location', 'best', 'Interpreter', 'none');
            hold(ax, 'off');
        end
        %% =============================================================================== 
   end
        
        methods (Static, Access = private)
            function spec = parse_node_table(node_cell)
                % Normalize Nx2 cell array {node_name, dofs} into a struct array.
                n = size(node_cell, 1);
                spec = repmat(struct('name', "", 'dofs', strings(1, 0)), n, 1);
                for i = 1:n
                    spec(i).name = string(node_cell{i, 1});
                    spec(i).dofs = viz.parse_dofs(node_cell{i, 2});
                end
            end

            function dofs = parse_dofs(dof_raw)
                % Handle string arrays (["x","y"]), scalars ("theta"), cell arrays,
                % and concatenated char vectors like ['x','y'] -> 'xy'.
                multi_char_dofs = ["theta", "phi", "psi", "rx", "ry", "rz", "tx", "ty", "tz"];

                if isstring(dof_raw)
                    dofs = reshape(strtrim(dof_raw), 1, []);
                elseif iscell(dof_raw)
                    dofs = reshape(strtrim(string(dof_raw)), 1, []);
                elseif ischar(dof_raw)
                    s = lower(strtrim(string(dof_raw)));
                    if any(s == multi_char_dofs) || strlength(s) == 1
                        dofs = string(strtrim(dof_raw));
                    else
                        % Split concatenated single-character DOFs (e.g., ['x','y'] -> 'xy')
                        dofs = string(num2cell(char(strtrim(dof_raw))));
                    end
                else
                    error('viz:InvalidDOF', 'Unsupported DOF specification type: %s', class(dof_raw));
                end
            end

            function [flat_list, groups] = flatten_node_spec(spec)
                % Expand struct array into a flat Mx2 cell array {node_name, single_dof}
                % and record which channel indices belong to each node entry.
                n_nodes = numel(spec);
                groups = cell(n_nodes, 1);
                flat_list = cell(0, 2);
                cursor = 1;

                for i = 1:n_nodes
                    dofs = spec(i).dofs;
                    count = numel(dofs);
                    for j = 1:count
                        flat_list(end + 1, :) = {spec(i).name, dofs(j)}; %#ok<AGROW>
                    end
                    groups{i} = cursor:(cursor + count - 1);
                    cursor = cursor + count;
                end
            end

            function H = eval_frf(sys, f_dist)
                % Evaluate frequency response matrix H(j*w) of size [n_out, n_in, n_freq].
                omega = 2 * pi * f_dist;

                if isa(sys, 'DynamicSystem')
                    H = freqresp(sys, omega);
                elseif isstruct(sys) && all(isfield(sys, {'A', 'B', 'C', 'D'}))
                    n_out  = size(sys.C, 1);
                    n_in   = size(sys.B, 2);
                    n_freq = numel(omega);
                    I_mat  = eye(size(sys.A));
                    H = zeros(n_out, n_in, n_freq);
                    for k = 1:n_freq
                        H(:, :, k) = sys.C * ((1i * omega(k) * I_mat - sys.A) \ sys.B) + sys.D;
                    end
                else
                    error('viz:InvalidStateSpace', ...
                        'fem.build_state_space must return a DynamicSystem (ss) or struct with fields A, B, C, D.');
                end
            end

            function rms_matrix = compute_node_rms(H, out_groups, n_freq)
                % Combine response across all input disturbance channels and all selected
                % DOFs per output node via root-sum-square (RSS).
                n_out_nodes = numel(out_groups);
                rms_matrix = zeros(n_out_nodes, n_freq);

                for i = 1:n_out_nodes
                    idx = out_groups{i};
                    H_node = H(idx, :, :);
                    % RSS over output DOFs (dim 1) and input disturbances (dim 2)
                    rms_sq = sum(sum(abs(H_node).^2, 1), 2);
                    rms_matrix(i, :) = reshape(sqrt(rms_sq), 1, n_freq);
                end
            end

            function labels = build_legend_labels(out_spec)
                % Format legend strings as "Node Name (x, y)".
                n = numel(out_spec);
                labels = strings(n, 1);
                for i = 1:n
                    labels(i) = sprintf('%s (%s)', out_spec(i).name, strjoin(out_spec(i).dofs, ', '));
                end
            end
        end
end

   

% === Local Functions ===
% ===============================================================================
function draw_callout_labels(ax, anchors_x, anchors_y, labels, colors, bbox)
    % Places labels in sorted left/right columns outside the model bounding box
    % and dynamically sizes the figure and axis limits to prevent overlap or clipping.
    x_min = bbox(1); x_max = bbox(2);
    y_min = bbox(3); y_max = bbox(4);

    dx = max(x_max - x_min, 1e-3);
    dy = max(y_max - y_min, 1e-3);
    x_mid = 0.5 * (x_min + x_max);
    y_mid = 0.5 * (y_min + y_max);

    % Layout tuning parameters (in pixels / points)
    base_font_size  = 7.5;
    v_gap_px        = 6;    % Guaranteed vertical gap between adjacent labels
    leader_px       = 50;   % Horizontal distance from model bbox to text column
    elbow_px        = 18;   % Horizontal jog from elbow to text
    outer_pad_px    = 16;   % Outer padding past text edges
    target_model_px = 450;  % Target pixel size for the larger model dimension

    % Split into left and right groups, sorted bottom-to-top by anchor Y
    left_idx  = sort_side(find(anchors_x <  x_mid));
    right_idx = sort_side(find(anchors_x >= x_mid));

    % Pass 1: Create text objects and measure their exact pixel dimensions
    [left_txt,  left_w,  left_h]  = create_and_measure(left_idx,  'right');
    [right_txt, right_w, right_h] = create_and_measure(right_idx, 'left');

    % Required column dimensions in pixels
    left_total_h_px  = sum(left_h)  + max(0, numel(left_h)  - 1) * v_gap_px;
    right_total_h_px = sum(right_h) + max(0, numel(right_h) - 1) * v_gap_px;
    left_max_w_px    = max([0, left_w]);
    right_max_w_px   = max([0, right_w]);

    % Pixels-per-data-unit scale driven by the model geometry
    s = target_model_px / max(dx, dy);

    % Vertical span: big enough for both the model and the taller label column
    req_plot_h_px = max([350, left_total_h_px + 2 * outer_pad_px, right_total_h_px + 2 * outer_pad_px]);
    span_y        = max(dy * 1.2, req_plot_h_px / s);
    plot_h_px     = span_y * s;

    % Horizontal span: model + leader lines + widest label on each side
    left_extra_px  = outer_pad_px + (~isempty(left_idx))  * (leader_px + left_max_w_px);
    right_extra_px = outer_pad_px + (~isempty(right_idx)) * (leader_px + right_max_w_px);
    plot_w_px      = left_extra_px + (dx * s) + right_extra_px;

    % Resize parent figure to fit the required plot box plus title/axes/legend margins
    fig = ancestor(ax, 'figure');
    old_pos = fig.Position;
    fig_w = ceil(max(plot_w_px / 0.775, plot_w_px + 150));
    fig_h = ceil(max(plot_h_px / 0.78,  plot_h_px + 200));

    scr = get(groot, 'ScreenSize');
    fig_x = max(20, min(old_pos(1), scr(3) - fig_w - 20));
    fig_y = max(40, scr(4) - fig_h - 80);
    fig.Position = [fig_x, fig_y, fig_w, fig_h];

    % Pass 2: Place labels and leader lines in data coordinates
    place_side(left_idx,  left_txt,  left_h,  true);
    place_side(right_idx, right_txt, right_h, false);

    % Set exact axis limits so no text is clipped
    x_lims = [x_min - left_extra_px / s, x_max + right_extra_px / s];
    y_lims = [y_mid - 0.5 * span_y,      y_mid + 0.5 * span_y];
    xlim(ax, x_lims);
    ylim(ax, y_lims);

    % Fallback: if the OS clamped the figure window to screen size, scale font
    % proportionally so labels still never overlap
    drawnow;
    ax_pos   = getpixelposition(ax);
    s_actual = min(ax_pos(3) / diff(x_lims), ax_pos(4) / diff(y_lims));
    if s_actual < 0.98 * s
        all_txt = [left_txt, right_txt];
        if ~isempty(all_txt)
            set(all_txt, 'FontSize', max(4.5, base_font_size * (s_actual / s)));
        end
    end

    % --- Nested Helpers ---
    function sorted_idxs = sort_side(idxs)
        if isempty(idxs)
            sorted_idxs = idxs;
            return;
        end
        [~, order] = sort(anchors_y(idxs));
        sorted_idxs = idxs(order);
    end

    function [txt_handles, widths_px, heights_px] = create_and_measure(idxs, h_align)
        n = numel(idxs);
        txt_handles = gobjects(1, n);
        widths_px   = zeros(1, n);
        heights_px  = zeros(1, n);
        for k = 1:n
            idx = idxs(k);
            h = text(ax, 0, 0, " " + labels(idx) + " ", ...
                'FontSize', base_font_size, ...
                'Color', colors{idx}, ...
                'HorizontalAlignment', h_align, ...
                'VerticalAlignment', 'middle', ...
                'Interpreter', 'none', ...
                'Units', 'pixels');
            ext = h.Extent; % [left, bottom, width_px, height_px]
            txt_handles(k) = h;
            widths_px(k)   = ext(3);
            heights_px(k)  = ext(4);
        end
    end

    function place_side(idxs, txt_handles, heights_px, is_left)
        n = numel(idxs);
        if n == 0, return; end

        % Stack labels bottom-to-top using each label's actual height + gap
        h_data   = heights_px / s;
        gap_data = v_gap_px / s;
        if n == 1
            y_targets = anchors_y(idxs(1));
        else
            total_h_data = sum(h_data) + (n - 1) * gap_data;
            y_cursor = y_mid - 0.5 * total_h_data;
            y_targets = zeros(1, n);
            for k = 1:n
                y_targets(k) = y_cursor + 0.5 * h_data(k);
                y_cursor     = y_cursor + h_data(k) + gap_data;
            end
        end

        if is_left
            x_text  = x_min - leader_px / s;
            x_elbow = x_text + elbow_px / s;
        else
            x_text  = x_max + leader_px / s;
            x_elbow = x_text - elbow_px / s;
        end

        for k = 1:n
            idx  = idxs(k);
            ax_x = anchors_x(idx);
            ax_y = anchors_y(idx);
            ty   = y_targets(k);

            % Leader line: anchor -> elbow -> text
            plot(ax, [ax_x, x_elbow, x_text], [ax_y, ty, ty], '-', ...
                'Color', [0.6, 0.6, 0.6, 0.7], 'LineWidth', 0.8, 'HandleVisibility', 'off');

            % Small anchor dot
            plot(ax, ax_x, ax_y, '.', 'Color', colors{idx}, 'MarkerSize', 6, 'HandleVisibility', 'off');

            % Move pre-created text object to its final data position
            txt_handles(k).Units    = 'data';
            txt_handles(k).Position = [x_text, ty, 0];
        end
    end
end

%% Local Helper: Visual Scaling
function scaled = scale_visual(vals, min_out, max_out, use_log)
    scaled = ones(size(vals)) * min_out;
    pos_mask = vals > 0;
    if ~any(pos_mask), return; end
    
    v = vals(pos_mask);
    if use_log, v = log10(v); end
    
    v_min = min(v); v_max = max(v);
    if v_max == v_min
        scaled(pos_mask) = 0.5 * (min_out + max_out);
    else
        scaled(pos_mask) = min_out + (max_out - min_out) * (v - v_min) / (v_max - v_min);
    end
end