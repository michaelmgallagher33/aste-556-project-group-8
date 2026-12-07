function [struct_out, srp_info, end_state] = options_rwa_dist(sim_time, fs, rpm_start, init_state)
%% =====================================================================
%  DYNAMIC SIMULATION OPTIONS: SRP-DRIVEN RWA MOMENTUM STORAGE
%  =====================================================================
%  Inputs (all optional):
%  - sim_time   : [Double] Total simulation duration in seconds (default: 3600),
%                 or a pre-built 1D time vector [s] for batched execution.
%  - fs         : [Double] Sampling frequency in Hz (default: 1000). Ignored if
%                 sim_time is provided as a time vector.
%  - rpm_start  : [Double] Initial RWA spin rate in RPM. If empty/omitted and
%                 init_state.rpm is provided, inherits init_state.rpm; otherwise 0.
%  - init_state : [Struct|Double] Optional starting state for run-to-run
%                 synchronization: dist_state struct with fields 'phase' [rad]
%                 and 'rpm' [RPM], a scalar initial phase [rad], or [] (default).
%
%  Outputs:
%  - struct_out : Simulation options struct (fields: t, forces)
%  - srp_info   : Diagnostic struct with SRP force, torque, and RWA parameters
%  - end_state  : dist_state struct ('phase' [rad], 'rpm' [RPM]) for handoff
%                 to subsequent simulation runs.

    if nargin < 1 || isempty(sim_time),   sim_time   = 3600; end
    if nargin < 2 || isempty(fs),         fs         = 1000; end
    if nargin < 4,                        init_state = [];   end

    % Resolve starting RPM from explicit input or init_state struct
    if nargin < 3 || isempty(rpm_start)
        if isstruct(init_state) && isfield(init_state, 'rpm') && ~isempty(init_state.rpm)
            if ~isnumeric(init_state.rpm) || ~isscalar(init_state.rpm) || ~isfinite(init_state.rpm)
                error('options_rwa_dist:InvalidInitState', ...
                    'init_state.rpm must be a finite numeric scalar.');
            end
            rpm_start = double(init_state.rpm);
        else
            rpm_start = 0;
        end
    end

    %% 1. Merge FEM Models and Extract Global Mass & Geometry
    SV = fem.merge_fem_models(config_bus(), config_Iso_Obench(), config_Payload());

    M_total = SV.M_total;   % Total spacecraft mass [kg]
    I_total = SV.I_total;   % Total spacecraft rotational inertia [kg*m^2]
    x_cg    = SV.CG(1);     % Spacecraft CG x-coordinate [m]

    % Extract nodal coordinates to determine bottom-face width & centerline
    all_x = [SV.nodes.x];
    x_centerline = 0.5 * (min(all_x) + max(all_x));

    % Calculate the width of the bottom of the vehicle
    width_bottom = max(all_x) - min(all_x);

    %% 2. Solar Radiation Pressure (SRP) Force & Disturbance Torque
    S_0   = 1361;             % Solar constant at 1 AU [W/m^2]
    c     = 2.99792458e8;     % Speed of light [m/s]
    P_srp = S_0 / c;          % Nominal solar radiation pressure [N/m^2]

    sv_depth = 2;             % Assumed out-of-plane depth for 2D FEM [m]
    A_SAWA = sv_depth*10; A_Bus = sv_depth*6;
    A_bottom = width_bottom * sv_depth; % Projected SRP area [m^2]
    C_r      = (1.1*A_SAWA + 1.8*A_Bus)/A_bottom; % Surface reflectivity coeff assuming the SAWAS have a relatively low coeff of 1.1 while the bust has a high coeff of 1.8

    % Net SRP acts 1.0 m to the right of the vehicle centerline
    x_cp      = x_centerline + 1.0; % Center of pressure x-coordinate [m]
    lever_arm = x_cp - x_cg;        % Moment arm about CG [m]

    F_srp = P_srp * A_bottom * C_r; % Net SRP force [N]
    T_srp = F_srp * lever_arm;      % Net SRP disturbance torque [N*m]

    %% 3. RWA Mass Properties, Unbalance Model & Time-Scaled Spin Rate
    % Detect RWA nodes from the merged model
    node_ids = string({SV.nodes.id});
    rwa_mask = contains(node_ids, "RWA", "IgnoreCase", true);
    rwa_ids  = node_ids(rwa_mask);
    num_rwas = numel(rwa_ids);

    if num_rwas == 0
        error('No RWA nodes found in merged SV model.');
    end

    % RWA hardware mass & unbalance parameters (SI units)
    m_rotor       = 4.0;                       % Rotating flywheel mass [kg]
    r_rotor       = 0.2;                       % Flywheel radius [m]
    rotor_inertia = 0.5 * m_rotor * r_rotor^2; % Polar inertia [kg*m^2]

    r_s   = 2.5e-6;          % Static unbalance eccentricity (2.5 um) [m]
    U_s   = m_rotor * r_s;   % Static unbalance parameter (1.0e-5) [kg*m]
    U_d   = 4.0e-7;          % Dynamic unbalance parameter [kg*m^2]
    d_z   = 0.03;            % Axial mounting interface offset (3.0 cm) [m]
    phi_s = 0.0;             % Static unbalance phase angle [rad]
    phi_d = 0.0;             % Dynamic unbalance phase angle [rad]

    unbalance = struct( ...
        'U_s',   U_s, ...
        'U_d',   U_d, ...
        'd_z',   d_z, ...
        'phi_s', phi_s, ...
        'phi_d', phi_d);

    % Build time vector (supports scalar duration or pre-built batch vector)
    if isscalar(sim_time)
        t        = 0 : (1/fs) : sim_time;
        duration = sim_time;
    else
        t        = sim_time(:).';
        duration = t(end) - t(1);
    end

    % Divide required counter-torque equally across all RWAs
    T_wheel     = -T_srp / num_rwas;              % Torque per wheel [N*m]
    alpha_wheel = T_wheel / rotor_inertia;        % Angular accel [rad/s^2]

    % Scale total speed change linearly with elapsed duration
    delta_omega = alpha_wheel * duration;         % [rad/s]
    delta_rpm   = delta_omega * (60 / (2 * pi));  % [RPM]
    rpm_end     = rpm_start + delta_rpm;          % Final wheel speed [RPM]

    %% 4. Generate RWA Disturbance Profiles (Phase-Continuous)
    [Fx, Fy, M_theta, end_state, dist_6dof] = fem.generate_rwa_disturbance( ...
        t, rpm_start, rpm_end, unbalance, rotor_inertia, init_state);

    %% 5. Assemble Simulation Options Struct
    struct_out   = struct();
    struct_out.t = t;

    idx = 1;
    for k = 1:num_rwas
        struct_out.forces(idx) = struct( ...
            'node_id', rwa_ids(k), 'dof', "x", 'profile', Fx);
        struct_out.forces(idx + 1) = struct( ...
            'node_id', rwa_ids(k), 'dof', "y", 'profile', Fy);
        % Apply 1X harmonic interface rocking moment (dynamic + axial-offset unbalance).
        % Swap dist_6dof.Mx for M_theta if also applying the DC reaction torque Mz:
        struct_out.forces(idx + 2) = struct( ...
            'node_id', rwa_ids(k), 'dof', "theta", 'profile', dist_6dof.Mx);
        idx = idx + 3;
    end

    %% 6. Package Diagnostics (Optional Second Output)
    srp_info = struct( ...
        'M_total',      M_total, ...
        'I_total',      I_total, ...
        'x_cg',         x_cg, ...
        'x_centerline', x_centerline, ...
        'width_bottom', width_bottom, ...
        'A_bottom',     A_bottom, ...
        'lever_arm',    lever_arm, ...
        'F_srp',        F_srp, ...
        'T_srp',        T_srp, ...
        'alpha_sv_uncontrolled', T_srp / I_total, ...
        'num_rwas',     num_rwas, ...
        'm_rotor',      m_rotor, ...
        'rotor_inertia', rotor_inertia, ...
        'r_s',          r_s, ...
        'U_s',          U_s, ...
        'U_d',          U_d, ...
        'd_z',          d_z, ...
        'phi_s',        phi_s, ...
        'phi_d',        phi_d, ...
        'T_wheel',      T_wheel, ...
        'alpha_wheel',  alpha_wheel, ...
        'rpm_start',    rpm_start, ...
        'rpm_end',      rpm_end, ...
        'delta_rpm',    delta_rpm, ...
        'end_state',    end_state);
end