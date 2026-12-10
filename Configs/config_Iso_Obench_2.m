%% ASTE 556 - Group 8 project: Space-Telescope Structural Analysis
%% Isolator + Optical Bench (Iso + Obench)
function struct_out = config_Iso_Obench_2()
    % CONFIG_ISO_OBENCH Generates the FEM structural config for the
    % Isolator and Optical Bench substructure.
    %
    % Outputs a struct formatted for the 'fem' class methods containing
    % .nodes (struct array), .elements (cell array of structs), and .z.

    struct_out = struct();
    struct_out.z = 0.01; % Default global modal damping ratio (1%)
    Bus = config_bus();

    % ======================================================================
    % Material Library (Standard SI: E in Pa, rho_vol in kg/m^3)
    % ======================================================================
    % High-modulus carbon/epoxy fabric, 0/90 layup [ACP]
    E_HMCF        = 85e9;  % [Pa]
    rho_vol_HMCF  = 1600;  % [kg/m^3]

    % Standard-modulus carbon/epoxy fabric, 0/90 layup [ACP]
    E_SMCF        = 70e9;  % [Pa]
    rho_vol_SMCF  = 1600;  % [kg/m^3]

    % E-glass/epoxy fabric, 0/90 layup [ACP]
    E_Eglass      = 25e9;  % [Pa]
    rho_vol_Eglass = 1900; % [kg/m^3]

    % 5052 aluminum honeycomb core, 3/16-5052-3.1 [Hex]
    % E = 0 (core carries negligible axial/bending stress; mass only)
    rho_vol_core  = 49.7;  % [kg/m^3]

    % Primary mirror substrate
    rho_Mir       = 1850;  % [kg/m^3]

    % ======================================================================
    % Nodal Point Masses & Inertias
    % ======================================================================
    % Primary mirror segment point mass & rotational inertia
    t_Mir = 0.05;  % [m]
    l_Mir = 1.5;   % [m]
    d_Mir = 1.0;   % [m]
    m_SecMir_node = rho_Mir * t_Mir * l_Mir * d_Mir; % [kg] (= 138.75 kg)
    I_SecMir_node = m_SecMir_node * (l_Mir^2 + d_Mir^2)/12; % [kg*m^2]

    % ======================================================================
    % Cross-Sectional & Element Properties
    % ======================================================================

    % --- 1. Optical Bench (Hollow Rectangular Sandwich Box) ---
    % Outer face sheet + honeycomb core + inner face sheet
    E_Obench = E_HMCF; % [Pa]
    B      = 1.0;      % [m] outer width
    H      = 1.0;      % [m] outer height
    t_face = 1.5e-3;   % [m] single face-sheet thickness
    t_core = 25e-3;    % [m] honeycomb core thickness

    % Nested layer boundaries
    B1 = B - 2*t_face;          H1 = H - 2*t_face;          % inner edge of outer skin
    B2 = B1 - 2*t_core;         H2 = H1 - 2*t_core;         % inner edge of core
    B3 = B2 - 2*t_face;         H3 = H2 - 2*t_face;         % inner edge of inner skin

    A_Obench_face = (B*H - B1*H1) + (B2*H2 - B3*H3);        % [m^2] load-carrying skins
    A_Obench_core = B1*H1 - B2*H2;                          % [m^2] honeycomb core (mass only)

    I_Obench = ((B*H^3 - B1*H1^3) + (B2*H2^3 - B3*H3^3)) / 12; % [m^4] skins only
    A_Obench = A_Obench_face;                                  % [m^2] skins only
    rho_Obench = A_Obench_face * rho_vol_HMCF + ...
                 A_Obench_core * rho_vol_core;                 % [kg/m] linear mass density

    % --- 2. Primary Mirror Posts (SMCF Hollow Tube), sized by target frequency ---
    f_target_PM = 55.0;              % [Hz] target clamped PM post bending mode
    E_PM        = E_SMCF;            % [Pa]
    L_PM        = 1.5;               % [m] post height (y: 4.5 -> 6.0 m)
    r_t_PM      = 0.06;              % wall-to-outer-radius ratio (t / R)

    % Hollow circular tube shape factors: A = c_A*R^2, I = c_I*R^4
    c_I_PM = (pi/4) * (1 - (1 - r_t_PM)^4);
    c_A_PM =  pi    * (1 - (1 - r_t_PM)^2);

    % 2-pass sizing: exact 2-DOF cantilever (tip mass + tip inertia) + self-mass
    m_eff_PM = m_SecMir_node;
    for pass = 1:2
        a11        = m_eff_PM * L_PM^3 / 3;
        a22        = I_SecMir_node * L_PM;
        T_PM       = a11 + a22;
        det_PM     = (m_eff_PM * I_SecMir_node * L_PM^4) / 12;
        lambda_max = 0.5 * (T_PM + sqrt(T_PM^2 - 4*det_PM));

        EI_req_PM  = lambda_max * (2*pi*f_target_PM)^2;  % [N*m^2]
        I_PM       = EI_req_PM / E_PM;                   % [m^4]
        R_PM       = (I_PM / c_I_PM)^(1/4);              % [m] outer radius
        A_PM       = c_A_PM * R_PM^2;                    % [m^2]
        rho_PM     = A_PM * rho_vol_SMCF;                % [kg/m]

        % Add cantilever self-mass effective tip contribution
        m_eff_PM   = m_SecMir_node + (33/140) * rho_PM * L_PM;
    end

    D_PM_post = 2 * R_PM;            % [m] outer diameter
    t_post    = R_PM * r_t_PM;       % [m] wall thickness
    d_PM_post = D_PM_post - 2*t_post;% [m] inner diameter

    A_PM   = pi * (D_PM_post^2 - d_PM_post^2) / 4;  % [m^2]
    I_PM   = pi * (D_PM_post^4 - d_PM_post^4) / 64; % [m^4]
    rho_PM = A_PM * rho_vol_SMCF;                   % [kg/m]

    % --- 3. Camera Post (SMCF Hollow Tube) ---
    E_Cam      = E_SMCF;               % [Pa]
    D_Cam_post = 0.15;                 % [m] outer diameter
    t_Cam      = 3e-3;                 % [m] wall thickness
    d_Cam_post = D_Cam_post - 2*t_Cam; % [m] inner diameter

    A_Cam   = pi * (D_Cam_post^2 - d_Cam_post^2) / 4;  % [m^2]
    I_Cam   = pi * (D_Cam_post^4 - d_Cam_post^4) / 64; % [m^4]
    rho_Cam = A_Cam * rho_vol_SMCF;                    % [kg/m]

    %% =====================================================================
    %  NODE DEFINITIONS
    %  =====================================================================

    % Optical Bench Nodes (mass = 0, inertia = 0; beam elements carry structural mass)
    struct_out.nodes(1) = struct(...
        'id', "Obench Far left", ...
        'x', -5, 'y', 4.5, ...
        'mass', 0, 'inertia', 0, ...
        'constraints', [0, 0, 0], 'k_rot', 0);

    struct_out.nodes(2) = struct(...
        'id', "Obench PM base left", ...
        'x', -3, 'y', 4.5, ...
        'mass', 0, 'inertia', 0, ...
        'constraints', [0, 0, 0], 'k_rot', 0);

    struct_out.nodes(3) = struct(...
        'id', "Obench PM base Middle left", ...
        'x', -1.5, 'y', 4.5, ...
        'mass', 0, 'inertia', 0, ...
        'constraints', [0, 0, 0], 'k_rot', 0);

    struct_out.nodes(4) = struct(...
        'id', "Obench Camera base", ...
        'x', 0, 'y', 4.5, ...
        'mass', 0, 'inertia', 0, ...
        'constraints', [0, 0, 0], 'k_rot', 0);

    struct_out.nodes(5) = struct(...
        'id', "Obench PM base Middle Right", ...
        'x', 1.5, 'y', 4.5, ...
        'mass', 0, 'inertia', 0, ...
        'constraints', [0, 0, 0], 'k_rot', 0);

    struct_out.nodes(6) = struct(...
        'id', "Obench PM Base Right", ...
        'x', 3, 'y', 4.5, ...
        'mass', 0, 'inertia', 0, ...
        'constraints', [0, 0, 0], 'k_rot', 0);

    struct_out.nodes(7) = struct(...
        'id', "Obench Far Right", ...
        'x', 5, 'y', 4.5, ...
        'mass', 0, 'inertia', 0, ...
        'constraints', [0, 0, 0], 'k_rot', 0);

    % Primary Mirror Tip Nodes
    struct_out.nodes(8) = struct(...
        'id', "PM Left Tip", ...
        'x', -3, 'y', 6, ...
        'mass', m_SecMir_node, 'inertia', I_SecMir_node, ...
        'constraints', [0, 0, 0], 'k_rot', 0);

    struct_out.nodes(9) = struct(...
        'id', "PM Middle Left Tip", ...
        'x', -1.5, 'y', 6, ...
        'mass', m_SecMir_node, 'inertia', I_SecMir_node, ...
        'constraints', [0, 0, 0], 'k_rot', 0);

    struct_out.nodes(10) = struct(...
        'id', "PM Middle Right Tip", ...
        'x', 1.5, 'y', 6, ...
        'mass', m_SecMir_node, 'inertia', I_SecMir_node, ...
        'constraints', [0, 0, 0], 'k_rot', 0);

    struct_out.nodes(11) = struct(...
        'id', "PM Right Tip", ...
        'x', 3, 'y', 6, ...
        'mass', m_SecMir_node, 'inertia', I_SecMir_node, ...
        'constraints', [0, 0, 0], 'k_rot', 0);

    % Camera Tip Node
    struct_out.nodes(12) = struct(...
        'id', "Camera Tip", ...
        'x', 0, 'y', 5, ...
        'mass', 0, 'inertia', 0, ...
        'constraints', [0, 0, 0], 'k_rot', 0);

    % Isolator Leg Nodes (bottom nodes carry m_Iso_bottom)\
    % Isolator bottom interface mass
    m_Iso_bottom  = Bus.nodes(2).mass;   % [kg]
    i_Iso_bottom = Bus.nodes(2).inertia; % [kg*m]

    struct_out.nodes(13) = struct(...
        'id', "Iso Beam Bottom Left", ...
        'x', -3, 'y', 3, ...
        'mass', m_Iso_bottom, 'inertia', i_Iso_bottom, ...
        'constraints', [0, 0, 0], 'k_rot', 0);

    struct_out.nodes(14) = struct(...
        'id', "Iso Beam Middle Left", ...
        'x', -2.25, 'y', 3.75, ...
        'mass', 0, 'inertia', 0, ...
        'constraints', [0, 0, 0], 'k_rot', 0);

    struct_out.nodes(15) = struct(...
        'id', "Iso Beam Middle Right", ...
        'x', 2.25, 'y', 3.75, ...
        'mass', 0, 'inertia', 0, ...
        'constraints', [0, 0, 0], 'k_rot', 0);

    struct_out.nodes(16) = struct(...
        'id', "Iso Beam Bottom Right", ...
        'x', 3, 'y', 3, ...
        'mass', m_Iso_bottom, 'inertia', i_Iso_bottom, ...
        'constraints', [0, 0, 0], 'k_rot', 0);

    %% =====================================================================
    %  ELEMENT DEFINITIONS (Cell Array of Structs per ICD)
    %  =====================================================================

    % Optical Bench Elements
    struct_out.elements{1} = struct(...
        'id', "Obench Left", 'type', "beam", ...
        'nodes', ["Obench Far left", "Obench PM base left"], ...
        'E', E_Obench, 'I', I_Obench, 'A', A_Obench, 'rho', rho_Obench);

    struct_out.elements{2} = struct(...
        'id', "Obench Middle Left", 'type', "beam", ...
        'nodes', ["Obench PM base left", "Obench PM base Middle left"], ...
        'E', E_Obench, 'I', I_Obench, 'A', A_Obench, 'rho', rho_Obench);

    struct_out.elements{3} = struct(...
        'id', "Obench center left", 'type', "beam", ...
        'nodes', ["Obench PM base Middle left", "Obench Camera base"], ...
        'E', E_Obench, 'I', I_Obench, 'A', A_Obench, 'rho', rho_Obench);

    struct_out.elements{4} = struct(...
        'id', "Obench Center Right", 'type', "beam", ...
        'nodes', ["Obench Camera base", "Obench PM base Middle Right"], ...
        'E', E_Obench, 'I', I_Obench, 'A', A_Obench, 'rho', rho_Obench);

    struct_out.elements{5} = struct(...
        'id', "Obench Middle Right", 'type', "beam", ...
        'nodes', ["Obench PM base Middle Right", "Obench PM Base Right"], ...
        'E', E_Obench, 'I', I_Obench, 'A', A_Obench, 'rho', rho_Obench);

    struct_out.elements{6} = struct(...
        'id', "Obench Right", 'type', "beam", ...
        'nodes', ["Obench PM Base Right", "Obench Far Right"], ...
        'E', E_Obench, 'I', I_Obench, 'A', A_Obench, 'rho', rho_Obench);

    % Primary Mirror Post Elements
    struct_out.elements{7} = struct(...
        'id', "PM Left", 'type', "beam", ...
        'nodes', ["Obench PM base left", "PM Left Tip"], ...
        'E', E_PM, 'I', I_PM, 'A', A_PM, 'rho', rho_PM);

    struct_out.elements{8} = struct(...
        'id', "PM Middle Left", 'type', "beam", ...
        'nodes', ["Obench PM base Middle left", "PM Middle Left Tip"], ...
        'E', E_PM, 'I', I_PM, 'A', A_PM, 'rho', rho_PM);

    struct_out.elements{9} = struct(...
        'id', "PM Middle Right", 'type', "beam", ...
        'nodes', ["Obench PM base Middle Right", "PM Middle Right Tip"], ...
        'E', E_PM, 'I', I_PM, 'A', A_PM, 'rho', rho_PM);

    struct_out.elements{10} = struct(...
        'id', "PM right", 'type', "beam", ...
        'nodes', ["Obench PM Base Right", "PM Right Tip"], ...
        'E', E_PM, 'I', I_PM, 'A', A_PM, 'rho', rho_PM);

    % Camera Post Element
    struct_out.elements{11} = struct(...
        'id', "Camera", 'type', "beam", ...
        'nodes', ["Obench Camera base", "Camera Tip"], ...
        'E', E_Cam, 'I', I_Cam, 'A', A_Cam, 'rho', rho_Cam);


    % --- 4. Isolator Legs (E-glass hollow tube), sized for the isolator mode ---
    % Same approach as the RWA strut sizing in config_bus, but the physics is
    % different: the isolator mode is the whole payload (~1,090 kg) bouncing on
    % the legs' AXIAL stiffness, not a 10 kg tip mass on a bending cantilever.
    f_target_Iso = 4.0;             % [Hz] target isolator (vertical bounce) mode
    E_Iso        = E_Eglass;        % [Pa]
    rho_vol_Iso  = rho_vol_Eglass;  % [kg/m^3]
    r_t_Iso      = 0.05;            % wall-to-outer-radius ratio. Thin wall = larger
                                    % tube for the same area, so more bending
                                    % stiffness to hold up the slow sway mode.

    % Leg geometry. Legs are symmetric, so compute once from the left leg.
    % One full leg = bus corner -> far bench node (2 elements in series), so
    % use the TOTAL length: EA/L_Iso is the spring constant of the whole leg.
    n_bot  = struct_out.nodes(14);  % "Iso Beam Bottom Left"        (-3, 3)
    n_top  = struct_out.nodes(3);   % "Obench PM base Middle Right" (+1.5, 4.5), X layout
    L_Iso  = hypot(n_top.x - n_bot.x, n_top.y - n_bot.y);            % [m]   = 4.743
    th_Iso = atan2(abs(n_top.y - n_bot.y), abs(n_top.x - n_bot.x));  % [rad] = 18.4 deg

    % Mass carried by the isolators (everything above them)
    m_bench   = rho_Obench * (struct_out.nodes(7).x - struct_out.nodes(1).x);  % bench beam
    m_posts   = 4 * rho_PM * (struct_out.nodes(8).y - struct_out.nodes(2).y); % 4 PM posts
    m_cam     = rho_Cam * (struct_out.nodes(12).y - struct_out.nodes(4).y);   % camera post
    m_PMs     = 4 * m_SecMir_node;                                           % 4 PM segments
    m_tower   = config_mass(config_Payload());   % SM tower + SM, read from the payload config
    m_payload = m_bench + m_posts + m_cam + m_PMs + m_tower;                 % [kg] ~1,090

    % Hollow circular tube with fixed wall ratio: A = c_A*R^2, I = c_I*R^4
    c_I_Iso = (pi/4) * (1 - (1 - r_t_Iso)^4);
    c_A_Iso =  pi    * (1 - (1 - r_t_Iso)^2);

    % Required stiffness -> per-leg axial stiffness -> tube size.
    %   k_req : net vertical stiffness between payload and bus for f_target
    %   2 legs in parallel -> divide by 2
    %   each leg is tilted th_Iso from horizontal, so it only contributes
    %   k_leg*sin(th)^2 vertically (sin^2(45 deg) = 0.5; sin^2(18.4 deg) = 0.1)
    m_Iso_eff = m_payload;
    for pass = 1:2   % 2nd pass adds the half of each leg that moves with the payload
        k_req_Iso = m_Iso_eff * (2*pi*f_target_Iso)^2;        % [N/m]
        k_leg_Iso = k_req_Iso / (2 * sin(th_Iso)^2);          % [N/m] axial, per leg
        A_Iso     = k_leg_Iso * L_Iso / E_Iso;                % [m^2] from k = E*A/L
        R_Iso     = sqrt(A_Iso / c_A_Iso);                    % [m]   outer radius
        m_Iso_eff = m_payload + rho_vol_Iso * A_Iso * L_Iso;  % + 2 legs x half length
    end
    I_Iso   = c_I_Iso * R_Iso^4;      % [m^4]
    rho_Iso = rho_vol_Iso * A_Iso;    % [kg/m] real tube mass

    % Lateral stiffness follows from the same legs: k_x = 2*k_leg*cos(th)^2
    f_lat_est_Iso = sqrt(2*k_leg_Iso*cos(th_Iso)^2 / m_Iso_eff) / (2*pi);

    % Pack output design variables
    struct_out.design_Iso = struct( ...
        'D_Iso', 2*R_Iso, 't_Iso', R_Iso*r_t_Iso, 'L_leg', L_Iso, ...
        'angle_deg', th_Iso*180/pi, 'k_leg', k_leg_Iso, ...
        'm_payload', m_payload, 'f_target', f_target_Iso, ...
        'f_lateral_est', f_lat_est_Iso);

    % Isolator Leg Elements: X layout, 2 BEAM elements per leg.
    % (Not "spring": fem springs are massless, and the mid-leg nodes have no
    %  mass of their own, so spring legs leave zero-mass DOFs in M.)
    struct_out.elements{12} = struct(...
        'id', "Iso Bottom Left", 'type', "beam", ...
        'nodes', ["Iso Beam Bottom Left", "Iso Beam Middle Left"], ...
        'E', E_Iso, 'I', I_Iso, 'A', A_Iso, 'rho', rho_Iso, 'k_spring', [0, 0, 0]);

    struct_out.elements{13} = struct(...
        'id', "Iso Top Left", 'type', "beam", ...
        'nodes', ["Iso Beam Middle Left", "Obench PM base Middle left"], ...
        'E', E_Iso, 'I', I_Iso, 'A', A_Iso, 'rho', rho_Iso, 'k_spring', [0, 0, 0]);

    struct_out.elements{14} = struct(...
        'id', "Iso Bottom Right", 'type', "beam", ...
        'nodes', ["Iso Beam Bottom Right", "Iso Beam Middle Right"], ...
        'E', E_Iso, 'I', I_Iso, 'A', A_Iso, 'rho', rho_Iso, 'k_spring', [0, 0, 0]);

    struct_out.elements{15} = struct(...
        'id', "Iso Top Right", 'type', "beam", ...
        'nodes', ["Iso Beam Middle Right", "Obench PM base Middle Right"], ...
        'E', E_Iso, 'I', I_Iso, 'A', A_Iso, 'rho', rho_Iso, 'k_spring', [0, 0, 0]);
end

function m = config_mass(cfg)
% CONFIG_MASS Total mass of a config struct: node point masses + rho*L of
% every element. Used to get the tower + SM mass from config_Payload.
    ids = [cfg.nodes.id];
    m   = sum([cfg.nodes.mass]);
    for k = 1:numel(cfg.elements)
        el = fem.get_element(cfg.elements, k);
        a  = cfg.nodes(find(ids == el.nodes(1), 1));
        b  = cfg.nodes(find(ids == el.nodes(2), 1));
        m  = m + el.rho * hypot(b.x - a.x, b.y - a.y);
    end
end
