function P = ts_default_spec()
%TS_DEFAULT_SPEC  Default project: 33 m square-based self-supporting lattice tower: a 30 m body, phase-conductor arms
%   at 24 m, earthwire arms at 30 m and a peak (crown) from 30 to 33 m without a wire.
%   Every field is an input; nothing here is a computed result.
%   Axes: x = transverse (cross-arm direction), y = along the line (conductor direction), z = up.
%   Groups: 1 legs, 2 horizontals, 3 diagonals, 4 plan bracing, 5 cross-arm members.
LV = [0 4 8 12 16.5 21 24 27 30];  nl = numel(LV);  np = nl-1;
hw = 3.0 - (3.0-0.9)*min(LV,21.0)/21.0;
P.name = 'Lattice tower 33 m with earthwire arms and peak';
P.lev.z = LV;  P.lev.hx = hw;  P.lev.hy = hw;
P.lev.horiz = [0 ones(1,nl-1)];                 % horizontal ring at each level
P.lev.plan  = double(LV >= 21);                  % plan (horizontal X) bracing at each level
P.lev.planS = repmat({''}, 1, nl);               % plan bracing section per level ('' = P.sec.planS)
P.pan.brace = ones(1,np);                        % 0 none, 1 X, 2 single diagonal (alternating)
% member sections: angle designations 'L<leg>x<t>' or 'L<leg1>x<leg2>x<t>' in mm, or a plain area in cm^2 ('24')
P.pan.legS = {'L130x12','L130x12','L130x12','L130x12','L130x12','L100x10','L100x10','L100x10'};   % per panel
P.pan.horS = {'L100x10','L90x8','L70x7','L60x5','L50x4','L50x4','L50x4','L50x4'};              % ring at the TOP of each panel
P.pan.diaS = {'L120x10','L100x10','L90x9','L90x9','L80x8','L65x6','L65x6','L65x6'};
P.sec.planS = 'L65x6';
% section overrides, applied in order after the tables above: {group panel face bars section} (0 or '' = any);
% e.g. {3 2 0 '' 'L100x8'} = diagonals of panel 2;  {0 0 0 '15-18' 'L90x9'} = bars 15 to 18
P.sec.over = cell(0,5);
P.armsec = repmat({'L100x10','L90x9','L65x6'}, 4, 1);   % cross-arm top chord / bottom chord / bracing section
% cross-arms: x_tip  z_tip  z_top_attach  z_bot_attach  A_top  A_bot (cm^2, used only if P.armsec is empty)  hardware_mass
%             d_wire[mm]  w_wire[N/m]  wind span  weight span  T_max[N] (broken wire, line angle)  wire type (0 none,
%             1 phase conductor, 2 earthwire)  segments (1 = four chords to the tip; > 1 = braced arm truss)
P.arms = [ -4.5 24 24 21 20 16 1200  28 15 300 350 20000 1 1
            4.5 24 24 21 20 16 1200  28 15 300 350 20000 1 1
           -3.5 30 30 27 20 16  800  12  5 300 350 10000 2 1
            3.5 30 30 27 20 16  800  12  5 300 350 10000 2 1];
% earthwire peak above the top level (h = 0: none): four cap legs to an apex; wire 0/1/2 as for the arms;
% np panels (> 1: rings and X bracing in the peak faces, sections ring / brace); T = maximum wire tension (N)
% default: 3 m peak in 2 panels with no wire (the two earthwires are on the 30 m arms; shielding angle about 9.5 deg
% over the phase arms)
P.cap = struct('h',3,'sec','L90x8','mass',0,'wire',0,'d',12,'w',5,'Lw',300,'Lv',350,'np',2,'ring','L65x6', ...
               'brace','L65x6','T',10000);
P.mat = struct('E',210e9,'fy',355e6,'fu',490e6,'rho',7850,'cf',1.35,'rk',0.50,'plastic',true,'buckling',true,'hk',0.01, ...
               'K',[0.5 0.5 0.5 0.5 0.5], ...      % unbraced length / bar length (legs horiz diag plan arms); 0.5 = X crossing or one redundant at mid-length (redundants not drawn)
               'ecc',[0 2 2 2 2], ...              % end eccentricity: 0 concentric, 1 one end, 2 both ends (legs: ignored)
               'restr',[0 2 2 2 2], ...            % end restraint for L/r > 120: 0 none, 1 one end, 2 both (>= 2 bolts)
               'rule','ASCE10', ...                % compression rule: 'ASCE10' (single angles) or 'AISC'
               'beam',[1 0 0 0 0]);                % 1 = beam-column elements (6 DOF nodes, bending + torsion), 0 = pin-ended bars
% bolt groups (rows = member groups 1..5)
% columns: bolted  d[mm]  grade  nb  ns  mu  eta  clearance[mm]  t_plate[mm]  fu_plate[MPa]
P.bolt.table = [0 16 6.8 2 1 0.30 0.25 2 6 490
                1 16 6.8 2 1 0.30 0.25 2 6 490
                1 16 6.8 2 1 0.30 0.25 2 6 490
                0 16 6.8 2 1 0.30 0.25 2 6 490
                0 16 6.8 2 1 0.30 0.25 2 6 490];
P.bolt.kstick = 1.0e8;     % N/m per bolt, stick stiffness of the friction interface (calibrate by test)
P.bolt.kbear  = 3.0e8;     % N/m per bolt, hole-bearing stiffness after the clearance is used up
P.bolt.alpha  = 0.05;      % post-slip stiffness ratio
P.bolt.nbw    = 2;         % Bouc-Wen exponent
P.bolt.eps_s  = 1e-3;      % sign smoothing
P.bolt.sub    = 0.3;       % max joint increment per local sub-step (in yield displacements)
P.found = struct('kh',Inf,'kv',Inf,'rotfix',true);   % base springs per leg [N/m] (Inf = fixed); rotfix: leg stubs fixed against rotation
P.wind = struct('Vref',35,'expo',0.16,'dir',0,'Cd',1.8,'shield',1.0,'rho_air',1.225,'TI',0.15,'Cdc',1.0,'break_tip',1);
% line section (on = 1: analyse several identical towers joined by the wires; the line runs along y). ends: 'anchor'
% (wires continue one span out to fixed anchors) or 'deadend' (wires only between the towers, dead-ended at the end towers)
% per wire type [phase conductor, earthwire]: area mm^2, modulus, rated tensile strength, stringing (horizontal)
% tension, suspension insulator length / mass / axial stiffness (length 0: wire clamped to the tower)
P.line = struct('on',0,'ntow',3,'span',300,'nseg',12,'A',[468 70],'Ew',[65e9 190e9],'RTS',[140e3 80e3],'H',[25e3 12e3], ...
                'Li',[2.5 0],'mi',[60 0],'EAi',[50e6 50e6],'ice',[0 0],'rho_ice',900,'xi_c',0.005,'ends','anchor', ...
                'Di',[0.25 0.25]);                % Di: insulator string diameter for wind (m)
% galloping: steady wind (10 m reference, power profile of P.wind) + turbulence, iced conductors, quasi-steady
% aerodynamic forces with drag / lift coefficients of the iced profile versus angle of attack (deg).
% The default table is ILLUSTRATIVE: Den Hartog unstable only for |alpha| below about 4 deg, so the oscillation settles
% to a limit cycle. Replace it with wind-tunnel data for the actual ice shape.
ga = (-60:2:60).';
P.gal = struct('U',15,'TI',0.05,'dir',0,'alpha0',0,'ice',[8 0],'apply',[1 0],'dur',120,'dt',0.01,'tramp',10,'seed',1, ...
               'coef',[ga, 1.0 + 0.3*sind(ga).^2, -2*deg2rad(ga).*exp(-(ga/12).^2)]);
% fatigue (EN 1993-1-9 S-N curves, Miner's rule): detail category per member group [legs horiz diag plan arms] (MPa),
% bolts in shear (m = 5), partial factors, hours per year of the analysed condition, initial transient discarded (s)
P.fat = struct('cat',[90 50 50 50 90],'catb',100,'gMf',1.35,'gFf',1.0,'hours',50,'skip',10);
P.dyn  = struct('type','seismic','amp',3.0,'dur',10,'dt',0.004,'dir',0,'xi',0.02,'seed',1,'vfrac',0,'wsname','');
% antennas, mounts and platforms (ts_appur): rows {description z n mass A Ca live}; none on a transmission tower
P.appur = cell(0,7);
% load cases and combinations (ts_loadset presets: generic, IS802, IEC60826, ASCE74; ts_combos runs them).
% clim = climatic inputs (PLACEHOLDERS: enter your site's values from the governing standard): V design wind speed
% at 10 m (m/s), Vi wind speed with ice, t radial ice (mm), Gt / Gc gust (response) factors on the pressure
P.loads = ts_loadset('generic', P, struct('V',35,'Vi',15,'t',10,'Gt',1,'Gc',1));
end
