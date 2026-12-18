function Ls = ts_loadset(code, P, clim)
%TS_LOADSET  Primary load cases and load combinations, pre-filled after the structure of a standard.
%   code: 'generic' | 'IS802' | 'IEC60826' | 'ASCE74'.   clim (default P.loads.clim, else placeholders): climatic
%   inputs of YOUR site / line, taken from the standard: V (design wind speed at 10 m, m/s), Vi (wind speed with
%   ice), t (radial ice, mm), Gt / Gc (gust or response factors on the wind pressure, tower / wires).
%   The presets set up the cases and combinations each standard asks for, with the factors below. They are a
%   starting point, not a code check: every factor and the climatic inputs must be verified against the edition
%   of the standard that governs the project. Notes on each combination say what is taken from the standard and what
%   is a placeholder ("verify"). Edit the tables freely afterwards.
%     IS 802 (Part 1/Sec 1) - reliability (wind, Vd = VR k1 k2, Pd = 0.6 Vd^2), security (broken wire: 50 %
%       of the conductor tension or 100 % of the earthwire tension, with 75 % of the full wind pressure), safety
%       (no wind; 2 x the wire loads, 1500 N lineman at each cross-arm, 3500 N at the cross-arm tips (lines up to
%       220 kV), broken wire 10 000 N per sub-conductor / 5 000 N earthwire along the line), anti-cascading.
%       IS 802 extras in clim: terrain (1, 2 or 3): the wind cases take the gust factors of the code tables (p3 = 0)
%       and the panel method of IS 802 (Table 5 Cdt, p4 = 3), see ts_loadcase and ts_is802; V must then be Vd.
%       sf: strength factor of clause 17 (1.02 for steel of guaranteed yield strength), applied to every combination
%       (default 1). nsub: sub-conductors per phase (default 1). Tip: 3500 N (default; 5000 N for 400 kV and above).
%       Optional Vb (basic wind speed) and level (reliability level) are kept for the report.
%     IEC 60826 - climatic loads with gamma = 1 (reliability set by the return period of V and t): wind, ice, ice +
%       wind; security: residual static load of a broken wire; safety: maintenance points at 2 x the bare conductor
%       loads.
%     ASCE 74 / NESC - NESC Rule 250B Grade B district loading (factors 1.50 vertical, 2.50 transverse wind,
%       1.65 wire tension), Rule 250C extreme wind and 250D concurrent ice and wind (factor 1.0).
%   Antennas, mounts and platforms (P.appur, ts_appur): their weight is in DL (lumped masses); cases WA0, WA45, WA90,
%   WAI (type windA, wind on them at V / Vi) take in every combination the factor of the tower wind case of the same
%   direction (WT0, WT45, WT90, WTI), and LL (type live, platform live loads) the factor of DL in the combinations
%   without wind (none with wind).
%   Ls: struct with code, clim, cases (name, type, p) and comb (name, use, f, note).
if nargin < 3 || isempty(clim)
    if isfield(P,'loads') && isfield(P.loads,'clim'), clim = P.loads.clim;
    else, clim = struct('V',P.wind.Vref,'Vi',15,'t',10,'Gt',1,'Gc',1); end
end
V = clim.V;  Vi = clim.Vi;  t = clim.t;  Gt = clim.Gt;  Gc = clim.Gc;
ter = round(ts_getf(clim, 'terrain', 0));  sf = ts_getf(clim, 'sf', 1);
switch lower(code)
    case 'generic',  meth = 0;
    case 'is802',    meth = 1;
        if ter >= 1 && ter <= 3, meth = 3;  Gt = 0;  Gc = 0; end    % IS 802 tables (ts_loadcase, ts_is802)
    case 'iec60826', meth = 1;
    case 'asce74',   meth = 2;
    otherwise, error('ts_loadset:code','Unknown code "%s" (generic, IS802, IEC60826, ASCE74).', code);
end
% attachments used by the broken-wire cases: highest phase conductor and highest earthwire
m = ts_build(P);  at = m.attach;  aP = 0;  aE = 0;  zP = -Inf;  zE = -Inf;
for a = 1:numel(at)
    z = m.X(at(a).node,3);
    if at(a).type == 1 && z > zP, aP = a;  zP = z; end
    if at(a).type == 2 && z > zE, aE = a;  zE = z; end
end
cs = {'DL',   'self',   [0 0 0 0];
      'WV',   'wires',  [0 0 0 0];
      'ICE',  'ice',    [t t 0 0];
      'WT0',  'windT',  [V 0 Gt meth];
      'WW0',  'windW',  [V 0 Gc 0];
      'WT45', 'windT',  [V 45 Gt meth];
      'WW45', 'windW',  [V 45 Gc 0];
      'WT90', 'windT',  [V 90 Gt meth];
      'WW90', 'windW',  [V 90 Gc 0];
      'WTI',  'windT',  [Vi 0 Gt meth];
      'WWI',  'windW',  [Vi 0 Gc t];
      'BWP',  'broken', [aP 0.5 0 1];
      'BWE',  'broken', [aE 0 1.0 1];
      'BWA',  'broken', [0 1.0 1.0 1];
      'ANG',  'angle',  [0 1 0 0];
      'CM',   'cm',     [1500 0 0 0]};
if aP == 0, cs{12,3}(2) = 0; end
if aE == 0, cs{13,3}(3) = 0; end
if strcmpi(code, 'is802')                     % safety loads of IS 802 (12.2.3, 12.3.3): arm tips, broken wire
    nsub = ts_getf(clim, 'nsub', 1);  tip = ts_getf(clim, 'tip', 3500);
    cs(end+1,:) = {'CMT', 'cm', [tip 0 0 0]};
    if aP > 0, cs(end+1,:) = {'SBP', 'point', [at(aP).node 0 10000*nsub 0]}; end
    if aE > 0, cs(end+1,:) = {'SBE', 'point', [at(aE).node 0 5000 0]}; end
end
AP = ts_appur('num', P);  hasA = ~isempty(AP);  hasL = hasA && any(AP(:,2).*AP(:,6) > 0);
if hasA                                       % antennas, mounts, platforms (P.appur): wind with each tower wind case
    cs(end+1:end+4,:) = {'WA0', 'windA', [V 0 Gt meth];  'WA45', 'windA', [V 45 Gt meth];
                         'WA90', 'windA', [V 90 Gt meth];  'WAI', 'windA', [Vi 0 Gt meth]};
    if hasL, cs(end+1,:) = {'LL', 'live', [0 0 0 0]}; end
end
cases = struct('name', cs(:,1).', 'type', cs(:,2).', 'p', cs(:,3).');
nm = cs(:,1).';
    function f = fx(varargin)
        f = zeros(1, numel(nm));
        for i = 1:2:numel(varargin), f(strcmp(nm, varargin{i})) = varargin{i+1}; end
    end
C = cell(0,4);
    function add(name, f, note, use)
        if nargin < 4, use = true; end
        C(end+1,:) = {name, use, f, note};
    end
switch lower(code)
    case 'generic'
        add('Everyday (no wind)',       fx('DL',1,'WV',1), 'all factors 1.0: edit as required');
        add('Wind normal to the line',  fx('DL',1,'WV',1,'WT0',1,'WW0',1,'ANG',1), '');
        add('Wind at 45 deg',           fx('DL',1,'WV',1,'WT45',1,'WW45',1,'ANG',1), '');
        add('Wind along the line',      fx('DL',1,'WV',1,'WT90',1,'WW90',1,'ANG',1), '');
        add('Ice',                      fx('DL',1,'WV',1,'ICE',1,'ANG',1), '');
        add('Ice + wind',               fx('DL',1,'WV',1,'ICE',1,'WTI',1,'WWI',1,'ANG',1), '');
        add('Broken phase conductor',   fx('DL',1,'WV',1,'BWP',1), 'tension fraction in case BWP');
        add('Broken earthwire',         fx('DL',1,'WV',1,'BWE',1), 'tension fraction in case BWE');
        add('Construction / maintenance', fx('DL',1,'WV',1,'CM',1), 'point load in case CM');
    case 'is802'
        if ter >= 1 && ter <= 3
            g0 = sprintf('IS 802: Pd = 0.6 Vd^2, GT / Gc / Gi of Tables 6 and 7 (terrain %d), Cdt of Table 5', ter);
        else
            g0 = 'IS 802: V = Vd = VR k1 k2, pressure 0.6 Vd^2; Gt, Gc from the code tables (verify factors)';
        end
        sx = '';  if sf ~= 1, sx = sprintf('; x %.2f strength factor (clause 17)', sf); end
        add('Reliability: wind normal to the line', sf*fx('DL',1,'WV',1,'WT0',1,'WW0',1,'ANG',1), [g0 sx]);
        add('Reliability: wind at 45 deg', sf*fx('DL',1,'WV',1,'WT45',1,'WW45',1,'ANG',1), ...
            ['IS 802:1995 gives wind normal to the line only: verify that the edition used requires it' sx]);
        add('Reliability: wind along the line', sf*fx('DL',1,'WV',1,'WT90',1,'WW90',1,'ANG',1), ...
            ['IS 802:1995 gives wind normal to the line only: verify that the edition used requires it' sx]);
        add('Security: broken phase + 75 % wind', sf*fx('DL',1,'WV',1,'WT0',0.75,'WW0',0.75,'BWP',1,'ANG',1), ...
            ['IS 802: 50 % of the conductor tension with 75 % of the full wind pressure (IS 802:1995: no wind on suspension towers)' sx]);
        add('Security: broken earthwire + 75 % wind', sf*fx('DL',1,'WV',1,'WT0',0.75,'WW0',0.75,'BWE',1,'ANG',1), ...
            ['IS 802: 100 % of the earthwire tension with 75 % of the full wind pressure (IS 802:1995: no wind on suspension towers)' sx]);
        add('Safety: normal condition', sf*fx('DL',1,'WV',2,'CM',1,'CMT',1,'ANG',1), ...
            ['IS 802 13.3: no wind, 2 x wire loads, 1500 N lineman at each cross-arm (CM), tip load (CMT)' sx]);
        if aP > 0
            add('Safety: broken conductor', sf*fx('DL',1,'WV',2,'CM',1,'CMT',1,'ANG',1,'SBP',1), ...
                ['IS 802 12.3.3: 10 000 N per sub-conductor along the line, no wind, 2 x wire loads' sx]);
        end
        if aE > 0
            add('Safety: broken earthwire', sf*fx('DL',1,'WV',2,'CM',1,'CMT',1,'ANG',1,'SBE',1), ...
                ['IS 802 12.3.3: 5 000 N along the line, no wind, 2 x wire loads' sx]);
        end
        add('Anti-cascading: all wires broken one side', sf*fx('DL',1,'WV',1,'BWA',1), ...
            'angle towers only (IS 802 14); tension fractions in case BWA (verify against the code)', false);
    case 'iec60826'
        add('Wind normal to the line', fx('DL',1,'WV',1,'WT0',1,'WW0',1,'ANG',1), ...
            'IEC 60826: gamma = 1, reliability level via the return period of V; Gt, Gc from the code (verify)');
        add('Wind at 45 deg', fx('DL',1,'WV',1,'WT45',1,'WW45',1,'ANG',1), 'IEC 60826 wind direction case');
        add('Uniform ice', fx('DL',1,'WV',1,'ICE',1,'ANG',1), 't = design ice thickness of the return period');
        add('Ice + wind', fx('DL',1,'WV',1,'ICE',1,'WTI',1,'WWI',1,'ANG',1), ...
            'combined ice and wind: set t and Vi per the code combination (verify)');
        add('Security: broken phase (RSL)', fx('DL',1,'WV',1,'BWP',1), ...
            'residual static load: the fraction in BWP is a placeholder; the line section computes it (verify)');
        add('Security: broken earthwire (RSL)', fx('DL',1,'WV',1,'BWE',1), 'as above');
        add('Safety: maintenance, 2 x bare conductor loads', fx('DL',1,'WV',2), 'IEC 60826: lift points at twice the bare conductor loads');
    case 'asce74'
        add('NESC 250B Grade B district load', fx('DL',1.5,'WV',1.5,'ICE',1.5,'WTI',2.5,'WWI',2.5,'ANG',1.65), ...
            'factors 1.50 vertical, 2.50 transverse wind, 1.65 wire tension; set t and Vi to the district ice and wind');
        add('NESC 250C extreme wind, normal', fx('DL',1,'WV',1,'WT0',1,'WW0',1,'ANG',1), ...
            'factor 1.0 (RUS practice uses 1.10 on vertical loads); verify edition');
        add('Extreme wind at 45 deg', fx('DL',1,'WV',1,'WT45',1,'WW45',1,'ANG',1), 'ASCE 74 wind direction case (verify)');
        add('Extreme wind along the line', fx('DL',1,'WV',1,'WT90',1,'WW90',1,'ANG',1), 'verify that it is required');
        add('NESC 250D concurrent ice + wind', fx('DL',1,'WV',1,'ICE',1,'WTI',1,'WWI',1,'ANG',1), 'factor 1.0; t and Vi from the ASCE 74 maps');
        add('Security: broken phase', fx('DL',1,'WV',1,'BWP',1), 'residual load fraction in BWP is a placeholder (verify)');
        add('Construction and maintenance', fx('DL',1.5,'WV',1.5,'CM',1.5), 'factor 1.5 is a placeholder (verify)');
end
if hasA                                       % antenna wind takes the factor of the tower wind of the same direction;
    WP = {'WT0','WA0'; 'WT45','WA45'; 'WT90','WA90'; 'WTI','WAI'};    % platform live load joins the combinations
    iW = ismember(nm, WP(:,1));  iL = strcmp(nm, 'LL');  iD = strcmp(nm, 'DL');   % without wind, factor of DL
    for k = 1:size(C,1)
        f = C{k,3};
        for j = 1:size(WP,1), f(strcmp(nm, WP{j,2})) = f(strcmp(nm, WP{j,1})); end
        if any(iL) && all(f(iW) == 0), f(iL) = f(iD); end
        C{k,3} = f;
    end
end
comb = struct('name', C(:,1).', 'use', C(:,2).', 'f', C(:,3).', 'note', C(:,4).');
Ls = struct('code', code, 'clim', clim, 'cases', cases, 'comb', comb);
end
