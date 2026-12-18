function P = ts_setsec(P, addr, sec, m)
%TS_SETSEC  Put a section into the project at the place a design group takes its section from (m.dgaddr{k}):
%     'legS:p' 'horS:p' 'diaS:p'   panel tables P.pan (legs / ring at the top / diagonals of panel p)
%     'planS:l'                    plan bracing of level l (P.lev.planS)
%     'armsec:t:r'                 arm t: r = 1 top chord, 2 bottom chord, 3 bracing (P.armsec)
%     'cap:sec' 'cap:ring' 'cap:brace'   earthwire peak
%     'over:r'                     section override row r (P.sec.over)
%     'geom:<label>'               free-form model: every member whose design group is <label> (needs m, the model
%                                  the labels belong to; the label is then stored with the members)
%   addr may be a cell of addresses (all get the section). sec: 'L100x10', 'L120x80x8' or an area in cm^2 (text).
if iscell(addr)
    for i = 1:numel(addr)
        if nargin > 3, P = ts_setsec(P, addr{i}, sec, m); else, P = ts_setsec(P, addr{i}, sec); end
    end
    return
end
k = find(addr == ':', 1);  key = addr(1:k-1);  rest = addr(k+1:end);
switch key
    case {'legS','horS','diaS'}
        P.pan.(key){str2double(rest)} = sec;
    case 'planS'
        nl = numel(P.lev.z);
        if ~isfield(P.lev,'planS'), P.lev.planS = repmat({''}, 1, nl); end
        if numel(P.lev.planS) < nl, P.lev.planS(end+1:nl) = {''}; end
        P.lev.planS{str2double(rest)} = sec;
    case 'armsec'
        v = str2double(strsplit(rest, ':'));
        if size(P.armsec,2) < 3, P.armsec(:,3) = P.armsec(:,2); end
        P.armsec{v(1), v(2)} = sec;
    case 'cap'
        P.cap.(rest) = sec;
    case 'over'
        P.sec.over{str2double(rest), 5} = sec;
    case 'geom'
        if nargin < 4, m = ts_build(P); end
        G = ts_geom('fill', P.geom);  sel = strcmp(m.dg(:), rest);
        if numel(sel) ~= size(G.mem,1), error('ts_setsec:geom','The model does not match the member table.'); end
        G.sec(sel) = {sec};  G.dg(sel) = {rest};  P.geom = G;
    otherwise
        error('ts_setsec:addr','Unknown section address "%s".', addr);
end
end
