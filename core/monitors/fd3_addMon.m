function [mons, pm] = fd3_addMon(mons, pm)
%FD3_ADDMON  Append a plane monitor or a single monitor to the monitor list.
%   [MONS, PM] = FD3_ADDMON(MONS, PM)
%     PM with field .mon (plane monitor from FD3_PLANEMON 'make'): its component monitors are
%     appended and PM.mon(q).slot is set to their index in MONS.
%     PM without .mon (single monitor struct .comp .box .omega): appended, PM.slot set.
if isempty(mons), mons = struct('comp', {}, 'box', {}, 'omega', {}); end
if isfield(pm, 'mon')
    for q = 1:numel(pm.mon)
        mons(end + 1) = struct('comp', pm.mon(q).comp, 'box', pm.mon(q).box, 'omega', pm.mon(q).omega); %#ok<AGROW>
        pm.mon(q).slot = numel(mons);
    end
else
    mons(end + 1) = struct('comp', pm.comp, 'box', pm.box, 'omega', pm.omega(:)');
    pm.slot = numel(mons);
end
end
