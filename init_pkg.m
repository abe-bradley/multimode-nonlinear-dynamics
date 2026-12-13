function init_pkg()
%INIT_PKG Activate the MATLAB code in this MND checkout.
    root = fileparts(mfilename('fullpath'));
    folders = {};
    excluded = {'tests','Data','Results','outputs','Exports','Recycling', ...
        'Residual','build','archive','backup','backups','Launchers','matlab_test_preferences'};
    for tree = {'Functions','Operators'}
        top = fullfile(root,'MATLAB',tree{1});
        candidates = strsplit(genpath(top),pathsep);
        for k = 1:numel(candidates)
            candidate = candidates{k};
            if isempty(candidate), continue; end
            parts = strsplit(candidate(numel(top)+1:end),filesep);
            if any(ismember(lower(string(parts)),lower(string(excluded)))) || any(startsWith(parts,'.'))
                continue;
            end
            if strcmp(candidate,top) || ~isempty(dir(fullfile(candidate,'*.m')))
                folders{end+1} = candidate; %#ok<AGROW>
            end
        end
    end
    old = strsplit(path,pathsep);
    own = startsWith(old,[root filesep],'IgnoreCase',ispc) | strcmp(old,root);
    if any(own), rmpath(old{own}); end
    cd(root);
    addpath(strjoin([{root}, folders],pathsep));
    clear codes_root
end
