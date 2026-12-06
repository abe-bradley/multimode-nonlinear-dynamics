function root_folder = codes_root()
%CODES_ROOT Root of this MND package or its project-local snapshot.
%   Independent of the workspace name and current working directory.
    root_folder = fileparts(mfilename('fullpath'));
    while ~isfolder(fullfile(root_folder,'MATLAB','Functions'))
        parent_folder = fileparts(root_folder);
        if strcmp(parent_folder,root_folder) || isempty(parent_folder)
            error('codes_root:RootNotFound', ...
                'Cannot locate the MND package root containing MATLAB/Functions.');
        end
        root_folder = parent_folder;
    end
end
