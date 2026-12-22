classdef GECKOInstaller
    % GECKOInstaller
    %   Support for installing and uninstalling
    %   Run GECKOInstaller.install to install (will set up the path in MATLAB)
    %   Run GECKOInstaller.uninstall to clear the path from MATLAB
    %   To install, you first need to cd to the GECKO root.

    methods (Static)
        function install
            GECKOInstaller.supersededNotice; % First, as the checks below can raise an error
            sourceDir = fileparts(which(mfilename));
            paths = GECKOInstaller.GetFilteredSubPaths(sourceDir, GECKOInstaller.FILE_FILTER);

            GECKOInstaller.checkRAVENversion('2.9.1'); % Minimum RAVEN version

            % Check unique function names
            if ~exist("checkFunctionUniqueness.m")
                error(['Cannot find RAVEN Toolbox in the MATLAB path. Make ' ...
                    'sure you have installed RAVEN in accordance to the ' ...
                    'following instructions, including running ''checkInstallation()'': ' ...
                    'https://github.com/SysBioChalmers/RAVEN/wiki/Installation'])
            else
                status=checkFunctionUniqueness(paths);
                if ~status
                    error(['You might have multiple GECKO installations in your ' ...
                        'MATLAB path. Rerun GECKOInstaller.install after ' ...
                        'resolving the conflicting functions.'])
                end
            end
            addpath(paths);
            savepath;
            GECKOInstaller.checkGECKOversion;
        end
        function supersededNotice
            % Printed on every install. Uses no warning() or error(), so that it
            % cannot be switched off and does not stop a script. Calls no RAVEN
            % function, as RAVEN might not be in the MATLAB path.
            fprintf('\n*** GECKO 3 IS SUPERSEDED BY GECKO 4 ***\n');
            fprintf('    GECKO 3 receives no further updates.\n');
            fprintf('    It can still be used, and the installation continues below.\n\n');
            fprintf('    GECKO 3 works only with RAVEN 2: to keep GECKO 3, keep RAVEN 2.\n');
            fprintf('    To change to GECKO 4, which requires RAVEN 3:\n');
            fprintf('    1. Remove GECKO 3:  %s\n',GECKOInstaller.webLink('https://github.com/SysBioChalmers/GECKO/wiki/Installation-and-upgrade#uninstall'));
            fprintf('    2. Remove RAVEN 2:  %s\n',GECKOInstaller.webLink('https://github.com/SysBioChalmers/RAVEN/wiki/Installation#uninstall'));
            fprintf('    3. Install RAVEN 3: %s\n',GECKOInstaller.webLink('https://raven-docs.readthedocs.io/en/latest/installation/raven.html'));
            fprintf('    4. Install GECKO 4: %s\n',GECKOInstaller.webLink('https://gecko-docs.readthedocs.io/en/latest/installation/'));
            fprintf('    What changes:       %s\n\n',GECKOInstaller.webLink('https://gecko-docs.readthedocs.io/en/latest/migrate.html'));
        end
        function str = webLink(url)
            % Clickable in the MATLAB desktop, the plain address elsewhere
            str = url;
            try
                if usejava('desktop')
                    str = ['<a href="' url '">' url '</a>'];
                end
            catch
            end
        end
        function uninstall
            sourceDir = fileparts(which(mfilename));
            paths = GECKOInstaller.GetFilteredSubPaths(sourceDir, GECKOInstaller.FILE_FILTER);
            rmpath(paths);
            savepath;
        end
        function path = getGECKOMainPath()
            path = fileparts(which(mfilename));
            path = strrep(path, '\', '/'); %get rid of backslashes in Windows
            if ~endsWith(path, '/')
                path = strcat(path,'/');
            end
        end

        function newPaths = GetFilteredSubPaths(path_, filter_)
            pathSep = pathsep();
            %Check that there are no separators in the path - that will cause
            %problems since the separator is used to separate paths in a string
            if contains(path_, pathSep)
                error('The path in which GECKO resides may not contain semicolons for this installation to work!');
            end
            paths = genpath(path_);
            splitPaths = strsplit(paths, pathSep);
            %remove the last, it is empty
            splitPaths = splitPaths(1,1:end-1);
            matches = regexp(splitPaths, filter_, 'match');
            okPaths = cellfun(@isempty, matches);
            pathsLeft = splitPaths(1,okPaths);
            newPaths = char(join(pathsLeft, pathSep));
        end

        function checkRAVENversion(minmVer)
            wrongVersion = false;
            isRaven3 = false;
            try
                [currVer, installType] = checkInstallation('versionOnly');
                if strcmp(currVer,'develop')
                    printOrange('WARNING: Cannot determine your RAVEN version as it is in a development branch.\n');
                else                
                    currVerNum = str2double(strsplit(currVer,'.'));
                    isRaven3 = currVerNum(1) > 2;
                    minmVerNum = str2double(strsplit(minmVer,'.'));
                    if currVerNum(1) ~= minmVerNum(1)
                        wrongVersion = currVerNum(1) < minmVerNum(1);
                    elseif currVerNum(2) ~= minmVerNum(2)
                        wrongVersion = currVerNum(2) < minmVerNum(2);
                    else
                        wrongVersion = currVerNum(3) < minmVerNum(3);
                    end
                end
            catch
                warning(['Cannot find RAVEN Toolbox in the MATLAB path, or the version ' ...
                    'is too old for this GECKO version (RAVEN ' minmVer ' is required). ' ...
                    'Make sure you have installed RAVEN following the instructions available '...
                    '<a href="https://github.com/SysBioChalmers/RAVEN/wiki/Installation#installation-instructions">here</a>, '...
                    'including running ''checkInstallation()''.'])
            end
            if isRaven3
                error(['GECKO 3 does not work with RAVEN %s, it requires RAVEN 2. ' ...
                    'Install GECKO 4 to use RAVEN 3, or replace RAVEN 3 by RAVEN 2 to keep GECKO 3.'],currVer)
            end
            if wrongVersion
                switch installType
                    case 0
                        installType = 'advanced';
                    case 1
                        installType = 'easy';
                    case 2
                        installType = 'medium';
                end
                error(['Installed RAVEN version is %s, while the minimum is %s. '...
                    'Upgrade RAVEN by following the instructions available ' ...
                    '<a href="https://github.com/SysBioChalmers/RAVEN/wiki/Installation#upgrade-raven-after-' ...
                    installType '-installation">here</a>. Do not attempt to run GECKO before upgrading.'], ...
                    currVer,minmVer)
            end
        end

        function checkGECKOversion
            sourceDir = fileparts(which(mfilename));
            hasGit=isfolder(fullfile(sourceDir,'.git'));
            
            if exist(fullfile(sourceDir,'version.txt'), 'file') == 2
                currVer = fgetl(fopen(fullfile(sourceDir,'version.txt')));
                fclose('all');
                fprintf('GECKO version %s installed',currVer)
                try
                    newVer=strtrim(webread('https://raw.githubusercontent.com/SysBioChalmers/GECKO/main/version.txt'));
                    newVerNum=str2double(strsplit(newVer,'.'));
                    currVerNum=str2double(strsplit(currVer,'.'));
                    for i=1:3
                        if currVerNum(i)<newVerNum(i)
                            fprintf(', newer version %s is available',newVer)
                            if hasGit
                                fprintf('\nRun git pull in your favourite git client to update GECKO\n');
                            else
                                fprintf('\nInstructions on how to upgrade <a href="https://github.com/SysBioChalmers/GECKO/wiki/Installation-and-upgrade#installation">here</a>\n');
                            end
                            break
                        elseif i==3
                            fprintf('\n');
                        end
                    end
                catch
                    fprintf('\n');
                end
            else
                fprintf('GECKO installed, unknown version (cannot find version.txt).\n')
            end
        end
    end

    properties (Constant)
        FILE_FILTER = '.*\.git|.idea|tutorials.*|.github|_MACOSX|doc';
    end
end
