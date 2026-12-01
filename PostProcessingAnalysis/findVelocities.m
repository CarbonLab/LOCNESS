
% Calculate vertical and horizontal speeds for s209, s210, and s069.
%
% Assumptions:
%   - CTD time differences are in seconds.
%   - Depth is in metres, positive down.
%   - Navigation timestamps are Unix seconds.
%   - GPS-derived horizontal speed is speed over ground.
%   - For s069, time(:,1) is the dive/descent start and
%     time(:,2) is the ascent start.
%
% NOTE for s069:
%   max depth / (time(:,2)-time(:,1)) estimates average descent
%   speed only if those timestamps mark the start of descent and
%   the start of ascent. Ascent speed cannot be calculated without
%   the ascent end time or sample-level ascent timing.

clear satdata

dataDir = "/Users/straylor/Library/CloudStorage/GoogleDrive-straylor@mbari.org/My Drive/LOCNESS/data";

gliders = ["s209", "s210", "s069"];

fileNames = [
    "2507020902_LocNESS.mat"
    "2508021001_LocNESS.mat"
    "25706901_LocNESS.mat"
];

results = struct();

for g = 1:numel(gliders)

    gname = char(gliders(g));
    filePath = fullfile(dataDir, fileNames(g));

    S = load(filePath);

    if ~isfield(S, 'satdata')
        error('File %s does not contain satdata.', fileNames(g));
    end

    satdata = S.satdata;
    fprintf('\nProcessing %s...\n', gname);

    %% 1. Extract depth and sample times

    isS069 = strcmp(gname, 's069');

    if isfield(satdata, 'ctd')
        depthCells = satdata.ctd.depth;
        timeCells  = satdata.ctd.time;
        hasSampleTimes = iscell(timeCells);
    else
        depthCells = satdata.depth;
        timeCells = {};
        hasSampleTimes = false;
    end

    allDescent = [];
    allAscent = [];
    descentSpeedProxy = [];

    %% 2. Vertical speeds

    if hasSampleTimes

        % s209 / s210: calculate sample-level vertical velocities
        for i = 1:numel(depthCells)

            z = depthCells{i}(:);
            t = timeCells{i}(:);

            if numel(z) ~= numel(t) || numel(z) < 2
                continue
            end

            valid = isfinite(z) & isfinite(t);
            z = z(valid);
            t = t(valid);

            if numel(z) < 2
                continue
            end

            dt = diff(t);
            dz = diff(z);

            % Positive = descending; negative = ascending
            w = dz ./ dt;

            invalid = dt <= 0 | ~isfinite(dt) | ~isfinite(dz);
            w(invalid) = NaN;

            allDescent = [allDescent; ...
                w(w > 0 & isfinite(w))]; %#ok<AGROW>

            allAscent = [allAscent; ...
                -w(w < 0 & isfinite(w))]; %#ok<AGROW>
        end

    elseif isS069

        % s069: profile-level timestamps, not sample-level times.
        % Estimate descent speed from maximum depth / descent duration.
        t = satdata.time;

        if size(t, 2) ~= 2
            warning('s069 time is not an N-by-2 matrix; cannot estimate descent speed.');
        else
            nProfiles = min(numel(depthCells), size(t, 1));

            for i = 1:nProfiles

                z = depthCells{i}(:);
                tDive = t(i, 1);
                tAscent = t(i, 2);

                z = z(isfinite(z));

                if isempty(z) || ...
                        ~isfinite(tDive) || ~isfinite(tAscent) || ...
                        tAscent <= tDive
                    continue
                end

                maxDepth = max(z);
                descentDuration = tAscent - tDive;

                if maxDepth > 0 && descentDuration > 0
                    descentSpeedProxy(end+1, 1) = ...
                        maxDepth / descentDuration; %#ok<AGROW>
                end
            end
        end

        % No ascent speeds are calculated for s069 because the
        % ascent duration/end time is not available in this structure.
    end

    %% 3. Horizontal ground speed

    lat = satdata.lat;
    lon = satdata.lon;
    tGPS = satdata.time;

    latGPS = [];
    lonGPS = [];
    timeGPS = [];

    if isS069 && ismatrix(tGPS) && size(tGPS, 2) == 2 && ...
            isvector(lat) && isvector(lon) && ...
            numel(lat) == numel(lon) && ...
            numel(lat) == numel(tGPS)

        % IMPORTANT: interleave each profile's two timestamps.
        % MATLAB's tGPS(:) would instead put all first-column times
        % before all second-column times.
        latGPS = lat(:);
        lonGPS = lon(:);
        timeGPS = reshape(tGPS.', [], 1);

    elseif isvector(lat) && isvector(lon) && ...
            numel(lat) == numel(lon) && ...
            numel(tGPS) == numel(lat)

        % Matching navigation vectors
        latGPS = lat(:);
        lonGPS = lon(:);
        timeGPS = tGPS(:);

    elseif ismatrix(tGPS) && size(tGPS, 2) == 2 && ...
            isvector(lat) && isvector(lon) && ...
            numel(lat) == size(tGPS, 1) && ...
            numel(lon) == size(tGPS, 1)

        % One position per profile: use midpoint timestamp
        latGPS = lat(:);
        lonGPS = lon(:);
        timeGPS = mean(tGPS, 2, 'omitnan');

    elseif isequal(size(lat), size(lon)) && ...
            isequal(size(lat), size(tGPS))

        latGPS = lat(:);
        lonGPS = lon(:);
        timeGPS = tGPS(:);

    else
        warning('%s: GPS position/time dimensions do not match. Skipping horizontal speed.', gname);
    end

    horizontalSpeed = [];

    if numel(timeGPS) >= 2

        validGPS = isfinite(latGPS) & isfinite(lonGPS) & ...
                   isfinite(timeGPS) & ...
                   abs(latGPS) <= 90 & abs(lonGPS) <= 180;

        latGPS = latGPS(validGPS);
        lonGPS = lonGPS(validGPS);
        timeGPS = timeGPS(validGPS);

        [timeGPS, order] = sort(timeGPS);
        latGPS = latGPS(order);
        lonGPS = lonGPS(order);

        % Remove duplicate timestamps so intervals are positive
        [timeGPS, uniqueIdx] = unique(timeGPS, 'stable');
        latGPS = latGPS(uniqueIdx);
        lonGPS = lonGPS(uniqueIdx);

        if numel(timeGPS) >= 2
            dtGPS = diff(timeGPS);

            R = 6371000; % Earth radius in metres

            phi1 = deg2rad(latGPS(1:end-1));
            phi2 = deg2rad(latGPS(2:end));
            dphi = phi2 - phi1;
            dlambda = deg2rad(diff(lonGPS));

            a = sin(dphi/2).^2 + ...
                cos(phi1).*cos(phi2).*sin(dlambda/2).^2;

            a = min(1, max(0, a));
            distance = 2 * R * asin(sqrt(a));

            horizontalSpeed = distance ./ dtGPS;

            horizontalSpeed(dtGPS <= 0 | ...
                ~isfinite(dtGPS)) = NaN;

            horizontalSpeed = horizontalSpeed( ...
                isfinite(horizontalSpeed) & horizontalSpeed >= 0);
        end
    end

    %% 4. Store results

    results.(gname).horizontalSpeed = horizontalSpeed;

    results.(gname).meanHorizontalSpeed = ...
        mean(horizontalSpeed, 'omitnan');
    results.(gname).medianHorizontalSpeed = ...
        median(horizontalSpeed, 'omitnan');

    results.(gname).meanDescentSpeed = ...
        mean(allDescent, 'omitnan');
    results.(gname).medianDescentSpeed = ...
        median(allDescent, 'omitnan');

    results.(gname).meanAscentSpeed = ...
        mean(allAscent, 'omitnan');
    results.(gname).medianAscentSpeed = ...
        median(allAscent, 'omitnan');

    results.(gname).descentSpeedProxy = descentSpeedProxy;

    results.(gname).meanDescentSpeedProxy = ...
        mean(descentSpeedProxy, 'omitnan');
    results.(gname).medianDescentSpeedProxy = ...
        median(descentSpeedProxy, 'omitnan');

    fprintf(['%s: %d sample-level descent rates, %d sample-level ' ...
        'ascent rates, %d horizontal intervals, %d descent proxies\n'], ...
        gname, numel(allDescent), numel(allAscent), ...
        numel(horizontalSpeed), numel(descentSpeedProxy));

end

%% 5. Summary table

nG = numel(gliders);

meanDescent = NaN(nG,1);
medianDescent = NaN(nG,1);
meanAscent = NaN(nG,1);
medianAscent = NaN(nG,1);
meanHorizontal = NaN(nG,1);
medianHorizontal = NaN(nG,1);
meanDescentProxy = NaN(nG,1);
medianDescentProxy = NaN(nG,1);

for g = 1:nG
    r = results.(char(gliders(g)));

    meanDescent(g) = r.meanDescentSpeed;
    medianDescent(g) = r.medianDescentSpeed;
    meanAscent(g) = r.meanAscentSpeed;
    medianAscent(g) = r.medianAscentSpeed;
    meanHorizontal(g) = r.meanHorizontalSpeed;
    medianHorizontal(g) = r.medianHorizontalSpeed;
    meanDescentProxy(g) = r.meanDescentSpeedProxy;
    medianDescentProxy(g) = r.medianDescentSpeedProxy;
end

summary = table(gliders, ...
    meanDescent, medianDescent, ...
    meanAscent, medianAscent, ...
    meanHorizontal, medianHorizontal, ...
    meanDescentProxy, medianDescentProxy, ...
    'VariableNames', { ...
    'Glider', ...
    'MeanDescent_mps', 'MedianDescent_mps', ...
    'MeanAscent_mps', 'MedianAscent_mps', ...
    'MeanHorizontalGround_mps', 'MedianHorizontalGround_mps', ...
    'MeanS069DescentProxy_mps', 'MedianS069DescentProxy_mps'});

disp(summary)
```
