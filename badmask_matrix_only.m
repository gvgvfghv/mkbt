function badMask = badmask_matrix_only(EEG, params)
%BADMASK_MATRIX_ONLY Generate logical mask of bad channel/epoch combinations.
%   badMask = BADMASK_MATRIX_ONLY(EEG) returns a logical matrix of size
%   [nChan x nEpoch x 7] indicating whether a channel/epoch violates any of
%   the seven automated artifact criteria described in the project
%   specification. EEG must be an epoched EEGLAB structure whose data are in
%   microvolts. BADMASK_MATRIX_ONLY does not modify EEG and does not save
%   anything to disk.
%
%   badMask = BADMASK_MATRIX_ONLY(EEG, PARAMS) overrides the default
%   thresholds using fields from PARAMS. Unknown fields are ignored.
%
%   The seven reasons (third dimension) are:
%       1. Peak-to-peak or absolute amplitude threshold.
%       2. Baseline absolute mean above threshold.
%       3. Instantaneous jump (point-to-point difference) above threshold.
%       4. High-frequency (EMG) contamination.
%       5. Low spatial correlation with the global field.
%       6. Flat line segments.
%       7. Frontal blink surrogate detection.
%
%   See the project documentation for full details on each metric.
%
%   Example:
%       EEG = pop_loadset('sub01_block1.set');
%       badMask = badmask_matrix_only(EEG);
%
%       params = struct('pp_amp_thresh', 180, 'corr_r', 0.35);
%       badMask2 = badmask_matrix_only(EEG, params);
%
%   This function requires EEGLAB's eegfiltnew function to be on the MATLAB
%   path.

    if nargin < 1
        error('badmask_matrix_only:NotEnoughInputs', ...
            'Function requires at least the EEG structure as input.');
    end

    if exist('eegfiltnew', 'file') == 0
        error('badmask_matrix_only:MissingDependency', ...
            'EEGLAB''s eegfiltnew function is required but was not found on the path.');
    end

    % Default parameters (microvolts and milliseconds where applicable)
    P = struct( ...
        'pp_amp_thresh',     150, ...
        'abs_amp_thresh',    100, ...
        'baseline_abs_mean', 50, ...
        'diff_jump',         50, ...
        'emg_band',          [20 40], ...
        'emg_z',             3, ...
        'corr_band',         [1 30], ...
        'corr_r',            0.4, ...
        'flatline_win_ms',   200, ...
        'flatline_std',      1, ...
        'frontal_regex',     '^(Fp|AF|F)', ...
        'linefreq',          50); %#ok<NASGU>

    if nargin > 1 && ~isempty(params)
        if ~isstruct(params)
            error('badmask_matrix_only:InvalidParams', ...
                'Optional parameter overrides must be provided as a struct.');
        end
        paramFields = fieldnames(params);
        for k = 1:numel(paramFields)
            fname = paramFields{k};
            if isfield(P, fname)
                P.(fname) = params.(fname);
            else
                warning('badmask_matrix_only:UnknownParam', ...
                    'Ignoring unknown parameter field "%s".', fname);
            end
        end
    end

    requiredFields = {'data', 'srate', 'times'};
    for k = 1:numel(requiredFields)
        if ~isfield(EEG, requiredFields{k})
            error('badmask_matrix_only:MissingField', ...
                'EEG structure is missing the required field "%s".', requiredFields{k});
        end
    end

    data = double(EEG.data);
    [nChan, nPnt, nEpoch] = size(data);

    if nChan == 0 || nPnt == 0 || nEpoch == 0
        error('badmask_matrix_only:EmptyData', 'EEG.data must be a non-empty 3-D matrix.');
    end

    if numel(EEG.times) ~= nPnt
        error('badmask_matrix_only:TimesMismatch', ...
            'Length of EEG.times (%d) does not match the number of points (%d).', ...
            numel(EEG.times), nPnt);
    end

    if ~isfield(EEG, 'chanlocs') || isempty(EEG.chanlocs)
        chanLabels = repmat({''}, 1, nChan);
    else
        chanLabels = cell(1, nChan);
        for ch = 1:nChan
            if ch <= numel(EEG.chanlocs) && isfield(EEG.chanlocs(ch), 'labels') && ...
                    ~isempty(EEG.chanlocs(ch).labels)
                chanLabels{ch} = EEG.chanlocs(ch).labels;
            else
                chanLabels{ch} = '';
            end
        end
    end

    times = double(EEG.times(:)');
    baselineIdx = find(times >= -200 & times <= 0);
    if isempty(baselineIdx)
        error('badmask_matrix_only:BaselineRange', ...
            'Baseline interval [-200, 0] ms is outside EEG.times.');
    end

    data(~isfinite(data)) = 0;

    badMask = false(nChan, nEpoch, 7);

    % Reason 1: Peak-to-peak and absolute amplitude thresholds
    maxVal = reshape(max(data, [], 2), nChan, nEpoch);
    minVal = reshape(min(data, [], 2), nChan, nEpoch);
    peakToPeak = maxVal - minVal;
    absMax = reshape(max(abs(data), [], 2), nChan, nEpoch);
    badMask(:, :, 1) = peakToPeak > P.pp_amp_thresh | absMax > P.abs_amp_thresh;

    % Reason 2: Baseline absolute mean
    baselineAbsMean = reshape(mean(abs(data(:, baselineIdx, :)), 2), nChan, nEpoch);
    badMask(:, :, 2) = baselineAbsMean > P.baseline_abs_mean;

    % Reason 3: Instantaneous jump
    if nPnt > 1
        pointDiff = diff(data, 1, 2);
        maxJump = reshape(max(abs(pointDiff), [], 2), nChan, nEpoch);
        badMask(:, :, 3) = maxJump > P.diff_jump;
    end

    srate = double(EEG.srate);
    emgRMS = zeros(nChan, nEpoch);
    corrVals = ones(nChan, nEpoch);
    frontalMask = regexpi(chanLabels, P.frontal_regex);
    frontalIdx = find(~cellfun(@isempty, frontalMask));
    otherIdx = setdiff(1:nChan, frontalIdx);
    blinkMask = false(nChan, nEpoch);

    for e = 1:nEpoch
        Xe = data(:, :, e);

        % High-frequency (EMG) band power
        Xe_emg = eegfiltnew(Xe, srate, P.emg_band(1), P.emg_band(2));
        emgRMS(:, e) = sqrt(mean(Xe_emg .^ 2, 2));

        % Band-pass data for correlation and blink surrogate
        Xe_bp = eegfiltnew(Xe, srate, P.corr_band(1), P.corr_band(2));
        Xe_bp = Xe_bp - mean(Xe_bp, 2);

        ref = mean(Xe_bp, 1);
        ref = ref - mean(ref);
        refEnergy = sqrt(sum(ref .^ 2));
        channelEnergy = sqrt(sum(Xe_bp .^ 2, 2));
        numerator = sum(Xe_bp .* ref, 2);
        corrEpoch = numerator ./ (channelEnergy * refEnergy + eps);
        corrEpoch(~isfinite(corrEpoch)) = 0;
        corrVals(:, e) = max(min(corrEpoch, 1), -1);

        if ~isempty(frontalIdx)
            Xe_front = Xe_bp(frontalIdx, :);
            Xe_front = Xe_front - mean(Xe_front(:, baselineIdx), 2);
            frontalMean = mean(Xe_front, 1);
            frontalPeak = max(abs(frontalMean));

            if isempty(otherIdx)
                otherPeak = 0;
            else
                Xe_other = Xe_bp(otherIdx, :);
                Xe_other = Xe_other - mean(Xe_other(:, baselineIdx), 2);
                otherMean = mean(Xe_other, 1);
                otherPeak = max(abs(otherMean));
            end

            if frontalPeak > P.abs_amp_thresh && frontalPeak > (1.25 * otherPeak + eps)
                blinkMask(frontalIdx, e) = true;
            end
        end
    end

    % Reason 4: EMG contamination using z-score of band-limited RMS
    emgMean = mean(emgRMS, 2);
    emgStd = std(emgRMS, 0, 2);
    emgZ = (emgRMS - emgMean) ./ (emgStd + eps);
    badMask(:, :, 4) = emgZ > P.emg_z;

    % Reason 5: Low spatial correlation
    corrVals(~isfinite(corrVals)) = -1;
    badMask(:, :, 5) = corrVals < P.corr_r;

    % Reason 6: Flat line detection (moving standard deviation)
    flatMask = false(nChan, nEpoch);
    if nPnt >= 1
        flatWin = max(1, round(P.flatline_win_ms / 1000 * srate));
        flatWin = min(flatWin, nPnt);
        for e = 1:nEpoch
            Xe = data(:, :, e);
            movStd = movstd(Xe', flatWin, 0, 1);
            minStd = min(movStd, [], 1);
            flatMask(:, e) = minStd' < P.flatline_std;
        end
    end
    badMask(:, :, 6) = flatMask;

    % Reason 7: Frontal blink surrogate
    badMask(:, :, 7) = blinkMask;

    badMask = logical(badMask);
end

