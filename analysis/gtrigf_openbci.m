function [EEG, pulses] = gtrigf_light(EEG, sensor, config, visualCheck)
% GTRIGF_LIGHT Detect and label optical triggers by their pulse duration.
%
% config.lightPulse = {'C50',50; 'C100',100; 'C150',150; 'C200',200};
% config.lightThreshold = 500;   % ADC reading: active pulses are below this
% config.lightToleranceMs = 20;  % maximum error allowed for classification
% Optional: config.lightWindowSec = [startSec endSec];
%
% EEG must be continuous and built from the same RAW recording as sensor.
% All pulse candidates are returned in pulses; only accepted ones become events.

    if nargin < 4, visualCheck = false; end
    sensor = double(sensor(:));
    fs = EEG.srate;
    assert(EEG.trials == 1 && EEG.pnts == numel(sensor), ...
        'EEG and sensor must come from the same continuous recording.');

    names = config.lightPulse(:,1);
    durations = cell2mat(config.lightPulse(:,2));
    threshold = config.lightThreshold;
    tolerance = config.lightToleranceMs;

    % Three-point median suppresses isolated single-sample spikes.
    active = movmedian(sensor, 3) < threshold;

    % Falling/rising threshold crossings; offset is first inactive sample.
    edges = diff([false; active; false]);
    onset = find(edges == 1);
    offset = find(edges == -1);
    measuredMs = (offset - onset) / fs * 1000;
    seconds = (onset - 1) / fs;

    % Find the nearest configured duration for each pulse.
    [errorMs, idx] = min(abs(measuredMs - durations(:)'), [], 2);
    accepted = errorMs <= tolerance & onset > 1 & offset <= numel(sensor);

    % Optional: ignore calibration/exiting activity outside the experiment.
    if isfield(config, 'lightWindowSec') && ~isempty(config.lightWindowSec)
        accepted = accepted & seconds >= config.lightWindowSec(1) ...
                            & seconds <= config.lightWindowSec(2);
    end

    labels = repmat("UNMATCHED", numel(onset), 1);
    labels(accepted) = string(names(idx(accepted)));

    pulses = table(onset, seconds, measuredMs, labels, errorMs, accepted, ...
        'VariableNames', {'sample','seconds','measuredMs', ...
                          'label','errorMs','accepted'});

    % EEGLAB events: analogous to the category fields added by gtrigf.
    for k = find(accepted(:))'
        e = numel(EEG.event) + 1;
        EEG.event(e).type = char(labels(k));
        EEG.event(e).latency = onset(k); % EEGLAB uses 1-based samples
        EEG.event(e).lightPulse = char(labels(k));
        EEG.event(e).pulseDurationMs = measuredMs(k);
    end
    EEG = eeg_checkset(EEG, 'eventconsistency');

    if visualCheck
        fprintf('Accepted %d of %d candidate pulses.\n', ...
            nnz(accepted), numel(onset));
        disp(pulses)
        t = (0:numel(sensor)-1) / fs;
        figure; plot(t, sensor); hold on
        plot(seconds(accepted), sensor(onset(accepted)), 'go');
        plot(seconds(~accepted), sensor(onset(~accepted)), 'rx');
        xlabel('Time (s)'); ylabel('D12 reading');
        title('Optical triggers: green = accepted, red = unmatched');
    end
end
