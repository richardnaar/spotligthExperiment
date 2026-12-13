clear all


codePath = matlab.desktop.editor.getActiveFilename;
mainPath = fileparts(codePath);

eeglabDir = 'C:\Users\richard1\OneDrive - Tartu Ülikool\Otse UT arvutist\Dokumendid\EEGLAB versions\eeglab2023.0';                                                           % eeglab program directory    
 
locfile     =   'C:\Users\pcadmin\Documents\dok\TARU\eeglab2023.0\64_4EOG.ced';                                     % dir of the electrode location file 

pSensorPath = [mainPath, '\openbci\photosensor\'];
eegPath = [mainPath, '\EEG\']; % eegPath = [codePath, 'eeg\'];
bciPath = [mainPath, '\openbci\'];

% addpath(pSensorPath)
addpath(mainPath)
addpath(eeglabDir)
addpath(eegPath)
addpath(bciPath)

cd(mainPath)

eeglab(), close

% Open BCI on ilmselt: 250.63 Hz

%% trig
% 
% % Load the configuration
% run('trigger_config_myller_Tartu.m'); % run('trigger_config_myller.m'); % use the second version for Chemicum/new system recordings
% 
% 
% % Check if the config variable exists
% if ~exist('config', 'var')
%     error('Configuration file did not load correctly or "config" variable is missing.');
% end

%% Light sensor

impdir = pSensorPath;
implist = dir([impdir, '*.bdf']);

dati = 1; %  

[~, subName, ~] = fileparts(implist(dati).name);
    
ALLEEG = []; EEG = []; CURRENTSET = [];                                                                        % initialize EEGLAB data structures for the new round
        
EEG = pop_biosig([impdir, implist(dati).name]);
[ALLEEG EEG CURRENTSET] = pop_newset(ALLEEG, EEG, CURRENTSET, ...
    'setname', implist(dati).name); 
    
    
% EEG = gtrigf(EEG,config, 0, 'start');
% 
% triggerCounts = countTriggers(EEG, config);


% % Down-sample
% if EEG.srate ~= 500
%     EEG = pop_resample(EEG, 500);
% end

elec2plot = 73; % 73 erg1 == light sensor, 26 == Oz 59 = PO8

sensor_biosemi = EEG.data(elec2plot,:);
baseline = movmedian(sensor_biosemi, round(EEG.srate));
sensorCorrected = sensor_biosemi - baseline;

%% 
plot(sensorCorrected)

% plot(sensorCorrected(EEG.srate*200:EEG.srate*200+EEG.srate*5))
plot(EEG.data(elec2plot, EEG.srate*200:EEG.srate*200+EEG.srate*5))

%% test
% Detect negative-going pulses
active = movmedian(sensorCorrected(:), 3) < -28000;

edges = diff([false; active; false]);
onset = find(edges == 1);

% Calculate onset times and intervals
tBS = (onset - 1) / EEG.srate;
intervalsBS = diff(tBS) * 1000;

fprintf('Detected pulses: %d\n', numel(onset));
fprintf('Mean interval: %.3f ms\n', mean(intervalsBS));
fprintf('SD: %.3f ms\n', std(intervalsBS));
fprintf('First-to-last onset: %.3f s\n', tBS(end)-tBS(1));

%% test two

thresholds = -[18000 22000 26000 28000 30000 34000 38000 39000 40000, 41000,42000,43000,44000,45000,46000,47000];

s = movmedian(sensorCorrected(:), 3);
fs = EEG.srate;

n = zeros(numel(thresholds), 1);
meanWidth = nan(size(n));
meanInterval = nan(size(n));
totalDuration = nan(size(n));

for ti = 1:numel(thresholds)

    active = s < thresholds(ti);
    edges = diff([false; active; false]);

    onset = find(edges == 1);
    offset = find(edges == -1);

    n(ti) = numel(onset);

    if n(ti) == 120
        meanWidth(ti) = mean(offset - onset) / fs * 1000;
        meanInterval(ti) = mean(diff(onset)) / fs * 1000;
        totalDuration(ti) = (onset(end) - onset(1)) / fs;
    end
end

results = table(thresholds(:), n, meanWidth, ...
    meanInterval, totalDuration);

disp(results)


%% test 3

fs = EEG.srate;
dSensor = diff(double(sensorCorrected(:)));

% Detect the sharp negative and positive transitions
[~, onsetIdx] = findpeaks(-dSensor, ...
    'MinPeakHeight', 20000, ...
    'MinPeakDistance', round(0.5*fs));

[~, offsetIdx] = findpeaks(dSensor, ...
    'MinPeakHeight', 20000, ...
    'MinPeakDistance', round(0.5*fs));

fprintf('Onsets detected: %d\n', numel(onsetIdx));
fprintf('Offsets detected: %d\n', numel(offsetIdx));

% Compare durations if both detectors recover the same 120 pulses
if numel(onsetIdx) == 120 && numel(offsetIdx) == 120 ...
        && all(offsetIdx > onsetIdx)

    measuredMs = (offsetIdx - onsetIdx) / fs * 1000;
    intervalsMs = diff(onsetIdx) / fs * 1000;

    fprintf('Mean pulse duration: %.3f ms\n', mean(measuredMs));
    fprintf('Mean onset interval: %.3f ms\n', mean(intervalsMs));
    fprintf('SD onset interval: %.3f ms\n', std(intervalsMs));
    fprintf('First-to-last onset: %.3f s\n', ...
        (onsetIdx(end)-onsetIdx(1))/fs);
end


%%

config.lightPulse = {
    'C50',   50;
    'C100', 100;
    'C150', 150;
    'C200', 200;
};

config.lightToleranceMs = 8*3;

% Detect negative-going light pulses
config.lightThreshold = -43000;

[EEG, pulses] = gtrigf_openbci(EEG, sensorCorrected, config, true);

%% save biosemi

onsetBS = onsetIdx;
offsetBS = offsetIdx;
fsBS = EEG.srate;
EEG_biosemi = EEG;


% eegplot(EEG.data, 'srate', EEG.srate, 'events', EEG.event);
%% convert to bdf first

impdir = bciPath; implist = dir([impdir, '*.txt']);

subi = 1

subName = implist(subi).name;

fprintf('loading participant: %s \n', subName); 

opts = detectImportOptions([impdir, subName]);
% opts.DataLines = [7 Inf];

data = readtable([impdir, subName], opts);

% check the lightsensor

lightSensor = data{:,21};
plot(lightSensor)

%%

% Import EEG/EMG channels into EEGLAB
EEG = pop_importdata( ...
    'dataformat', 'array', ...
    'data', double(data{:,2:9})', ...
    'srate', 250, ...
    'nbchan', 8);

% Extract the light sensor
sensor = data.AnalogChannel1;

%%

config.lightPulse = {
    'C50',   50;
    'C100', 100;
    'C150', 150;
    'C200', 200;
};

config.lightThreshold = 500;
config.lightToleranceMs = 8*3;

[EEG, pulses] = gtrigf_openbci(EEG, sensor, config, true);

%%

tBS = (onsetBS - onsetBS(1)) / fsBS;
tOB = (pulses.sample - pulses.sample(1)) / EEG.srate;

driftMs = 1000 * (tOB - tBS);

figure
plot(driftMs, '.-')
xlabel('Pulse number')
ylabel('OpenBCI - BioSemi (ms)')
grid on

%% plot both together

%% Compare OpenBCI and BioSemi light sensor responses

% Sensor signals
sensorOB = double(sensor(:));  % OpenBCI analog signal from RAW
sensorBS = double(EEG_biosemi.data(elec2plot,:));

signals = {sensorOB, sensorBS};
fs = [EEG.srate, EEG_biosemi.srate];

% Retrieve previously detected events
types = ["C50", "C100", "C150", "C200"];
durations = [50, 100, 150, 200];

eventsOB = EEG.event;
eventsBS = EEG_biosemi.event;

selOB = ismember(string({eventsOB.type}), types);
selBS = ismember(string({eventsBS.type}), types);

onsets = {
    round([eventsOB(selOB).latency]), ...
    round([eventsBS(selBS).latency])
};

labels = {
    string({eventsOB(selOB).type}), ...
    string({eventsBS(selBS).type})
};

fprintf('OpenBCI: %d events; BioSemi: %d events\n', ...
    numel(onsets{1}), numel(onsets{2}));

% Time relative to detected onset (seconds)
t = -0.05:0.001:0.30;

figure
tiledlayout(2,2)

for ci = 1:4
    nexttile
    hold on

    for si = 1:2

        s = signals{si};
        rate = fs(si);
        pulseOnsets = onsets{si}(labels{si} == types(ci));

        traces = nan(numel(pulseOnsets), numel(t));

        for pi = 1:numel(pulseOnsets)

            onset = pulseOnsets(pi);

            % Extract samples around the onset
            idx = (onset-round(0.06*rate)): ...
                  (onset+round(0.32*rate));

            if idx(1) < 1 || idx(end) > numel(s)
                continue
            end

            % Interpolate onto a common time axis
            trace = interp1((idx-onset)/rate, s(idx), ...
                t, 'linear', NaN);

            % Baseline correction and polarity reversal
            trace = mean(trace(t >= -0.04 & t <= -0.01), ...
                'omitnan') - trace;

            traces(pi,:) = trace;
        end

        % Average first, then normalize to peak amplitude
        avg = mean(traces, 1, 'omitnan');
        peak = max(avg(t >= 0 & t <= (durations(ci)+20)/1000));

        avg = avg / peak;

        plot(t*1000, avg, 'LineWidth', 1.5)
    end

    xline(0, '--');
    xline(durations(ci), '--');

    title(types(ci))
    xlabel('Time from detected onset (ms)')
    ylabel('Normalized response')
    xlim([-40 280])
    grid on

    if ci == 1
        legend('OpenBCI', 'BioSemi', ...
            'Onset', 'Expected offset', ...
            'Location', 'best')
    end
end


%% save
% EEG = pop_saveset(EEG, ...
%     'filename', 'test_with_triggers.set');
%% This is a raw version, need to be cleaned and verified

impdir = eegPath; implist = dir([impdir, '*.bdf']);

subi = 1

subName = implist(subi).name;

fprintf('loading participant: %s \n', subName);                                                                     % print the file name to the Command Window

ALLEEG = []; EEG = []; CURRENTSET = [];    

EEG = pop_biosig([impdir, implist(subi).name]);
[ALLEEG EEG CURRENTSET] = pop_newset(ALLEEG, EEG, CURRENTSET, ...
    'setname', implist(subi).name);   


%% Triggers

EEG = gtrigf(EEG,config, 0, 'start');

triggerCounts = countTriggers(EEG, config);

%% Small correction, not needed in the actual version
% in_pilot_210826.bdf

for ij = 1:length(EEG.event)
    if strcmpi(EEG.event(ij).position, 'calib') && length(EEG.event(ij).cond) > 1
        if EEG.event(ij).cond == '2+4'
            EEG.event(ij).cond = '4';
        else
            EEG.event(ij).cond = '2';
        end
    end
end

%% Frequencies based on the refresh rate

monitor_refresh = 239.97; % 119.89; % 60.8
multip = round(monitor_refresh/60); 
% multip = monitor_refresh/60; 
nFrames = [7,5,4,3]*multip;

stim_frex = 1000./(1000/monitor_refresh*nFrames);
symbol_frex = 1000./(1000/monitor_refresh*11*multip);


%%

exg1 = find(strcmp('EXG1', {EEG.chanlocs.labels}));

% compute mastoid reference. here?
 
EEG = pop_reref(EEG, [exg1+4 exg1+5]);
[ALLEEG, EEG, CURRENTSET] = eeg_store(ALLEEG, EEG, CURRENTSET); 

% remove unnecessary
EEG.data = EEG.data([1:64 exg1:exg1+3],:); EEG.nbchan = 64; EEG.subject = implist(subi).name;          % remove unnecessary channels (64 head channels, 4 eyes, additional EMG channel)
[ALLEEG, EEG, CURRENTSET] = eeg_store(ALLEEG, EEG, CURRENTSET); 

EEG = pop_chanedit(EEG, 'load',{locfile 'filetype' 'autodetect'});                                     % edit channel locations structure of an EEGLAB dataset, EEG.chanlocs. 
[ALLEEG, EEG, CURRENTSET] = eeg_store(ALLEEG, EEG, CURRENTSET); 

%% DOWN-SAMPLE 
if EEG.srate == 500
else
    EEG = pop_resample(EEG, 500);
end

%% EOG electrodes
eogs = {'VEOG', 'HEOG'}; 

eogi = find(contains({EEG.chanlocs.labels}, eogs(1:2)));
EOG = EEG.data(eogi,:); EOGlocs = EEG.chanlocs(eogi);

EEG.data = EEG.data(1:end-length(eogi), :); EEG.chanlocs = EEG.chanlocs(1:end-length(eogi)); EEG.nbchan = 64;

%% Not implemented in the original
% % Maximum tolerated flatline duration. In seconds. If a channel has a longer flatline than this, it will be considered abnormal. 
% EEG = clean_flatlines(EEG, 5);
% 
% % see EEG.chaninfo.removedchans 
% [EEG, rej] = pop_rejchan(EEG, 'elec', 1:size(EEG.data,1) ,'threshold',8,'norm','on','measure','kurt'); 
% 
%% compute average reference *not in this project
% % eegplot(EEG.data, 'events', EEG.event) 
% EEG_ref = mean(EEG.data(1:end,:),1); % 1:64
% 
% % not adding EOG channel back at the moment
% % EEG.data = [EEG.data; EOG]; EEG.chanlocs(end+1) = EOGlocs; EEG.nbchan = EEG.nbchan + 1;
% 
% EEG.data = bsxfun(@minus, EEG.data(1:end,:), squeeze(EEG_ref)); % average reference (excluding EOG from the mean)
% 
% fprintf(['Averge reference (excluding EOG from the mean) \n'])


%% filter 
lowcutoff = 1;
revfilt = 0; % [0|1] reverse filter (i.e. bandpass filter to notch filter). {default 0}
plotfreqz = 0;
minphase = false; % defalut

[EEG, com, b] = pop_eegfiltnew(EEG, lowcutoff, 125, [], revfilt, [], plotfreqz, minphase);
%% Reject trials based on EOG

% True eccentricities
ecc = [-8 -3 -1 0 1 3 8];

HEOG_raw = EOG(3, :)-EOG(4, :);

HEOG = lowpass(double(HEOG_raw), 50, EEG.srate);


% 7 eccentricities x 4 calibrations 
eog_all = [];
for x = 1:7
    current_idx = find(strcmpi(config.cond{4+x}, {EEG.event.cond}));
    length(current_idx)
    % config.cond
    % figure(x); 
    % hold on
    for ij = 1:length(current_idx)
        current_eog = HEOG(round(EEG.event(current_idx(ij)).latency):round(EEG.event(current_idx(ij)).latency)+EEG.srate);
        eog_all(x,ij,:) = current_eog;
    end
    % plot(squeeze(mean(eog_all(x,:,:),2)))
    % hold off
    % pause()
end

% meanEOG = mean(eog_all(:,:,:),[3]);

% Mean HEOG during each calibration position
meanEOG = squeeze(mean(eog_all,3,'omitnan'));

% Remove the fixation offset separately for each calibration
zeroIdx = ecc == 0;

meanEOG_centered = ...
    meanEOG - meanEOG(zeroIdx,:);

%%
meanEOG_centered = meanEOG_centered(:, 2:4);
eog_exp = eog_all(:,2:4);

slope = nan(1,size(meanEOG_centered,2));
r = nan(1,size(meanEOG_centered,2));

calCol = {'b','r','k'};

figure()
hold on
for cali = 1:size(meanEOG_centered,2)

    p = polyfit( ...
        ecc, ...
        meanEOG_centered(:,cali)', ...
        1);

    slope(cali) = p(1);

    tmp = corrcoef( ...
        ecc, ...
        meanEOG_centered(:,cali)');

    r(cali) = tmp(1,2);

    fixationHEOG(cali) = median( ...
    squeeze(eog_exp(ecc == 0,cali,:)), ...
    'omitnan');

    % Scatter
    scatter(ecc, meanEOG_centered(:,cali) , 40, calCol{cali}, 'filled')
    
    % --- Fit regression line ---
    xfit = linspace(min(ecc), max(ecc), 100);
    yfit = polyval(p, xfit);
    
    plot(xfit, yfit, [calCol{cali},'-'], 'LineWidth', 2, 'HandleVisibility','off')


end
hold off

% disp(slope)
% disp(r)
oneDeg = median(abs(slope));

fprintf('1 degree HEOG criterion = %.2f uV\n',oneDeg);

%%

fprintf('\nCalibration quality:\n');

for cali = 1:length(slope)

    fprintf( ...
        'Calibration %d: slope = %.2f uV/deg, r = %.3f\n', ...
        cali, ...
        slope(cali), ...
        r(cali));

end

fprintf( ...
    'Mean criterion: %.2f uV = 1 degree\n', ...
    oneDeg);

%%

% electrode = 'PO8';
pool = {'PO3','PO4', 'PO7', 'PO8', 'O1', 'O2'};
% pool = {'PO3','PO4','PO7','PO8','O1','O2'};
% pool =  {'PO8', 'PO7'};

bestElecCandidates = { ...
    'I1','I2','Iz', ...
    'O1','O2','Oz', ...
    'PO3','PO4','PO7','PO8','PO9','PO10','POz', ...
    'P1','P2','P3','P4','P5','P6','P7','P8','P9','P10','Pz'};

elec2plot = find(ismember({EEG.chanlocs.labels}, pool));
% heog_smooth = smooth(HEOG,100);

% baseline

nBase = round(0.2 * EEG.srate);

start_idx = contains({EEG.event.position}, config.position{1});
training_idx = contains({EEG.event.training}, config.training{2});
allOnsets = find(start_idx.*training_idx);

onset = [EEG.event(condIndx).latency];

fixTime = nan(1,length(allOnsets));
fixHEOG = nan(1,length(allOnsets));

for ti = 1:length(allOnsets)

    idx = round(allOnsets(ti));

    fixIdx = idx : idx+nBase-1;

    fixHEOG(ti) = median(HEOG(fixIdx), 'omitnan');

    % Put the baseline estimate at the centre of the 200-ms interval
    fixTime(ti) = idx + round(nBase/2);

end

plot(fixHEOG,'o')



minSamples = EEG.srate*0.06;

% condi = 4;
for condi = 1:4
start_idx = contains({EEG.event.position}, config.position{1});
training_idx = contains({EEG.event.training}, config.training{2});
cond_idx = contains({EEG.event.cond}, config.cond{condi});
condIndx = find(start_idx.*cond_idx.*training_idx);
config.cond{condi}
% condIndx = find(contains({EEG.event.position}, config.position{1}));
onset = [EEG.event(condIndx).latency];

startInS = 0.526;
dur = 3.1;
meanComplexFFT = []; eventi_reject = 1;
for eventi = 1:length(onset)
    transient = startInS*EEG.srate; % in samples
    eventDur = dur*EEG.srate;
    current_data = mean(EEG.data(elec2plot, round(onset(eventi)+transient):round((onset(eventi)+(eventDur)-1)) ),1); % avg over electrodes
    fft_dat = fft(current_data);
    meanComplexFFT(:,eventi) = fft_dat; % coherent

    current_heog = HEOG(1, round(onset(eventi)):round((onset(eventi)+(eventDur)-1)) );
    current_heog = detrend(current_heog, 'linear');
    % heog_baseline = median(HEOG(:, round(onset(eventi)):round((onset(eventi))+EEG.srate/5) ));
    heog_baseline = median(current_heog(:,1:EEG.srate/5));
    % plot(heog_baseline-current_heog)
    % pause()

    outside = abs(current_heog-heog_baseline) > oneDeg*2;
    d = diff([false, outside, false]);
    
    runStart = find(d == 1);
    runEnd   = find(d == -1) - 1;
    
    runLength = runEnd - runStart + 1;
    
    rejectTrial = any(runLength >= minSamples);

    if rejectTrial == 0
        % fft_dat = fft(current_data);
        % meanComplexFFT(:,eventi_reject) = fft_dat; % coherent
        eventi_reject = eventi_reject + 1;
    end
    EOG_epochs(:,eventi) = heog_baseline-current_heog;
end
eventi_reject

juku = abs(mean(meanComplexFFT,2))/size(meanComplexFFT,1); % lose coherence
% juku = mean(meanComplexFFT,2);

hz = 0:1/(dur-startInS):EEG.srate/2;
% hz = (0:length(juku)-1) * (EEG.srate / length(juku));

% stem(hz(2:500), juku(2:500))
plot(hz(2:100), juku(2:100))

% eegplot(EEG.data, 'srate', EEG.srate, 'events', EEG.event);
% 
% skipbins = 1; 
% numbins = 3 + skipbins;
% 
% % Computing SNR
% for hzi = numbins + 1:length(juku) - numbins - 1
%     numer = juku(hzi);
%     denom = rms(juku([hzi-numbins:hzi-skipbins, hzi+skipbins:hzi+numbins]));
%     snrE(hzi) = numer./denom;
% end 
% 
% plot(hz(2:100), snrE(2:100))


%% just a test

% 
% plot(HEOG)
% hold
% plot(EEG.event(93).latency, fixationHEOG(1),'ro')
% plot(EEG.event(400).latency, fixationHEOG(2),'ro')
% plot(EEG.event(698).latency, fixationHEOG(3),'ro')
%% complex demod 
params.targetFreqs    = stim_frex;     % Hz; SSVEP frequencies of interest

params.epochPre       = -0.5;                    % seconds relative to event time (e.g. sync or flicker onset)
params.epochPost      =  3.5;                    % seconds after event

% Taper (square–cosine ramp) as fraction of window length at each edge
% e.g. 0.1 = 10% of the samples at each edge tapered
params.taperFraction  = 0.1;      

% Low-pass for envelope (how “slowly” amplitude can vary)
params.lpCutoffHz     = 1.0;                     % Hz (0.5–2 Hz is typical for SSVEP envelope)
params.lpOrder        = 3;                       % Butterworth order (3–6 is usually fine)

params.analysisStart  = 0.526;                   % s after flicker onset
params.analysisEnd    = 3.1;                     % 3.026;  % s after flicker onset

fs        = EEG.srate;
preSamp   = round(params.epochPre  * fs);  % negative
postSamp  = round(params.epochPost * fs);  % positive
sampleVec = preSamp:postSamp;
nSamp     = numel(sampleVec);

% time axis relative to event (e.g. flicker onset or sync)
tEpoch = sampleVec / fs;   % e.g. -0.5 … +3.5
nTrials = numel(onset);

% Allocate: ROI-averaged epochs (time x trial)
roiEpochs = nan(nSamp, nTrials);

% ------- extract epochs and average across ROI electrodes -------
for ti = 1:nTrials
    zeroIdx = round(onset(ti));  % event sample
    segIdx  = zeroIdx + sampleVec;

    % guard against running off the data edges
    if segIdx(1) < 1 || segIdx(end) > size(EEG.data,2)
        continue;
    end

    % mean over ROI electrodes, store as time x trial
    roiEpochs(:, ti) = squeeze(mean(EEG.data(elec2plot, segIdx), 1));
end

% average waveform across trials (this is what the paper describes)
% result: 1 x nSamp (or nSamp x 1)
avgWaveform = nanmean(roiEpochs, 2)';  % make it row vector

% ------- complex demodulation of the *averaged waveform* -------
targetFreqs = params.targetFreqs;
nFreqs      = numel(targetFreqs);

demAmpFreq   = nan(nFreqs, nSamp);
demPhaseFreq = nan(nFreqs, nSamp);

for fi = 1:nFreqs
    [demAmp, demPhase] = complex_demod_segment( ...
        avgWaveform, fs, targetFreqs(fi), ...
        params.lpCutoffHz, params.lpOrder, params.taperFraction);

    demAmpFreq(fi, :)   = demAmp;
    demPhaseFreq(fi, :) = demPhase;
end

% ------- pick the analysis window (exclude first 500 ms, etc.) -------

% Here, tEpoch is relative to the event. If your event is at flicker onset,
% then tEpoch already matches the paper’s timing.
% If your event is at "sync" = 26 ms after flicker, you can either:
% (a) adjust params.analysisStart/End as noted above, or
% (b) build a time axis explicitly relative to flicker and use that.


plot(demAmpFreq')
pause()
%%

tFlicker = tEpoch;  % adjust this if event != flicker; see comment in params

mask = tFlicker >= params.analysisStart & tFlicker <= params.analysisEnd;

% mean SSVEP amplitude over analysis interval, per frequency
meanAmp_scalar = mean(demAmpFreq(:, mask), 2);   % nFreqs x 1

% store results
grandDemod(subi).cond(condi).tEpoch           = tEpoch;
grandDemod(subi).cond(condi).freqs           = targetFreqs;
grandDemod(subi).cond(condi).avgWaveform     = avgWaveform;
grandDemod(subi).cond(condi).demAmpFreq      = demAmpFreq;
grandDemod(subi).cond(condi).demPhaseFreq    = demPhaseFreq;
grandDemod(subi).cond(condi).meanAmp_scalar  = meanAmp_scalar;

EOGdat(subi).cond(condi).eogSmooth = EOG_epochs';

end

%%

figure()
hold
plot(mean(EOGdat(subi).cond(1).eogSmooth'/oneDeg,2),'-k') % '1+2'
plot(mean(EOGdat(subi).cond(2).eogSmooth'/oneDeg,2), '--k') % '1+3'
plot(mean(EOGdat(subi).cond(3).eogSmooth'/oneDeg,2), '--r') % '2+4'
plot(mean(EOGdat(subi).cond(4).eogSmooth'/oneDeg,2), '-r') % '3+4'
% 
% legend('1+2','1+3','2+4','3+4')
%% fi 2 and 3 at conditions 
% attended adjacent 1+2 for 3 and 3+4 for 2; 
% attended separate 1+3 for 3 and 2+4 for 2; 
% unattended separate 1+3 for 2 and 2+4 for 3;
% unattended oppposite 1+2 for 3 and 3+4 for 2;

% save([output, 'grandDemod-', date, '.mat'], 'grandDemod', '-v7.3');
% outlist = dir([output, '*.mat']);
% load([output, outlist(1).name])
%%

% ----- collect amplitudes from grandDemod into an array -----
nSub  = numel(grandDemod);
nCond = numel(grandDemod(1).cond);
nFreq = numel(grandDemod(1).cond(1).meanAmp_scalar);

allAmp = nan(nSub, nCond, nFreq);   % subj × cond × freq

for subi = 1:nSub
    for condi = 1:nCond
        allAmp(subi,condi,:) = grandDemod(subi).cond(condi).meanAmp_scalar(:);
    end
end

% ----- mean and SEM across subjects -----
avg_dat = squeeze(mean(allAmp,1));          % cond × freq
avg_dat = avg_dat.';                        % freq × cond (to match your old code)

N   = nSub;
err = squeeze(std(allAmp,[],1)).'/sqrt(N);  % freq × cond  (SEM)

freqs = grandDemod(1).cond(1).freqs; 




%% plot

% Define colors: first 3 blue, last 3 red
% colors = [repmat([0 0 1], 2, 1); repmat([1 0 0], 2, 1)];

colors = [repmat([0 0 0], 4, 1)];

defCondOrder = {'1+2', '1+3', '2+4', '3+4'};
conOrder2 = [[1,2,3,4]; [1,3,2,4]; [4,2,3,1]; [4,3,2,1]];   % default condition order: '1+2', '1+3', '2+4', '3+4', frex order from lowest to higest (e.g. 8.7, 12.2, 15.2, 20.3)
forder = [3,1,4,2];
figure;
for f = 1:size(avg_dat, 1)    % loop over frequencies
    
    f2show = forder(f);
    data = avg_dat(f2show, conOrder2(f,:));
    e    = err(f2show,  conOrder2(f,:));

    b = bar(data, 'FaceColor', 'flat');
    hold on
    for c = 1:length(conOrder2(f,:))
        b.CData(c,:) = colors(c,:);
    end
    
    ylabel('Amplitude (\mu V)'); % 
    % xlabel('Condition');
    xticks(1:6);
    xticklabels(conOrder2(f,:));
    % ylim([0 max(avg_dat(:))*1.1]);
    
    % error bars (using your errorb function)
    % errorb(1:4, data, e, 'top');

    % optional: add frequency in the title
    % freqs(f) assumed from above
    title(sprintf('Position %.0f (%.1f Hz)', [f, freqs(f2show)]));
    xticks(1:4)
    xticklabels(defCondOrder(conOrder2(f,:)))
    % defCondOrder{conOrder2(f,:)}

    set(findall(gcf,'-property','FontSize'),'FontSize',14)
    set(findall(gcf,'-property','fontname'),'fontname', 'Arial')

    pause();   % step through frequencies
    hold off
end

%%

% allAmp(subi, condi, frexi)

defCondOrder = {'1+2', '1+3', '2+4', '3+4'};

condIdx = @(name) find(strcmp(defCondOrder, name));

c12 = condIdx('1+2');
c13 = condIdx('1+3');
c24 = condIdx('2+4');
c34 = condIdx('3+4');

% Target frequencies / positions
pos2_frex = 1;   % e.g. 8.7 Hz, position 2
pos3_frex = 4;   % e.g. 20.3 Hz, position 3

% Max across conditions, separately for each subject and frequency
% Result: nSub x 1 x nFrex
subFreqMax = max(allAmp, [], 2, 'omitnan');

subFreqMax(subFreqMax == 0) = NaN;

% Normalized amplitudes
allAmpNorm = allAmp ./ subFreqMax;

%%

% -----------------------------
% Attended adjacent
% position 2 attended in 1+2
% position 3 attended in 3+4
% -----------------------------
attendedAdjacent = mean([ ...
    allAmpNorm(:, c12, pos2_frex), ...
    allAmpNorm(:, c34, pos3_frex)], ...
    2, 'omitnan');

% -----------------------------
% Attended separated
% position 2 attended in 2+4
% position 3 attended in 1+3
% -----------------------------
attendedSeparated = mean([ ...
    allAmpNorm(:, c24, pos2_frex), ...
    allAmpNorm(:, c13, pos3_frex)], ...
    2, 'omitnan');

% -----------------------------
% Unattended intermediate
% position 2 ignored in 1+3
% position 3 ignored in 2+4
% -----------------------------
unattendedIntermediate = mean([ ...
    allAmpNorm(:, c13, pos2_frex), ...
    allAmpNorm(:, c24, pos3_frex)], ...
    2, 'omitnan');

% -----------------------------
% Unattended opposite
% position 2 ignored in 3+4
% position 3 ignored in 1+2
% -----------------------------
unattendedOpposite = mean([ ...
    allAmpNorm(:, c34, pos2_frex), ...
    allAmpNorm(:, c12, pos3_frex)], ...
    2, 'omitnan');

plotVals = [ ...
    attendedAdjacent, ...
    attendedSeparated, ...
    unattendedIntermediate, ...
    unattendedOpposite];

%%

catLabels = { ...
    'Attended adjacent', ...
    'Attended separated', ...
    'Unattended intermediate', ...
    'Unattended opposite'};

% Put each word on a separate line
catLabels = strrep(catLabels, ' ', sprintf('\n'));

groupMean = mean(plotVals, 1, 'omitnan');
groupSEM  = std(plotVals, 0, 1, 'omitnan') ./ sqrt(sum(~isnan(plotVals), 1));

figure;
bar(groupMean, 'k');
hold on;

% errorbar(1:4, groupMean, groupSEM, ...
%     'k', ...
%     'LineStyle', 'none', ...
%     'LineWidth', 1.5);

ax = gca;

% Keep tick positions, but remove MATLAB's default tick labels
ax.XTick = 1:4;
ax.XTickLabel = [];

ylabel('Normalized amplitude  (\mu V)');
set(findall(gcf,'-property','FontSize'),'FontSize',14)
set(findall(gcf,'-property','fontname'),'fontname', 'Arial')
ylim([0 1.05]);
box off;

% Make extra space below the axis for custom labels
ax.Position(2) = ax.Position(2) + 0.10;
ax.Position(4) = ax.Position(4) - 0.10;

% Add custom multiline x-axis labels
yl = ylim(ax);
yText = yl(1) - 0.02 * range(yl);

for i = 1:numel(catLabels)
    text(i, yText, catLabels{i}, ...
        'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'top', ...
        'FontSize', ax.FontSize, ...
        'Clipping', 'off');
end

%%

% Attended adjacent vs attended separated
[~, p_adj_sep, ~, stats_adj_sep] = ttest(attendedAdjacent, attendedSeparated);

% Attended separated vs unattended intermediate
[~, p_sep_int, ~, stats_sep_int] = ttest(attendedSeparated, unattendedIntermediate);

% Unattended intermediate vs unattended opposite
[~, p_int_opp, ~, stats_int_opp] = ttest(unattendedIntermediate, unattendedOpposite);

fprintf('Attended adjacent vs attended separated: t(%d)=%.3f, p=%.5f\n', ...
    stats_adj_sep.df, stats_adj_sep.tstat, p_adj_sep);

fprintf('Attended separated vs unattended intermediate: t(%d)=%.3f, p=%.5f\n', ...
    stats_sep_int.df, stats_sep_int.tstat, p_sep_int);

fprintf('Unattended intermediate vs unattended opposite: t(%d)=%.3f, p=%.5f\n', ...
    stats_int_opp.df, stats_int_opp.tstat, p_int_opp);

%%

%% ============================================================
%  ELECTRODE DEFINITIONS
% =============================================================

% Candidate electrodes for participant-specific / position-specific
% best-electrode selection.
%
% One electrode will ultimately be selected for each tagged position
% (i.e., for each SSVEP frequency), separately for each participant.
bestElecCandidateLabels = { ...
    'I1','I2','Iz', ...
    'O1','O2','Oz', ...
    'PO3','PO4','PO7','PO8','PO9','PO10','POz', ...
    'P1','P2','P3','P4','P5','P6','P7','P8','P9','P10','Pz'};

% Müller et al. standard-electrode reliability analysis
standardElecLabels = { ...
    'PO3','PO4', ...
    'PO7','PO8', ...
    'O1','O2'};

allChanLabels = {EEG.chanlocs.labels};

% Electrodes used only for descriptive topographies

% If EEG contains scalp EEG channels only:
topoElecIdx = 1:EEG.nbchan;

%% Find candidate channels

bestElecCandidates = [];

for ei = 1:numel(bestElecCandidateLabels)

    tmp = find(strcmpi( ...
        allChanLabels, ...
        bestElecCandidateLabels{ei}), ...
        1);

    if ~isempty(tmp)

        bestElecCandidates(end+1) = tmp;

    else

        warning( ...
            'Candidate electrode %s not found.', ...
            bestElecCandidateLabels{ei});

    end
end


%% Find standard channels

standardElecIdx = [];

for ei = 1:numel(standardElecLabels)

    tmp = find(strcmpi( ...
        allChanLabels, ...
        standardElecLabels{ei}), ...
        1);

    if isempty(tmp)

        error( ...
            'Standard electrode %s not found.', ...
            standardElecLabels{ei});

    end

    standardElecIdx(end+1) = tmp;

end


%% ============================================================
%  ANALYSIS PARAMETERS
% =============================================================

params.targetFreqs = stim_frex;

params.epochPre  = -0.5;
params.epochPost =  3.5;

% Complex-demodulation taper
params.taperFraction = 0.1;

% Low-pass filter for amplitude envelope
params.lpCutoffHz = 1.0;
params.lpOrder    = 3;

% Analysis interval relative to flicker onset
params.analysisStart = 0.526;
params.analysisEnd   = 3.1;

fs = EEG.srate;

preSamp  = round(params.epochPre  * fs);
postSamp = round(params.epochPost * fs);

sampleVec = preSamp:postSamp;
nSamp     = numel(sampleVec);

tEpoch = sampleVec / fs;

analysisMask = ...
    tEpoch >= params.analysisStart & ...
    tEpoch <= params.analysisEnd;

targetFreqs = params.targetFreqs;
nFreqs      = numel(targetFreqs);


%% ============================================================
%  ELECTRODES TO ANALYSE
% =============================================================

% Analyse the union of:
% 1) all candidate best-electrode sites
% 2) six fixed standard electrodes
% analysisElecIdx = unique( ...
%     [bestElecCandidates standardElecIdx], ...
%     'stable');

analysisElecIdx = unique( ...
    [bestElecCandidates standardElecIdx topoElecIdx], ...
    'stable');

nAnalysisElec = numel(analysisElecIdx);


%% ============================================================
%  CONDITION ANALYSIS
% =============================================================

for condi = 1:4

    %% --------------------------------------------------------
    % Find trials belonging to current condition
    % ---------------------------------------------------------

    start_idx = contains({EEG.event.position},config.position{1});
    cond_idx = contains({EEG.event.cond},config.cond{condi});
    training_idx = contains({EEG.event.training}, config.training{2});


    condIndx = find(start_idx & cond_idx & training_idx);

    onset = [EEG.event(condIndx).latency];

    nTrials = numel(onset);


    %% --------------------------------------------------------
    % Extract epochs
    %
    % dimensions:
    % electrode x time x trial
    % ---------------------------------------------------------

    epochs = nan( ...
        nAnalysisElec, ...
        nSamp, ...
        nTrials);

    for ti = 1:nTrials

        zeroIdx = round(onset(ti));

        segIdx = zeroIdx + sampleVec;

        % Protect against running off data edges
        if segIdx(1) < 1 || ...
                segIdx(end) > size(EEG.data,2)

            continue;

        end

        epochs(:,:,ti) = ...
            EEG.data(analysisElecIdx,segIdx);

    end


    %% --------------------------------------------------------
    % Average trials FIRST, separately for each electrode
    %
    % electrode x time
    % ---------------------------------------------------------

    avgWaveforms = ...
        mean(epochs,3,'omitnan');


    %% --------------------------------------------------------
    % Complex demodulation separately at every electrode
    % ---------------------------------------------------------

    % Scalar amplitude:
    % electrode x frequency
    meanAmp_byElec = nan( ...
        nAnalysisElec, ...
        nFreqs);

    % Full amplitude time courses:
    % electrode x frequency x time
    demAmp_byElec = nan( ...
        nAnalysisElec, ...
        nFreqs, ...
        nSamp);

    for ei = 1:nAnalysisElec

        currentWaveform = ...
            avgWaveforms(ei,:);

        for fi = 1:nFreqs

            [demAmp,~] = ...
                complex_demod_segment( ...
                    currentWaveform, ...
                    fs, ...
                    targetFreqs(fi), ...
                    params.lpCutoffHz, ...
                    params.lpOrder, ...
                    params.taperFraction);

            demAmp_byElec(ei,fi,:) = ...
                demAmp;

            meanAmp_byElec(ei,fi) = ...
                mean( ...
                    demAmp(analysisMask), ...
                    'omitnan');

        end
    end


    %% ========================================================
    %  STANDARD ELECTRODE APPROACH
    %
    %  Müller et al.:
    %  PO3/PO4, PO7/PO8, O1/O2
    %
    %  Here the SSVEP amplitude is calculated separately at
    %  each electrode and the resulting amplitudes are averaged.
    % =========================================================

    [~,standardLocalIdx] = ...
        ismember( ...
            standardElecIdx, ...
            analysisElecIdx);

    standardAmpByElec = ...
        meanAmp_byElec(standardLocalIdx,:);

    % Average six electrode amplitudes:
    % frequency x 1
    meanAmp_standard = ...
        mean( ...
            standardAmpByElec, ...
            1, ...
            'omitnan')';


    %% Optional standard-electrode amplitude time course
    %
    % frequency x time

    standardDemAmp = ...
        squeeze( ...
            mean( ...
                demAmp_byElec(standardLocalIdx,:,:), ...
                1, ...
                'omitnan'));


    %% --------------------------------------------------------
    % Store condition-level results
    % ---------------------------------------------------------

    grandDemod(subi).cond(condi).tEpoch = ...
        tEpoch;

    grandDemod(subi).cond(condi).freqs = ...
        targetFreqs;

    grandDemod(subi).cond(condi).analysisElecIdx = ...
        analysisElecIdx;

    grandDemod(subi).cond(condi).meanAmp_byElec = ...
        meanAmp_byElec;

    grandDemod(subi).cond(condi).meanAmp_standard = ...
        meanAmp_standard;

    grandDemod(subi).cond(condi).standardDemAmp = ...
        standardDemAmp;

end


%% ============================================================
%  FREQUENCY / POSITION MAPPING
% =============================================================

% Your stimulus-frequency order:
%
% frequency index 1 -> position 2
% frequency index 2 -> position 4
% frequency index 3 -> position 1
% frequency index 4 -> position 3
%
% therefore:
%
% Position 1 -> frequency index 3
% Position 2 -> frequency index 1
% Position 3 -> frequency index 4
% Position 4 -> frequency index 2

posFreqIdx = [3 1 4 2];


%% ============================================================
%  INDIVIDUAL BEST-ELECTRODE SELECTION
% =============================================================

% Find candidate electrodes within analysisElecIdx

[~,candidateLocalIdx] = ...
    ismember( ...
        bestElecCandidates, ...
        analysisElecIdx);

nCandidates = numel(candidateLocalIdx);


%% ------------------------------------------------------------
% Assemble candidate amplitudes
%
% candidate electrode x condition x frequency
% ------------------------------------------------------------

candidateAmp = nan( ...
    nCandidates, ...
    4, ...
    nFreqs);

for condi = 1:4

    tmp = ...
        grandDemod(subi).cond(condi).meanAmp_byElec;

    % Explicit reshape avoids ambiguity in 3-D assignment
    candidateAmp(:,condi,:) = ...
        reshape( ...
            tmp(candidateLocalIdx,:), ...
            nCandidates, ...
            1, ...
            nFreqs);

end


%% ============================================================
%  ATTENTION STRUCTURE
% =============================================================

% Condition order:
%
% 1 = 1+2
% 2 = 1+3
% 3 = 2+4
% 4 = 3+4
%
% Rows below are positions 1:4.
%
% TRUE = that position is attended in that condition.

attendedCondition = logical([ ...

    1 1 0 0;   % position 1
    1 0 1 0;   % position 2
    0 1 0 1;   % position 3
    0 0 1 1]); % position 4

%% ------------------------------------------------------------
% Standard-electrode attention effects
% ------------------------------------------------------------

% condition x frequency
standardAmp = nan(4,nFreqs);

for condi = 1:4
    standardAmp(condi,:) = ...
        grandDemod(subi).cond(condi).meanAmp_standard(:)';
end

fprintf('\nSubject %d standard electrodes:\n',subi);

for posi = 1:4

    fi = posFreqIdx(posi);

    att = mean( ...
        standardAmp(attendedCondition(posi,:),fi), ...
        'omitnan');

    ign = mean( ...
        standardAmp(~attendedCondition(posi,:),fi), ...
        'omitnan');

    effect = att - ign;
    effectPct = 100 * effect / ign;

    fprintf( ...
        ['Position %d (%.4f Hz): att = %.4f uV, ign = %.4f uV, ' ...
         'effect = %.4f uV (%.1f%%)\n'], ...
        posi, ...
        targetFreqs(fi), ...
        att, ...
        ign, ...
        effect, ...
        effectPct);

end

%% test

fprintf('\nSubject %d overall SSVEP maxima:\n', subi);

for posi = 1:4

    fi = posFreqIdx(posi);

    % Average SSVEP amplitude across ALL conditions
    overallAmp = mean( ...
        squeeze(candidateAmp(:,:,fi)), ...
        2, 'omitnan');

    [maxAmp, maxIdx] = max(overallAmp);

    maxLabel = EEG.chanlocs( ...
        bestElecCandidates(maxIdx)).labels;

    fprintf( ...
        'Position %d (%.4f Hz): %s, amplitude = %.4f uV\n', ...
        posi, ...
        targetFreqs(fi), ...
        maxLabel, ...
        maxAmp);

end

%% ============================================================
%  ATTENTION EFFECT AT EVERY CANDIDATE ELECTRODE
% =============================================================

% candidate electrode x physical position
attentionEffect = nan( ...
    nCandidates, ...
    4);

for posi = 1:4

    % Frequency belonging to this physical stimulus position
    fi = posFreqIdx(posi);

    attConds = ...
        attendedCondition(posi,:);

    ignConds = ...
        ~attConds;


    % Mean amplitude when this position is attended
    attendedAmp = ...
        mean( ...
            candidateAmp(:,attConds,fi), ...
            2, ...
            'omitnan');


    % Mean amplitude when this same position is ignored
    ignoredAmp = ...
        mean( ...
            candidateAmp(:,ignConds,fi), ...
            2, ...
            'omitnan');


    % Attention modulation
    attentionEffect(:,posi) = ...
        attendedAmp - ignoredAmp;

end


%% ============================================================
%  SELECT ONE BEST ELECTRODE FOR EACH POSITION / FREQUENCY
% =============================================================

bestLocalIdx = nan(1,4);
bestEffect   = nan(1,4);

for posi = 1:4

    [bestEffect(posi),bestLocalIdx(posi)] = ...
        max( ...
            attentionEffect(:,posi), ...
            [], ...
            'omitnan');

end


% Convert local candidate indices back to EEG channel indices
bestElecIdx = ...
    bestElecCandidates(bestLocalIdx);


% Labels
bestElecLabel = ...
    {EEG.chanlocs(bestElecIdx).labels};


%% Print participant-specific selection

fprintf('\nSubject %d best electrodes:\n',subi);

for posi = 1:4

    fi = posFreqIdx(posi);
    ei = bestLocalIdx(posi);

    % Mean amplitude when this position was attended vs ignored
    att = mean(squeeze(candidateAmp( ...
        ei, attendedCondition(posi,:), fi)), 'omitnan');

    ign = mean(squeeze(candidateAmp( ...
        ei, ~attendedCondition(posi,:), fi)), 'omitnan');

    % Percentage enhancement relative to ignored amplitude
    effectPct = 100 * (att - ign) / ign;

    fprintf( ...
        ['Position %d (%.4f Hz): %s, att = %.4f uV, ign = %.4f uV, ' ...
         'effect = %.4f uV (%.1f%%)\n'], ...
        posi, ...
        targetFreqs(fi), ...
        bestElecLabel{posi}, ...
        att, ign, ...
        bestEffect(posi), ...
        effectPct);

end

%% ============================================================
%  EXTRACT CONDITION AMPLITUDES FROM SELECTED ELECTRODES
% =============================================================

% IMPORTANT:
%
% Each POSITION/FREQUENCY has its own selected electrode.
%
% That selected electrode is then kept FIXED across all four
% experimental conditions.
%
% meanAmp_best therefore remains:
%
% frequency x 1

for condi = 1:4

    tmp = ...
        grandDemod(subi).cond(condi).meanAmp_byElec;

    meanAmp_best = nan(nFreqs,1);

    for posi = 1:4

        fi = posFreqIdx(posi);

        % Find this position's selected electrode within
        % analysisElecIdx
        bestAnalysisIdx = ...
            find( ...
                analysisElecIdx == bestElecIdx(posi), ...
                1);

        % Extract THIS frequency from THIS position's
        % selected electrode
        meanAmp_best(fi) = ...
            tmp(bestAnalysisIdx,fi);

    end

    grandDemod(subi).cond(condi).meanAmp_best = ...
        meanAmp_best;

end


%% ============================================================
%  STORE BEST-ELECTRODE SELECTION INFORMATION
% =============================================================

grandDemod(subi).bestElec.channelIndex = ...
    bestElecIdx;

grandDemod(subi).bestElec.label = ...
    bestElecLabel;

grandDemod(subi).bestElec.position = ...
    1:4;

grandDemod(subi).bestElec.frequencyIndex = ...
    posFreqIdx;

grandDemod(subi).bestElec.frequencyHz = ...
    targetFreqs(posFreqIdx);

grandDemod(subi).bestElec.candidateIndices = ...
    bestElecCandidates;

grandDemod(subi).bestElec.candidateLabels = ...
    {EEG.chanlocs(bestElecCandidates).labels};

grandDemod(subi).bestElec.effectByPosition = ...
    attentionEffect;

grandDemod(subi).bestElec.selectedEffect = ...
    bestEffect;


% Optional quantity:
% overall attention effect at each candidate electrode,
% averaged across all four positions.
%
% This is useful diagnostically, but is NOT being used
% for electrode selection in this implementation.
grandDemod(subi).bestElec.overallEffect = ...
    mean( ...
        attentionEffect, ...
        2, ...
        'omitnan');


%% ============================================================
%  END OF PER-SUBJECT ANALYSIS
% ============================================================
%
% Everything above should run inside your subject loop.
%
% Everything below should run AFTER all subjects have been
% processed.
% =============================================================





%% ============================================================
%  COLLECT SUBJECTS
% =============================================================

nSub  = numel(grandDemod);
nCond = numel(grandDemod(1).cond);

nFreq = numel( ...
    grandDemod(1).cond(1).freqs);


allAmpStandard = nan( ...
    nSub, ...
    nCond, ...
    nFreq);

allAmpBest = nan( ...
    nSub, ...
    nCond, ...
    nFreq);


for subi = 1:nSub

    for condi = 1:nCond

        allAmpStandard(subi,condi,:) = ...
            grandDemod(subi).cond(condi).meanAmp_standard;

        allAmpBest(subi,condi,:) = ...
            grandDemod(subi).cond(condi).meanAmp_best;

    end

end


%% ============================================================
%  INSPECT BEST ELECTRODES
% =============================================================

% There are now FOUR selected labels per subject,
% one for each physical position.

bestLabels = cell(nSub,4);

for subi = 1:nSub

    bestLabels(subi,:) = ...
        grandDemod(subi).bestElec.label;

end


fprintf('\n=============================================\n');
fprintf('BEST ELECTRODES BY POSITION\n');
fprintf('=============================================\n');

for posi = 1:4

    fprintf('\nPosition %d:\n',posi);

    disp( ...
        tabulate(bestLabels(:,posi)));

end


%% ============================================================
%  CHOOSE ANALYSIS
% =============================================================

% Participant-specific best-electrode analysis:
allAmp = allAmpBest;

% OR use Müller standard posterior electrode pool:
% allAmp = allAmpStandard;


%% ============================================================
%  RAW AMPLITUDE: GROUP MEAN AND SEM
% =============================================================

avg_dat = squeeze( ...
    mean( ...
        allAmp, ...
        1, ...
        'omitnan'));

% frequency x condition
avg_dat = avg_dat';


N = size(allAmp,1);

err = squeeze( ...
    std( ...
        allAmp, ...
        0, ...
        1, ...
        'omitnan'))' ./ sqrt(N);


freqs = ...
    grandDemod(1).cond(1).freqs;


%% ============================================================
%  RAW AMPLITUDE PLOTS
% =============================================================

defCondOrder = ...
    {'1+2','1+3','2+4','3+4'};


% Ordering of conditions for each physical position
conOrder2 = [ ...
    1 2 3 4;
    1 3 2 4;
    4 2 3 1;
    4 3 2 1];


% Physical positions 1:4 correspond to these frequency indices
forder = [3 1 4 2];


figure;

for posi = 1:4

    fi = forder(posi);

    data = ...
        avg_dat( ...
            fi, ...
            conOrder2(posi,:));

    e = ...
        err( ...
            fi, ...
            conOrder2(posi,:));


    bar(data);

    ylabel('Amplitude (\muV)');

    title(sprintf( ...
        'Position %d (%.4f Hz)', ...
        posi, ...
        freqs(fi)));


    xticks(1:4);

    xticklabels( ...
        defCondOrder( ...
            conOrder2(posi,:)));


    set( ...
        findall(gcf,'-property','FontSize'), ...
        'FontSize',14);

    set( ...
        findall(gcf,'-property','FontName'), ...
        'FontName','Arial');

    box off;

    pause;

end


%% ============================================================
%  CONDITION INDICES
% =============================================================

defCondOrder = ...
    {'1+2','1+3','2+4','3+4'};

condIdx = @(name) ...
    find(strcmp(defCondOrder,name));

c12 = condIdx('1+2');
c13 = condIdx('1+3');
c24 = condIdx('2+4');
c34 = condIdx('3+4');


% Position 2 = lowest frequency (~8.57 Hz)
pos2_frex = 1;

% Position 3 = highest frequency (~20 Hz)
pos3_frex = 4;


%% ============================================================
%  NORMALIZE WITHIN SUBJECT AND FREQUENCY
% =============================================================

% Maximum across the four attention conditions,
% separately for each subject and frequency.
%
% dimensions:
% subject x 1 x frequency

subFreqMax = ...
    max( ...
        allAmp, ...
        [], ...
        2, ...
        'omitnan');

subFreqMax(subFreqMax == 0) = NaN;


% Normalized amplitudes
allAmpNorm = ...
    allAmp ./ subFreqMax;


%% ============================================================
%  FOUR CENTRAL CONDITIONS
% =============================================================

% -------------------------------------------------------------
% Attended adjacent
%
% Position 2 attended in 1+2
% Position 3 attended in 3+4
% -------------------------------------------------------------

attendedAdjacent = mean([ ...
    allAmpNorm(:,c12,pos2_frex), ...
    allAmpNorm(:,c34,pos3_frex)], ...
    2, ...
    'omitnan');


% -------------------------------------------------------------
% Attended separated
%
% Position 2 attended in 2+4
% Position 3 attended in 1+3
% -------------------------------------------------------------

attendedSeparated = mean([ ...
    allAmpNorm(:,c24,pos2_frex), ...
    allAmpNorm(:,c13,pos3_frex)], ...
    2, ...
    'omitnan');


% -------------------------------------------------------------
% Ignored intermediate
%
% Position 2 ignored while attending 1+3
% Position 3 ignored while attending 2+4
% -------------------------------------------------------------

unattendedIntermediate = mean([ ...
    allAmpNorm(:,c13,pos2_frex), ...
    allAmpNorm(:,c24,pos3_frex)], ...
    2, ...
    'omitnan');


% -------------------------------------------------------------
% Ignored opposite
%
% Position 2 ignored while attending 3+4
% Position 3 ignored while attending 1+2
% -------------------------------------------------------------

unattendedOpposite = mean([ ...
    allAmpNorm(:,c34,pos2_frex), ...
    allAmpNorm(:,c12,pos3_frex)], ...
    2, ...
    'omitnan');


plotVals = [ ...
    attendedAdjacent, ...
    attendedSeparated, ...
    unattendedIntermediate, ...
    unattendedOpposite];


%% ============================================================
%  PLOT FOUR CENTRAL CONDITIONS
% =============================================================

catLabels = { ...
    'Attended adjacent', ...
    'Attended separated', ...
    'Unattended intermediate', ...
    'Unattended opposite'};

catLabels = ...
    strrep( ...
        catLabels, ...
        ' ', ...
        sprintf('\n'));


groupMean = ...
    mean( ...
        plotVals, ...
        1, ...
        'omitnan');


groupSEM = ...
    std( ...
        plotVals, ...
        0, ...
        1, ...
        'omitnan') ./ ...
    sqrt( ...
        sum( ...
            ~isnan(plotVals), ...
            1));


figure;

bar(groupMean,'k');

hold on;


% Uncomment if you want SEM bars:
%
% errorbar( ...
%     1:4, ...
%     groupMean, ...
%     groupSEM, ...
%     'k', ...
%     'LineStyle','none', ...
%     'LineWidth',1.5);


ax = gca;

ax.XTick = 1:4;
ax.XTickLabel = [];

ylabel('Normalized amplitude');

ylim([0 1.05]);

box off;


set( ...
    findall(gcf,'-property','FontSize'), ...
    'FontSize',14);

set( ...
    findall(gcf,'-property','FontName'), ...
    'FontName','Arial');


% Make room below axis for multiline labels
ax.Position(2) = ...
    ax.Position(2) + 0.10;

ax.Position(4) = ...
    ax.Position(4) - 0.10;


yl = ylim(ax);

yText = ...
    yl(1) - 0.02*range(yl);


for i = 1:numel(catLabels)

    text( ...
        i, ...
        yText, ...
        catLabels{i}, ...
        'HorizontalAlignment','center', ...
        'VerticalAlignment','top', ...
        'FontSize',ax.FontSize, ...
        'Clipping','off');

end


%% ============================================================
%  PLANNED NORMALIZED COMPARISONS
% =============================================================

[~,p_adj_sep,~,stats_adj_sep] = ...
    ttest( ...
        attendedAdjacent, ...
        attendedSeparated);


[~,p_sep_int,~,stats_sep_int] = ...
    ttest( ...
        attendedSeparated, ...
        unattendedIntermediate);


[~,p_int_opp,~,stats_int_opp] = ...
    ttest( ...
        unattendedIntermediate, ...
        unattendedOpposite);


fprintf('\n=============================================\n');
fprintf('NORMALIZED CONDITION COMPARISONS\n');
fprintf('=============================================\n');


fprintf( ...
    'Attended adjacent vs attended separated: t(%d)=%.3f, p=%.5f\n', ...
    stats_adj_sep.df, ...
    stats_adj_sep.tstat, ...
    p_adj_sep);


fprintf( ...
    'Attended separated vs unattended intermediate: t(%d)=%.3f, p=%.5f\n', ...
    stats_sep_int.df, ...
    stats_sep_int.tstat, ...
    p_sep_int);


fprintf( ...
    'Unattended intermediate vs unattended opposite: t(%d)=%.3f, p=%.5f\n', ...
    stats_int_opp.df, ...
    stats_int_opp.tstat, ...
    p_int_opp);


%% ============================================================
%  MÜLLER ET AL. STANDARD-ELECTRODE RELIABILITY TEST
% =============================================================

% IMPORTANT:
% Use RAW amplitudes here, not normalized amplitudes.

% Position 2 / ~8.57 Hz:
%
% attended in 2+4
% ignored/intermediate in 1+3

std_857_att = ...
    allAmpStandard(:,c24,pos2_frex);

std_857_ign = ...
    allAmpStandard(:,c13,pos2_frex);


% Position 3 / ~20 Hz:
%
% attended in 1+3
% ignored/intermediate in 2+4

std_20_att = ...
    allAmpStandard(:,c13,pos3_frex);

std_20_ign = ...
    allAmpStandard(:,c24,pos3_frex);


[~,p857,~,stats857] = ...
    ttest( ...
        std_857_att, ...
        std_857_ign);

[~,p20,~,stats20] = ...
    ttest( ...
        std_20_att, ...
        std_20_ign);


fprintf('\n=============================================\n');
fprintf('STANDARD ELECTRODE ANALYSIS\n');
fprintf('=============================================\n');


fprintf( ...
    '%.4f Hz: attended vs ignored: t(%d)=%.3f, p=%.5f\n', ...
    freqs(pos2_frex), ...
    stats857.df, ...
    stats857.tstat, ...
    p857);


fprintf( ...
    '%.4f Hz: attended vs ignored: t(%d)=%.3f, p=%.5f\n', ...
    freqs(pos3_frex), ...
    stats20.df, ...
    stats20.tstat, ...
    p20);


%% ============================================================
%  MÜLLER ET AL. BEST-ELECTRODE ANALYSIS
% =============================================================

% Again: RAW amplitudes

best_857_att = ...
    allAmpBest(:,c24,pos2_frex);

best_857_ign = ...
    allAmpBest(:,c13,pos2_frex);


best_20_att = ...
    allAmpBest(:,c13,pos3_frex);

best_20_ign = ...
    allAmpBest(:,c24,pos3_frex);


[~,p857best,~,stats857best] = ...
    ttest( ...
        best_857_att, ...
        best_857_ign);

[~,p20best,~,stats20best] = ...
    ttest( ...
        best_20_att, ...
        best_20_ign);


fprintf('\n=============================================\n');
fprintf('BEST ELECTRODE ANALYSIS\n');
fprintf('=============================================\n');


fprintf( ...
    '%.4f Hz: attended vs ignored: t(%d)=%.3f, p=%.5f\n', ...
    freqs(pos2_frex), ...
    stats857best.df, ...
    stats857best.tstat, ...
    p857best);


fprintf( ...
    '%.4f Hz: attended vs ignored: t(%d)=%.3f, p=%.5f\n', ...
    freqs(pos3_frex), ...
    stats20best.df, ...
    stats20best.tstat, ...
    p20best);

%% Topo

nSub = numel(grandDemod);
nElec = numel(grandDemod(1).cond(1).analysisElecIdx);
nFreq = numel(grandDemod(1).cond(1).freqs);

allSubAmp = nan(nSub,4,nElec,nFreq);

for subi = 1:nSub
    for condi = 1:4
        allSubAmp(subi,condi,:,:) = grandDemod(subi).cond(condi).meanAmp_byElec;
    end
end
%

% Average across subjects first
grandAmp = squeeze(mean(allSubAmp,1,'omitnan'));
% dimensions: condition x electrode x frequency

% Müller Figure 3 contrasts
map_pos2_grand = squeeze(grandAmp(c24,:,pos2_frex) - grandAmp(c13,:,pos2_frex));
map_pos3_grand = squeeze(grandAmp(c13,:,pos3_frex) - grandAmp(c24,:,pos3_frex));

% Find scalp/topography channels inside analysisElecIdx
[~,topoLocalIdx] = ismember( ...
    topoElecIdx, ...
    grandDemod(1).cond(1).analysisElecIdx);

% Keep only channels intended for topography
map_pos2_topo = map_pos2_grand(topoLocalIdx);
map_pos3_topo = map_pos3_grand(topoLocalIdx);

figure;
topoplot( ...
    map_pos2_topo, ...
    EEG.chanlocs(topoElecIdx), ...
    'electrodes','on');

title(sprintf( ...
    'Grand average: Attend 2+4 minus 1+3 at %.4f Hz', ...
    grandDemod(1).cond(1).freqs(pos2_frex)));

colorbar;


figure;
topoplot( ...
    map_pos3_topo, ...
    EEG.chanlocs(topoElecIdx), ...
    'electrodes','on');

title(sprintf( ...
    'Grand average: Attend 1+3 minus 2+4 at %.4f Hz', ...
    grandDemod(1).cond(1).freqs(pos3_frex)));

colorbar;