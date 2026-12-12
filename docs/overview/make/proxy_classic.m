% Fast ranking proxy (not BrainBeats): late heartbeat-locked phase consistency
% of the frontocentral ROI after regressing the ECG out; no ICA.
[~, ~, ~, din] = ov_dirs();
sp = ov_dirs();
eeglab; close
files = dir(fullfile(din,'sub-*_rest.set'));
roiLab = upper({'F1' 'F2' 'F3' 'F4' 'Fz' 'FC1' 'FC2' 'FC3' 'FC4' 'FCz' 'C1' 'C2' 'C3' 'C4' 'Cz'});
freqs = 4:12; Rres = [];
for f = 1:numel(files)
    try
    EEG = pop_loadset('filename',files(f).name,'filepath',din,'verbose','off');
    lab = upper({EEG.chanlocs.labels}); fs = EEG.srate;
    ie = find(~ismember(lab,{'ECG' 'PPG'})); X = double(EEG.data(ie,:));
    [b,a] = butter(2,[0.5 40]/(fs/2)); X = filtfilt(b,a,X')'; X = X - mean(X,1);
    e = filtfilt(b,a,double(EEG.data(strcmp(lab,'ECG'),:)));
    if skewness(e) < 0, e = -e; end
    % ECG regression, lags -20..20 ms
    L = -5:5; Z = zeros(numel(e), numel(L));
    for k = 1:numel(L), Z(:,k) = circshift(e(:), L(k)); end
    Z = [Z ones(numel(e),1)];
    good = all(abs(X) < 150, 1)';
    B = Z(good,:) \ X(:,good)'; X = X - (Z*B)';
    [~, R] = findpeaks(e, 'MinPeakDistance', round(.35*fs), 'MinPeakHeight', prctile(e,99)*.45);
    w = round(-.3*fs):round(.6*fs); tw = w/fs;
    nxt = [diff(R) Inf]; R = R(R > fs & R < numel(e)-fs & nxt > round(.65*fs));
    roi = ismember(lab(ie), roiLab); s = mean(X(roi,:),1);
    ep = s(R' + w);                                   % beats x time
    okb = max(abs(ep),[],2) < 75 & max(abs(X(:,R)),[],1)' < 150;
    R = R(okb); ep = ep(okb,:); N = numel(R);
    hep = mean(ep,1);
    [bl,al] = butter(2, 6/(fs/2)); slow = filtfilt(bl,al,hep); rip = hep - slow;
    late = tw >= .2 & tw <= .55; base = tw >= -.3 & tw <= -.05;
    dl = mean(ep(:,late),2) - mean(ep(:,base),2);
    r = struct('sub', erase(files(f).name,'_rest.set'), 'N', N, 'z', mean(dl)/(std(dl)/sqrt(N)), ...
        'slow_late', mean(slow(late)) - mean(slow(base)), 'ripple', rms(rip), 'hep', hep, 'tw', tw);
    fprintf('%s N=%d z %.1f slow %.2f uV ripple %.2f uV\n', r.sub, N, r.z, r.slow_late, r.ripple);
    Rres = [Rres r]; %#ok<AGROW>
    catch ME
        fprintf('%s FAILED %s\n', files(f).name, ME.message);
    end
end
save(fullfile(sp,'proxy_classic.mat'),'Rres');
disp('PROXY DONE')
