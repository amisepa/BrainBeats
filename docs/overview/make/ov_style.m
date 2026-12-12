function S = ov_style()
% Shared style of the overview panels: journal figure on white
S.bg    = [1 1 1];
S.navy  = [31 58 96]/255;      % EEG and HEP traces
S.text  = [25 25 25]/255;
S.muted = [115 115 120]/255;
S.grid  = [165 165 170]/255;
S.red   = [192 48 40]/255;     % ECG, heartbeats, significance
S.ppg   = [212 120 20]/255;    % PPG
S.lf    = [222 140 60]/255;    % shaded windows (drawn with S.alpha)
S.hf    = [70 130 180]/255;
S.alpha = .16;
S.band  = [218 222 228]/255;   % surrogate range
S.font  = 'Arial';
S.fs    = 10;
S.ss    = 2;                   % output pixels per CSS pixel
% diverging blue - white - red (RdBu)
c = [33 102 172; 103 169 207; 209 229 240; 247 247 247; 253 219 199; 239 138 98; 178 24 43]/255;
S.div = interp1(linspace(0,1,7), c, linspace(0,1,256));
% the 3D head: light-gray zero, so it reads as a head
c(4,:) = [225 228 232]/255;
S.divh = interp1(linspace(0,1,7), c, linspace(0,1,256));
end
