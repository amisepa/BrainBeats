% COMOD_STATS - Brain-heart comodulation coherence from segment
% transforms (COMOD_SEGMENTS): coherence and partial coherence between
% each EEG envelope and the heart period, and the phase-slope index.
%
% Usage:
%   st = comod_stats(seg, bands, pairing, use)
%
% INPUTS:
%   seg     - from COMOD_SEGMENTS (Fy row 1 = heart period, rows 2.. =
%             conditioning series, e.g. respiration)
%   bands   - nBands x 2 modulation bands (Hz), e.g. [0.04 0.15; 0.15 0.4]
%   pairing - optional: index of the Fy segment paired with each Fe
%             segment (a shuffle for the null); default 1:K
%   use     - optional logical: segments used (default all with finite data)
%
% OUTPUT st:
%   coh, pcoh  - nE x nF coherence and partial coherence (given rows 2.. of
%                Fy) per frequency
%   cohb, pcohb - nE x nBands, mean of coh and pcoh over each band
%   psi        - nE x nBands phase-slope index of the partial coherency
%                (Nolte et al., 2008): > 0 when the EEG envelope leads the
%                heart period, < 0 when it lags
%   Cp, Ct     - nE x nF partial and total coherency (complex)
%   K          - segments used
%
% Partial coherence: the cross-spectra conditioned on the other series,
% S_ab|r = S_ab - S_ar S_rr^-1 S_rb (Bendat & Piersol), per frequency.
%
% Copyright (C) - Cedric Cannard, BrainBeats 2026

function st = comod_stats(seg, bands, pairing, use)

K0 = size(seg.Fe, 3);
if nargin < 3 || isempty(pairing), pairing = 1:K0; end
if nargin < 4 || isempty(use)
    use = squeeze(all(all(isfinite(seg.Fe), 1), 2))' & squeeze(all(all(isfinite(seg.Fy(:,:,pairing)), 1), 2))';
end
Fe = double(seg.Fe(:,:,use)); Fy = seg.Fy(:,:,pairing(use));
K = size(Fe, 3);
st.K = K;
nE = size(Fe,1); nF = size(Fe,2); nr = size(Fy,1) - 1;
See = mean(abs(Fe).^2, 3);                       % nE x nF
Pe = permute(Fe, [1 3 2]); Py = permute(Fy, [1 3 2]);         % series x K x nF
Sey = pagemtimes(Pe, 'none', Py, 'ctranspose')/K;             % nE x (1+nr) x nF: one product per frequency
Syy = pagemtimes(Py, 'none', Py, 'ctranspose')/K;             % (1+nr) x (1+nr) x nF
Seh = reshape(Sey(:,1,:), nE, nF);
Shh = reshape(real(Syy(1,1,:)), 1, nF);
Ser = permute(Sey(:,2:end,:), [1 3 2]);                       % nE x nF x nr
Srh = reshape(Syy(2:end,1,:), nr, nF);
Srr = Syy(2:end,2:end,:);
[st.coh, st.pcoh, Cp] = coh_from_spectra(See, Seh, Shh, Ser, Srh, Srr);
st.Cp = Cp; st.Ct = Seh ./ sqrt(See .* Shh);
st.f = seg.f;
nb = size(bands,1);
st.cohb = nan(nE, nb); st.pcohb = nan(nE, nb); st.psi = nan(nE, nb);
for b = 1:nb
    in = seg.f >= bands(b,1) & seg.f < bands(b,2);
    % averaged after the coherence of each frequency: spectra summed over the
    % band first cancel when the link has a delay (phase rotates over the
    % band: an HF link read 0.49 at 0 s, 0.004 at 4 s) and remove
    % respiration with one gain and phase for the whole band
    st.cohb(:,b) = mean(st.coh(:,in), 2); st.pcohb(:,b) = mean(st.pcoh(:,in), 2);
    ii = find(in);
    st.psi(:,b) = imag(sum(conj(Cp(:,ii(1:end-1))) .* Cp(:,ii(2:end)), 2));
end


function [coh, pcoh, Cp] = coh_from_spectra(See, Seh, Shh, Ser, Srh, Srr)
% Total and partial coherence; partial coherency Cp
coh = abs(Seh).^2 ./ (See .* Shh);
nr = size(Srh, 1);
if nr == 0
    pcoh = coh; Cp = Seh ./ sqrt(See .* Shh); return
end
[nE, nF] = size(See);
M = (Srr + pagectranspose(Srr))/2;               % nr x nr x nF
Er = permute(Ser, [1 3 2]);                      % nE x nr x nF
Hr = reshape(Srh, nr, 1, nF);
a = pagemldivide(M, Hr);                         % one solve per frequency, batched
Sehr = Seh - reshape(pagemtimes(Er, a), nE, nF);
Seer = See - reshape(real(sum(pagemrdivide(Er, M) .* conj(Er), 2)), nE, nF);
Shhr = Shh - reshape(real(sum(conj(Hr) .* a, 1)), 1, nF);
bad = Seer <= 0 | Shhr <= 0;                     % too few segments for the conditioning set
pcoh = abs(Sehr).^2 ./ (Seer .* Shhr); pcoh(bad) = NaN;
Cp = Sehr ./ sqrt(Seer .* Shhr); Cp(bad) = NaN;
