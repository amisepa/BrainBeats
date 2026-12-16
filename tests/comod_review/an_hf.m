d = dir('hf_*.mat'); car = [10 28 40 55 70 90]; nc = 6;
A = []; P = []; Re = []; T = []; Cn = [];
for i = 1:numel(d)
    R = load(d(i).name); nCh = R.nCh; in = R.f >= 0.04 & R.f < 0.15;
    A(i,:) = mean(reshape(R.v(1).cohb(:,1), nCh, nc), 1);
    P(i,:) = mean(reshape(R.v(1).psi(:,1), nCh, nc), 1);
    Re(i,:) = mean(reshape(mean(real(double(R.v(1).C(:,in))),2), nCh, nc), 1);
end
fprintf('carriers %s\ncohb LF %s\nPSI LF %s\nRe coherency LF %s\n', mat2str(car), mat2str(mean(A,1),3), mat2str(mean(P,1),3), mat2str(mean(Re,1),3));
disp(A)
