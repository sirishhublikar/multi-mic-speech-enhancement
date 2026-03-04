%% Load data
clc; clear;
load Data.mat
fs = 16000;

%% Data preprocessing (STFT)
frame_len = round(0.02 * fs);
hop = frame_len/2;
win = hann(frame_len, 'periodic');
NFFT = frame_len*4;

[S_tmp, ~, ~] = stft(Data(:,1), fs, ...
    'Window', win, ...
    'OverlapLength', frame_len - hop, ...
    'FFTLength', NFFT);

[F, L] = size(S_tmp);
M = nrmics;

Ymat = zeros(F, L, M);

for m = 1:M
    Ymat(:,:,m) = stft(Data(:,m), fs, ...
        'Window', win, ...
        'OverlapLength', frame_len - hop, ...
        'FFTLength', NFFT);
end

%% Noise variance estimation (first 1 sec assumed noise)
noise = fs * 1;
varw2 = zeros(F, M);

for m = 1:M
    S_noise = stft(Data(1:noise,m), fs, ...
        'Window', win, ...
        'OverlapLength', frame_len - hop, ...
        'FFTLength', NFFT);

    varw2(:,m) = mean(abs(S_noise).^2, 2);
end

%% MLE estimator (all microphones)
S_hat = zeros(F, L);

for f = 1:F
    for l = 1:L
        num = 0;
        den = 0;
        for m = 1:M
            num = num + Ymat(f,l,m) / varw2(f,m);
            den = den + 1 / varw2(f,m);
        end
        S_hat(f,l) = num / den;
    end
end

estimator = istft(S_hat, fs, ...
    'Window', win, ...
    'OverlapLength', frame_len - hop, ...
    'FFTLength', NFFT);

%% Empirical variance vs number of microphones

[S_clean, ~, ~] = stft(Clean, fs, ...
    'Window', win, ...
    'OverlapLength', frame_len - hop, ...
    'FFTLength', NFFT);

W = 1 ./ varw2;

var_emp = zeros(M,1);
S_hat_N_all = zeros(F, L, M);
denom_cum = zeros(F, M);

for N = 1:M
    
    WN = W(:,1:N);
    den = sum(WN, 2);
    denom_cum(:,N) = den;
    
    WN_3D = reshape(WN, F, 1, N);
    num = sum(Ymat(:,:,1:N) .* WN_3D, 3);
    
    S_hat_N = num ./ den;
    S_hat_N_all(:,:,N) = S_hat_N;
    
    diff = S_hat_N - S_clean;
    var_emp(N) = mean(abs(diff(:)).^2);
end

figure;
plot(1:M, var_emp, '-o');
grid on;
xlabel('Number of microphones');
ylabel('Empirical variance');
title('Task 2: Empirical variance');

%% CRLB per frequency and averaged

crlb_avg = zeros(M,1);

for N = 1:M
    crlb_f = 1 ./ sum(1 ./ varw2(:,1:N), 2);
    crlb_avg(N) = mean(crlb_f);
end

figure;
plot(1:M, var_emp, '-o'); hold on;
plot(1:M, crlb_avg, '-s');
legend('Empirical','CRLB');
grid on;
xlabel('Number of microphones');
ylabel('Variance');
title('Task 3: Empirical vs CRLB');

%% Bayesian LMMSE (Speech random)

alpha_dd = 0.98;
var_emp_wiener = zeros(M,1);

for N = 1:M
    
    ZN = S_hat_N_all(:,:,N);
    
    sigmaZ2_N = 1 ./ denom_cum(:,N);
    sigmaZ2_N_mat = repmat(sigmaZ2_N, 1, L);
    
    gammaN = (abs(ZN).^2) ./ sigmaZ2_N_mat;
    GWN = zeros(F,L);
    
    for ell = 1:L
        
        if ell == 1
            xi = max(gammaN(:,ell) - 1, 0);
        else
            xi = alpha_dd .* (GWN(:,ell-1).^2) .* gammaN(:,ell-1) ...
               + (1 - alpha_dd) .* max(gammaN(:,ell) - 1, 0);
        end
        
        GWN(:,ell) = xi ./ (1 + xi);
    end
    
    S_hat_wiener_N = GWN .* ZN;
    
    var_emp_wiener(N) = mean(abs(S_hat_wiener_N - S_clean).^2, 'all');
end

%% Plot ML vs Wiener comparison
figure;
plot(1:M, var_emp, '-o', 'LineWidth', 1.5); hold on;
plot(1:M, var_emp_wiener, '-s', 'LineWidth', 1.5);
grid on;
xlabel('Number of microphones used (N)');
ylabel('Q2 metric');
title('Q4: ML vs Wiener');
legend('ML / GLS','LMMSE / Wiener','Location','northeast');

%% Print summary
fprintf('\nQ4: Q2 metric comparison at N=M (all microphones)\n');
fprintf('ML  : %12.4e\n', var_emp(M));
fprintf('Wiener  : %12.4e\n\n', var_emp_wiener(M));