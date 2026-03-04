%% Load data
clc; clear;
[audio, fs] = audioread('audio_array_dicit.wav');
[Nsamples, M] = size(audio);

% Constants
c = 343;                % speed of sound (m/s)
fs = 48000;             % LOCATA sampling rate
Nfft = 1024;
hop = Nfft/2;
win = hann(Nfft,'periodic');

%% Array and source geometry

% Load array file
T_array = readtable('position_array_dicit.txt');

% Load source file
T_src = readtable('position_source_loudspeaker1.txt');

r_source = [T_src.x(1);
            T_src.y(1);
            T_src.z(1)];

% Extract true mic positions (global coordinates)
M = 15;
r_m = zeros(3,M);

for m = 1:M
    r_m(1,m) = T_array.(['mic' num2str(m) '_x'])(1);
    r_m(2,m) = T_array.(['mic' num2str(m) '_y'])(1);
    r_m(3,m) = T_array.(['mic' num2str(m) '_z'])(1);
end

c = 343;

%% Computing propagation delays

% Use array center
r_array = mean(r_m,2);

% Direction vector
u = r_source - r_array;
u = u / norm(u);

r_ref = r_m(:,1);

tau = zeros(M,1);

for m = 1:M
    tau(m) = - dot(u, (r_m(:,m) - r_ref)) / c;
end

%% STFT 
L = floor((Nsamples - Nfft)/hop) + 1; 
Y = zeros(Nfft/2+1,L,M);
for m = 1:M 
    for l = 1:L 
        idx = (l-1)*hop + (1:Nfft); 
        frame = audio(idx,m).*win; 
        tmp = fft(frame,Nfft);
        Y(:,l,m) = tmp(1:Nfft/2+1); 
    end 
end

%% Steering vector construction
f = (0:Nfft/2)*(fs/Nfft);
A = zeros(M,Nfft/2+1);

for k = 1:Nfft/2+1
    A(:,k) = exp(-1j*2*pi*f(k)*tau);
end

%% Noise covariance estimation using VAD
vad = readmatrix('VAD_dicit_loudspeaker1.txt');
frame_vad = zeros(L,1);

for l = 1:L
    idx = (l-1)*hop + (1:Nfft);
    frame_vad(l) = mean(vad(idx)) > 0.5;
end
% Estimate noise covariance
Rw = zeros(M,M,Nfft/2+1);

noise_idx = find(frame_vad == 0);

for k = 1:Nfft/2+1
    Y_noise = squeeze(Y(k,noise_idx,:));   % frames × M
    Rw(:,:,k) = (Y_noise' * Y_noise) / size(Y_noise,1);
end

%% Compute MVDR weights
W = zeros(M,Nfft/2+1);

for k = 1:Nfft/2+1
    Rinv = inv(Rw(:,:,k) + 1e-6*eye(M));
    a = A(:,k);
    W(:,k) = (Rinv*a)/(a'*Rinv*a);
end

% Compute Delay-and-Sum weights
% W = zeros(M,Nfft/2+1);
% 
% for k = 1:Nfft/2+1
%     a = A(:,k);
%     W(:,k) = a / M;   % simple averaging
% end

%% Apply beamformer
S_hat = zeros(Nfft/2+1,L);

for k = 1:Nfft/2+1
    for l = 1:L
        y_vec = squeeze(Y(k,l,:));
        S_hat(k,l) = W(:,k)' * y_vec;
    end
end

%% ISTFT
s_out = zeros((L-1)*hop + Nfft,1);
win_sum = zeros((L-1)*hop + Nfft,1);

for l = 1:L
    
    % Rebuild full spectrum
    spec_pos = S_hat(:,l);                  % 513 × 1
    spec_full = [spec_pos; conj(spec_pos(end-1:-1:2))];
    
    frame = real(ifft(spec_full));
    
    idx = (l-1)*hop + (1:Nfft);
    
    s_out(idx) = s_out(idx) + frame .* win;
    win_sum(idx) = win_sum(idx) + win;
end

% Proper overlap normalization
s_out = s_out ./ (win_sum + 1e-8);

%% SNR Evaluate
% Frame-based Power Estimation
mic1 = audio(:,1);

mic1_frame_power = zeros(L,1);
out_frame_power  = zeros(L,1);

for l = 1:L
    idx = (l-1)*hop + (1:Nfft);
    
    mic1_frame = mic1(idx);
    out_frame  = s_out(idx);
    
    mic1_frame_power(l) = mean(mic1_frame.^2);
    out_frame_power(l)  = mean(out_frame.^2);
end

speech_idx = find(frame_vad == 1);
noise_idx  = find(frame_vad == 0);

% Input SNR (Mic 1)

P_speech_in = mean(mic1_frame_power(speech_idx));
P_noise_in  = mean(mic1_frame_power(noise_idx));

SNR_in = 10*log10(P_speech_in / P_noise_in);

% Output SNR (Beamformed)

P_speech_out = mean(out_frame_power(speech_idx));
P_noise_out  = mean(out_frame_power(noise_idx));

SNR_out = 10*log10(P_speech_out / P_noise_out);

% Improvement

SNR_improvement = SNR_out - SNR_in;

fprintf('Input SNR  = %.2f dB\n', SNR_in);
fprintf('Output SNR = %.2f dB\n', SNR_out);
fprintf('Improvement = %.2f dB\n', SNR_improvement);

fprintf('Input Noise Power  = %.6f\n', P_noise_in);
fprintf('Output Noise Power = %.6f\n', P_noise_out);

speech_gain = 10*log10(P_speech_out / P_speech_in);
fprintf('Speech Power Change = %.2f dB\n', speech_gain);

noise_reduction = 10*log10(P_noise_in / P_noise_out);
fprintf('Noise Reduction = %.2f dB\n', noise_reduction);