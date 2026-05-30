clc;
clear;
close all;

%% define the parameters
MH = 4;
MV = 2;        % BS UPA: 4x2 = 8 antennas
NH = 8;
NV = 8;         

M = MH * MV;           % Total BS antennas
N = NH * NV;           % Total IRS elements
K = 32;                % Number of OFDM subcarriers

SNR_dB = 15;
SNR = 10^(SNR_dB/10);

L = 8;  % channel length (delay taps)

fc = 4e9;
c = 3e8;
lam = c / fc;

pilotNums = 5:10:45;
numIter = 1000;    

%% --------- Spatial Correlation Matrices (TRUE covariance) ---------
dH_BS  = 0.25 * lam;
dV_BS  = 0.25 * lam;
dH_IRS = 0.125 * lam;
dV_IRS = 0.125 * lam;

R_bs = spatial_corr_UPA_iso(MH, MV, dH_BS, dV_BS, lam); % MxM
Rg   = spatial_corr_UPA_iso(NH, NV, dH_IRS, dV_IRS, lam); % NxN
Rh   = spatial_corr_UPA_iso(NH, NV, dH_IRS, dV_IRS, lam); % NxN

% Cascaded spatial covariance (Kronecker)
Rs = kron(R_bs, (Rg .* Rh));   % (MN x MN)

%% --------- Effective Rank of Rs using energy threshold ---------
[Us, Ds] = eig((Rs+Rs')/2);
eig_s = real(diag(Ds));
eig_s(eig_s<0) = 0;
[eig_s_sorted, idxs] = sort(eig_s,'descend');
Us = Us(:,idxs);

lambda_norm = eig_s_sorted / sum(eig_s_sorted);
energy_cumsum = cumsum(lambda_norm);
rs = find(energy_cumsum >= 0.9999, 1);

fprintf('Effective rank of Rs (99.99%% energy): %d\n', rs);

%% --------- Frequency Correlation (TRUE covariance) ---------
rho = 0.7;
tau = 0:L-1;

PDP = exp(-tau);
PDP = PDP / sum(PDP);

Gamma = zeros(L, L);
for i = 1:L
    for j = 1:L
        Gamma(i,j) = rho^abs(i - j) * sqrt(PDP(i) * PDP(j));
    end
end

F = dftmtx(K)/sqrt(K);
F_L = F(:, 1:L);
Rf = F_L * Gamma * F_L';                 % KxK (Hermitian)

% Effective rank of Rf (energy-based, NOT rank())
[Uf, Df] = eig((Rf+Rf')/2);
eig_f = real(diag(Df));
eig_f(eig_f<0) = 0;
[eig_f_sorted, idxf] = sort(eig_f,'descend');
Uf = Uf(:,idxf);

lambda_norm_f = eig_f_sorted / sum(eig_f_sorted);
energy_cumsum_f = cumsum(lambda_norm_f);
rf = find(energy_cumsum_f >= 0.9999, 1);

fprintf('Effective rank of Rf (99.99%% energy): %d\n', rf);

%% --------- Full Space-Frequency covariance ---------
R = kron(Rs, Rf);             % (MNK x MNK)
r = rs * rf;
fprintf('Effective rank of full covariance R: %d\n', r);

%% --------- Reduced Least Squares estimator basis (RS-LS) ---------
% We want the dominant r eigenvectors of kron(Rs,Rf)
% Eigenvectors are kron(Us(:,i),Uf(:,j)) with eigenvalue eig_s(i)*eig_f(j)

% Create all eigenvalue products:
lambda_prod = kron(eig_s_sorted, eig_f_sorted);   % length MNK

[~, idx_all] = sort(lambda_prod,'descend');

U_full = kron(Us, Uf);           % (MNK x MNK)
U_u = U_full(:, idx_all(1:r));   % (MNK x r)

disp('Size of U_u:');
disp(size(U_u));

%% Arrays to store NMSE
nmse_RS = zeros(size(pilotNums));
nmse_LS = zeros(size(pilotNums));
nmse_LMMSE = zeros(size(pilotNums));

min_Tp_ls = N;
min_Tp_rs = ceil(r / (M * K));

fprintf('Minimum number of pilots for LS: %d\n', min_Tp_ls);
fprintf('Minimum number of pilots for RS-LS/LMMSE: %d\n', min_Tp_rs);

%% ===== Monte Carlo Simulation =====
for p = 1:length(pilotNums)
    Tp = pilotNums(p);

    err_rs = 0;
    err_ls = 0;
    err_lmmse = 0;

    % progress display
    fprintf('\nPilots = %d\n', Tp);

    for iter = 1:numIter

        % per-pilot power
        s = SNR / Tp;
        psi = sqrt(s) * ones(Tp, 1);
        psi_diag = diag(psi);

        % random RIS phase training
        phi = exp(1j * 2*pi*rand(Tp, N));     % Tp x N
        phi_t = psi_diag * phi;

        % sensing matrix Phi
        Phi_rS  = kron(eye(M), phi_t);        % (M*Tp x M*N)
        Phi_til = kron(eye(K), Phi_rS);       % (M*Tp*K x M*N*K)

        % ---- TRUE correlated channel ----
        z = (randn(M*N*K, 1) + 1j*randn(M*N*K, 1))/sqrt(2);
        x = sqrtm(R) * z;      % MNK x 1

        % noise
        noise = (randn(M*Tp*K, 1) + 1j*randn(M*Tp*K, 1))/sqrt(2);

        % received signal
        y = Phi_til * x + noise;

        %% ===== LS =====
        if Tp >= N
            x_hat_ls = pinv(Phi_til) * y;
            err_ls = err_ls + norm(x_hat_ls - x)^2 / norm(x)^2;
        end

        %% ===== RS-LS =====
        if Tp >= min_Tp_rs
            B = Phi_til * U_u;              % (M*Tp*K x r)
            w_hat = pinv(B) * y;
            x_hat_rs = U_u * w_hat;
            err_rs = err_rs + norm(x_hat_rs - x)^2 / norm(x)^2;
        end

        %% ===== Full LMMSE (TRUE covariance) =====
        if Tp >= min_Tp_rs
            Ry = Phi_til*R*Phi_til' + eye(size(Phi_til,1));
            x_hat_lmmse = R*Phi_til'*(Ry \ y);
            err_lmmse = err_lmmse + norm(x_hat_lmmse - x)^2 / norm(x)^2;
        end

        % print progress every 10 iters
        if mod(iter,10)==0
            fprintf('  iter %d / %d\n', iter, numIter);
        end
    end

    % average
    if Tp >= N
        nmse_LS(p) = err_ls/numIter;
    else
        nmse_LS(p) = NaN;
    end

    if Tp >= min_Tp_rs
        nmse_RS(p) = err_rs/numIter;
         nmse_LMMSE(p) = err_lmmse/numIter;
    else
        nmse_RS(p) = NaN;
         nmse_LMMSE(p) = NaN;
    end
end

%% Plot results
figure; hold on; grid on;
plot(pilotNums, 10*log10(nmse_LS), '-o', 'LineWidth', 2);
plot(pilotNums, 10*log10(nmse_RS), '-s', 'LineWidth', 2);
plot(pilotNums, 10*log10(nmse_LMMSE), '-d', 'LineWidth', 2);
xlabel('Number of Pilots (\tau_p)');
ylabel('Normalized MSE (dB)');
title('NMSE vs Pilots');
legend('LS', 'Corr-LS','LMMSE', 'Location', 'best');

%% --------- Spatial Correlation Function (Isotropic scattering) ---------
function R = spatial_corr_UPA_iso(NH, NV, dH, dV, lam)
    N = NH * NV;
    R = zeros(N,N);

    posY = zeros(N,1);
    posZ = zeros(N,1);

    idx = 1;
    for vh = 0:NH-1
        for vv = 0:NV-1
            posY(idx) = vh*dH;
            posZ(idx) = vv*dV;
            idx = idx + 1;
        end
    end

    for m = 1:N
        for n = 1:N
            dy = posY(m) - posY(n);
            dz = posZ(m) - posZ(n);

            dist = sqrt(dy^2 + dz^2);
            di = dist/lam;

            if di == 0
                R(m,n) = 1;
            else
                R(m,n) = sinc(2 * di);
            end
        end
    end
end
