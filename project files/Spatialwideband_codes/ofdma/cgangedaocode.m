clc;
close all;
clear;

rng(2);

%% ================= SYSTEM PARAMETERS =================
fc = 28e9;
W  = 500e6;

M = 1024;
N = 128;

c = 3e8;

lambda_c = c/fc;
d = lambda_c/2;

path_bs_d = 5;
path_ue_d = 4;

an_spread = 0.05;
scl_weak = 0.25;

%% ================= AO PARAMETERS =====================
max_iter = 20;
num_iterations_mm = 30;

%% ================= POWER =============================
Pt_dBm = 30;

P_tot = 10^((Pt_dBm-30)/10);

sigma2_dBm = -100;

sigma2 = 10^((sigma2_dBm-30)/10);

%% ================= OFDM ==============================
n_sc = 0:N-1;

f_vec = ...
    (n_sc*(W/N)) ...
    - (W/2) ...
    - (W/(2*N));

%% ================= GEOMETRY ==========================
C0_dB = -60;

C0 = 10^(C0_dB/10);

d_BS_IRS = 100;

chi_1 = 2;
chi_2 = 2.2;

%% ================= MULTIPATH =========================
L1 = 3;
L2 = 3;

tau_max = 200e-9;

%% ================= ARRAY RESPONSE ====================
a_ula = @(phi) exp(-1j*pi*(0:M-1)'*phi);

%% ================= USERS =============================
K_list = [150 200 300 500];

K_max = max(K_list);

%% ================= TIME SLOTS ========================
T = 5;

%% ================= RESULT STORAGE ====================
rate_opt = zeros(size(K_list));

rate_codebook = zeros(size(K_list));

%% ====================================================
%% ===== GENERATE USERS ONLY ONCE =====================
%% ====================================================

theta_user_all = ...
    (50 + 40*rand(K_max,L2))*pi/180;

phi_user_all = sin(theta_user_all);

d_IRS_UE_all = ...
    [10 + 20*rand(floor(K_max/2),1);
     60 + 40*rand(K_max-floor(K_max/2),1)];

%% ====================================================
%% ===== BS → IRS PARAMETERS (FIXED) ==================
%% ====================================================

AoA_BS_IRS = ...
    (0 + 40*rand(L1,1))*pi/180;

phi_TR_paths = ...
    sin(AoA_BS_IRS);

base_d1 = d_BS_IRS;

d1_paths = ...
    [base_d1;
     base_d1 + path_bs_d*rand(L1-1,1)];

rho1_paths = ...
    C0*(d1_paths.^-chi_1);

rho1_paths(2:end) = ...
    scl_weak*rho1_paths(2:end);

tau_TR = ...
    [0;
     sort(tau_max*rand(L1-1,1))];

%% ====================================================
%% ===== IRS → USER PARAMETERS (FIXED FOR ALL K) ======
%% ====================================================

rho2_paths_all  = cell(K_max,1);

tau_RR_all      = cell(K_max,1);

phi_RR_mean_all = cell(K_max,1);

for k_user = 1:K_max

    base_d2 = d_IRS_UE_all(k_user);

    d2_paths = ...
        [base_d2;
         base_d2 + path_ue_d*rand(L2-1,1)];

    rho2_paths = ...
        C0*(d2_paths.^-chi_2);

    rho2_paths(2:end) = ...
        scl_weak*rho2_paths(2:end);

    rho2_paths_all{k_user} = rho2_paths;

    tau_RR_all{k_user} = ...
        [0;
         sort(tau_max*rand(L2-1,1))];

    phi_RR_mean_all{k_user} = ...
        phi_user_all(k_user,:).';

end

%% ====================================================
%% ================= MAIN LOOP =========================
%% ====================================================

for idxK = 1:length(K_list)

    K = K_list(idxK);

    fprintf('\n====================================\n');
    fprintf('Running K = %d\n',K);
    fprintf('====================================\n');

    %% ===== FIXED EQUAL POWER =====

    P_eq = P_tot/(N);

    gamma_const = P_eq/sigma2;

    %% =================================================
    %% ===== TAKE SUBSET USERS =========================
    %% =================================================

    theta_user = theta_user_all(1:K,:);

    phi_user = phi_user_all(1:K,:);

    d_IRS_UE_k = d_IRS_UE_all(1:K);

    rho2_paths_k  = rho2_paths_all(1:K);

    tau_RR_k      = tau_RR_all(1:K);

    phi_RR_mean_k = phi_RR_mean_all(1:K);

    %% =================================================
    %% ===== AVERAGE RATE STORAGE ======================
    %% =================================================

    R_opt_avg = 0;

    R_codebook_avg = 0;

    %% ===== CODEBOOK STORAGE =====

    Theta_codebook = zeros(M,T);

    %% ===== CHANNEL STORAGE =====

    H_store = cell(T,1);

    %% =================================================
    %% ================= TIME SLOTS =====================
    %% =================================================

    for t = 1:T

        fprintf('\nTime Slot = %d\n',t);

        %% =============================================
        %% ===== BS → IRS CHANNEL ======================
        %% =============================================

        alpha_small = ...
            (randn(L1,1)+1j*randn(L1,1))/sqrt(2);

        alpha_total = ...
            alpha_small .* sqrt(rho1_paths);

        phi_TR = ...
            phi_TR_paths + an_spread*randn(L1,1);

        %% =============================================
        %% ===== IRS → USER CHANNEL ====================
        %% =============================================

        beta_total_k = cell(K,1);

        phi_RR_k = cell(K,1);

        for k_user = 1:K

            beta_small = ...
                (randn(L2,1)+1j*randn(L2,1))/sqrt(2);

            beta_total_k{k_user} = ...
                beta_small .* sqrt(rho2_paths_k{k_user});

            phi_RR_k{k_user} = ...
                phi_RR_mean_k{k_user} ...
                + an_spread*randn(L2,1);

        end

        %% =============================================
        %% ===== CASCADED CHANNEL ======================
        %% =============================================

        h = zeros(M,N,K);

        for k_user = 1:K

            for l1 = 1:L1

                for l2 = 1:L2

                    c_gain = ...
                        alpha_total(l1) ...
                        * beta_total_k{k_user}(l2);

                    phi_C = ...
                        phi_TR(l1) ...
                        - phi_RR_k{k_user}(l2);

                    tau_C = ...
                        tau_TR(l1) ...
                        + tau_RR_k{k_user}(l2);

                    for n = 1:N

                        fk = f_vec(n);

                        phi_squint = ...
                            (1 + fk/fc)*phi_C;

                        h(:,n,k_user) = ...
                            h(:,n,k_user) ...
                            + c_gain ...
                            * a_ula(phi_squint) ...
                            * exp(-1j*2*pi*fk*tau_C);

                    end
                end
            end
        end

        %% ===== STORE CHANNEL =====

        H_store{t} = h;

        %% =================================================
        %% ================= AO OPTIMIZATION ===============
        %% =================================================

        Theta = ...
            exp(1j*2*pi*rand(M,1));

        epsilon = 1e-4;

        R_prev = 0;

        for iter = 1:max_iter

            %% =========================================
            %% STEP-1 : SUBCARRIER ASSIGNMENT
            %% =========================================

            eff = zeros(K,N);

            for k = 1:K

                eff(k,:) = ...
                    abs(Theta'*h(:,:,k)).^2;

            end

            %% ===== OPPORTUNISTIC SCHEDULING =====

            [~,user_idx] = ...
                max(eff,[],1);

            %% =========================================
            %% STEP-2 : IRS PHASE OPTIMIZATION
            %% =========================================

            gamma = gamma_const*ones(N,1);

            e = Theta;

            for mm = 1:num_iterations_mm

                q = zeros(M,1);

                for n = 1:N

                    k_sel = user_idx(n);

                    gn = h(:,n,k_sel);

                    gn_t = ...
                        gamma(n) ...
                        * gn ...
                        * (gn'*e);

                    denom = ...
                        1 ...
                        - gamma(n)*abs(e'*gn)^2 ...
                        + 2*real(e'*gn_t);

                    denom = max(denom,1e-10);

                    d_temp = gn_t/denom;

                    beta_temp = ...
                        sum(abs(gn_t).^2)/(denom^2);

                    q = ...
                        q ...
                        + (2*d_temp + 2*beta_temp*e);

                end

                %% ===== IRS UPDATE =====

                e = exp(1j*angle(q));

            end

            %% ===== UPDATE IRS =====

            Theta = e;

            %% =========================================
            %% RATE COMPUTATION
            %% =========================================

            snr_temp = zeros(1,N);

            for n = 1:N

                k_sel = user_idx(n);

                g = ...
                    abs(Theta'*h(:,n,k_sel))^2;

                snr_temp(n) = ...
                    gamma_const*g;

            end

            %% ===== CURRENT RATE =====

            R_curr = ...
                sum(log2(1+snr_temp));

            fprintf('AO Iter = %d | Rate = %.4f\n',...
                iter,...
                R_curr);

            %% ===== CONVERGENCE =====

            if abs(R_curr - R_prev) < epsilon

                fprintf('AO converged at iteration %d\n',iter);

                break;

            end

            R_prev = R_curr;

        end

        %% ===== STORE OPTIMAL THETA =====

        Theta_codebook(:,t) = Theta;

        %% ===== STORE OPTIMIZED RATE =====

        R_opt_avg = ...
            R_opt_avg + R_curr;

    end

    %% =================================================
    %% ============ RANDOM CODEBOOK BASELINE ===========
    %% =================================================

    for t = 1:T

        h = H_store{t};

        %% ===== RANDOMLY PICK CODEBOOK ENTRY =====
        % idx_rand=t;
        idx_rand = randi(T);

        Theta_rand = ...
            Theta_codebook(:,idx_rand);

        %% =========================================
        %% OPPORTUNISTIC SCHEDULING
        %% =========================================

        eff_rand = zeros(K,N);

        for k = 1:K

            eff_rand(k,:) = ...
                abs(Theta_rand'*h(:,:,k)).^2;

        end

        %% ===== USER ASSIGNMENT =====

        [~,user_idx_rand] = ...
            max(eff_rand,[],1);

        %% =========================================
        %% RATE COMPUTATION
        %% =========================================

        snr_rand = zeros(1,N);

        for n = 1:N

            k_sel = user_idx_rand(n);

            g = ...
                abs(Theta_rand'*h(:,n,k_sel))^2;

            snr_rand(n) = ...
                gamma_const*g;

        end

        R_codebook_avg = ...
            R_codebook_avg ...
            + sum(log2(1+snr_rand));

    end

    %% =================================================
    %% ================= AVERAGING ======================
    %% =================================================

    rate_opt(idxK) = ...
        R_opt_avg/(T);

    rate_codebook(idxK) = ...
        R_codebook_avg/(T);

    fprintf('\nK = %d completed\n',K);

end

%% ====================================================
%% ================= FINAL PLOT ========================
%% ====================================================

figure;

plot(K_list,...
     rate_opt,...
     '-o',...
     'LineWidth',2);

hold on;

plot(K_list,...
     rate_codebook,...
     '--o',...
     'LineWidth',2);

xlabel('Number of Users (K)');

ylabel('Average Sum Rate (bps/Hz)');

legend('Optimized IRS + Opportunistic Scheduling',...
       'Random Codebook IRS + Opportunistic Scheduling');

title('Optimized IRS vs Random Codebook IRS');

grid on;