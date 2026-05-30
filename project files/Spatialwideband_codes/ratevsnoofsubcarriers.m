clc;
close all;
clear all;
rng(2);

%% ================= SYSTEM PARAMETERS =================
fc = 28e9;
B  = 500e6;
M  = 1024; % Number of IRS elements
lambda_c = 3e8/fc;
d = 0.5*lambda_c;
max_iter = 10; % AO iterations
num_iterations_mm = 30;
epsilon = 1e-4; % threshold
sigma2_dBm = -104.7;
sigma2 = 10^((sigma2_dBm - 30)/10);
P_tot_dBW = 10;
P_tot = 10^(P_tot_dBW/10);

%% ================= GEOMETRY & PATHLOSS (As per Paper) =================
C0=(lambda_c/(4*pi))^2; % Reference path loss at 1m
d_BS_IRS = 50;
d_IRS_UE = 20;
chi_1 = 2; % Pathloss exponent BS-IRS
chi_2 = 2.2; % Pathloss exponent IRS-UE

L1 = 2;  % Number of paths BS-IRS
L2 = 2;  % Number of paths IRS-UE
L  = L1*L2; % Total cascaded paths

% ---BS to IRS (L1 paths) ---
% Each path has a different distance around the d_BS_IRS
d1_paths = d_BS_IRS + (rand(L1,1) - 0.5) * 20; % +/- 10 meter variation
rho1_paths = C0 * (d1_paths.^-chi_1);          % Unique path loss per path

% Small scale fading
alpha_small = (randn(L1,1) + 1j*randn(L1,1))/sqrt(2); 
alpha_total = alpha_small .* sqrt(rho1_paths);

% Normalized AOA at IRS (phi = d/lambda * sin(theta))
% Range is [-0.5, 0.5] for a standard ULA
phi_TR = -0.5 + rand(L1,1); 
tau_TR = rand(L1,1) * 100e-9; % Random delays up to 100ns
% ---IRS to UE (L2 paths) ---
d2_paths = d_IRS_UE + (rand(L2,1) - 0.5) * 10; % +/- 5 meter variation
rho2_paths = C0 * (d2_paths.^-chi_2);
beta_small = (randn(L2,1) + 1j*randn(L2,1))/sqrt(2);
beta_total = beta_small .* sqrt(rho2_paths);

% Normalized AOD from IRS
phi_RR = -0.5 + rand(L2,1); 
tau_RR = rand(L2,1) * 100e-9;
% pathloss_avg=rho1_paths.*rho2_paths;
% avg_rho1 = mean(rho1_paths);
% avg_rho2 = mean(rho2_paths);
% pathloss_avg = avg_rho1 * avg_rho2;   % Cascaded pathloss
 
c_gain = zeros(L,1); % c_l3^C
phi_C  = zeros(L,1); % phi_l3^C
tau_C  = zeros(L,1); % tau_l3^C

idxL = 1;
for l1 = 1:L1
    for l2 = 1:L2
         
        c_gain(idxL) = alpha_total(l1) * beta_total(l2);
        phi_C(idxL) = phi_TR(l1) - phi_RR(l2);
        tau_C(idxL) = tau_TR(l1) + tau_RR(l2);
        idxL = idxL + 1;
    end
end
 
% Spatial steering vector function
% a_ula uses the normalized angle phi_eff which includes beam squint
a_ula = @(phi_eff) exp(-1j*2*pi*(0:M-1)'*phi_eff);
%% ================= SIMULATION =================
N_values = [16, 32, 64, 128, 256, 512];
rate_results_WFMM = zeros(1,length(N_values));
rate_results_eqMM=zeros(1,length(N_values));
rate_quantized_wf=zeros(1,length(N_values));
rate_eq_quantized=zeros(1,length(N_values));
rate_center_wf=zeros(1,length(N_values));
rate_eq_center=zeros(1,length(N_values));
rate_benchmark = zeros(1,length(N_values));

for idxN = 1:length(N_values)
    N = N_values(idxN);
    n_sc = 0:N-1;
    f_vec = (n_sc * (B/N))- (B/2)-(B/(2*N));
    % Generate the Frequency Domain Channel Matrix H
    h = zeros(M, N);
    for k = 1:N
        fk = f_vec(k);
        for l = 1:L
            phi_squinted = (1 + fk/fc) * phi_C(l); 
            % Accumulate contribution
            h(:,k) = h(:,k) + c_gain(l)*a_ula(phi_squinted)*exp(-1j*2*pi*fk*tau_C(l));
        end
    end
    
    % Theta initialization
    Theta_init = exp(1j*2*pi*rand(M,1));
    
    %% ================= METHOD 1: WF + MM =================
    Theta=Theta_init; 
    R_prev=0;

    for iter=1:max_iter
        eff_h_sq=abs(Theta'*h).^2;
        p_opt=waterfilling(P_tot,eff_h_sq(:),sigma2);
        e_curr=Theta;
        gamma_vals=p_opt(:)/sigma2;
    
        for mm_iter=1:num_iterations_mm
            q_sum=zeros(M,1);
            for n_sc=1:N
                gn=h(:,n_sc);
                gn_tilde=gamma_vals(n_sc)*gn*(gn'*e_curr);
                denom=1-gamma_vals(n_sc)*abs(e_curr'*gn)^2+2*real(e_curr'*gn_tilde);
                denom=max(denom,1e-10);
                dn=gn_tilde/denom;
                beta_val=sum(abs(gn_tilde).^2)/(denom^2);
                q_sum=q_sum+(dn+2*beta_val*e_curr);
            end
            e_curr=exp(1j*angle(q_sum));
        end
    
        Theta=e_curr;
        snr_n=(abs(Theta'*h).^2.*p_opt')/sigma2;
        R_curr=sum(log2(1+snr_n));
    
        if abs(R_curr-R_prev)<epsilon
            break; 
        end
        R_prev=R_curr;
    end
    
    rate_results_WFMM(idxN)=real(R_curr);
    
    %% ================= METHOD 2: Equal + MM =================
    Theta=Theta_init; 
    R_prev=0;
    p_eq=P_tot/N; 
    gamma_eq=p_eq/sigma2;
    
    for iter=1:max_iter
        e_curr=Theta;
        for mm_iter=1:num_iterations_mm
            q_sum=zeros(M,1);
            for n_sc=1:N
                gn=h(:,n_sc);
                gn_tilde=gamma_eq*gn*(gn'*e_curr);
                denom=1-gamma_eq*abs(e_curr'*gn)^2+2*real(e_curr'*gn_tilde);
                denom=max(denom,1e-10);
                dn=gn_tilde/denom;
                beta_val=sum(abs(gn_tilde).^2)/(denom^2);
                q_sum=q_sum+(dn+2*beta_val*e_curr);
            end
            e_curr=exp(1j*angle(q_sum));
        end
        Theta=e_curr;
        R_curr_eq=sum(log2(1+(abs(Theta'*h).^2*p_eq)/sigma2));
        if abs(R_curr_eq-R_prev)<epsilon
            break; 
        end
        R_prev=R_curr_eq;
    end
    
    rate_results_eqMM(idxN)=real(R_curr_eq);

    %% ===== METHOD 3: Quantized Phase + WF =====  
    energy_sc = sum(abs(h).^2,1);   % energy per subcarrier
    [~, best_sc] = max(energy_sc);
    Theta_ideal = exp(1j*angle(h(:,best_sc)));
    % no. of quantization levels
    num_bits = 2;                  % 2-bit
    num_levels = 2^num_bits;
    phase_step = 2*pi/num_levels;
    %Quantize phases
    phases_ideal = angle(Theta_ideal);
    phases_quantized = round(phases_ideal/phase_step)*phase_step;
    Theta_quantized = exp(1j*phases_quantized);
    % The Effective channel becomes
    eff_quantized = abs(Theta_quantized'*h).^2;
    % Waterfilling
    p_quantized = waterfilling(P_tot,eff_quantized(:),sigma2);

    rate_quantized_wf(idxN) = sum(log2(1 + (eff_quantized.*p_quantized')/sigma2));

    %% ===== METHOD 4: Quantized + Equal Power =====
    rate_eq_quantized(idxN) = sum(log2(1 + (eff_quantized*gamma_eq)));
    %% ===== METHOD 5: Center + Waterfilling =====
    center_idx=floor(N/2);
    Theta_center=exp(1j*angle(h(:,center_idx)));
    eff_center=abs(Theta_center'*h).^2;
    p_center=waterfilling(P_tot,eff_center(:),sigma2);
    rate_center_wf(idxN)=sum(log2(1+(eff_center.*p_center')/sigma2));
    %% ===== METHOD 6: Center + Equal Power =====
    rate_eq_center(idxN)=sum(log2(1+(eff_center*gamma_eq)));
    %% ===== BENCHMARK (THEORETICAL) =====
    p_equal = P_tot / N;
    %% ===== EFFECTIVE MULTIPATH PATHLOSS (LARGE SCALE ONLY) =====
    
    %% ===== BENCHMARK SNR USING EFFECTIVE PATHLOSS =====
    %% ===== EFFECTIVE MULTIPATH POWER (γ_d3^2 SUM) =====
    % pathloss_eff = sum(abs(c_gain).^2);
    % 
    % snr_benchmark = ((M^2 * pathloss_eff) .* p_opt') / sigma2;
    % rate_benchmark(idxN) = sum(log2(1 + snr_benchmark));
    %% ===== PER-SUBCARRIER PERFECT PHASE BENCHMARK =====
    % p(f_k) = h(:,k)
    % H_upper(f_k) = sum(|h(:,k)|)

    H_upper = sum(abs(h), 1);      % 1 × N vector (L1 norm per subcarrier)

    % Use same WF power vector p_opt from Method-1
    snr_upper = (H_upper.^2 .* p_opt') / sigma2;

    rate_benchmark(idxN) = sum(log2(1 + snr_upper));


    fprintf('Completed N= %d\n',N);
         
end
 
%% ================= PLOTS =================
 % figure;
% ===== Benchmark (keep as is) =====
plot(N_values, rate_benchmark, 'k--', 'LineWidth', 2);hold on;

% ===== Water-Filling (Solid Lines) =====
plot(N_values, rate_results_WFMM, 'b-o', 'LineWidth', 3);   % MM
plot(N_values, rate_center_wf,   'r-d', 'LineWidth', 2);   % Center
plot(N_values, rate_quantized_wf,'g-^', 'LineWidth', 2);   % Quantized

% ===== Equal Power (Dashed, Same Colors) =====
plot(N_values, rate_results_eqMM,   'b--o', 'LineWidth', 2);
plot(N_values, rate_eq_center,      'r--d', 'LineWidth', 2);
plot(N_values, rate_eq_quantized,   'g--^', 'LineWidth', 2);

 
% plot(N_values, rate_benchmark,'k--','LineWidth',2); 
% plot(N_values,rate_results_WFMM,'b-o','LineWidth',3); hold on;
% plot(N_values,rate_center_wf,'k-.d','LineWidth',2);
% plot(N_values,rate_quantized_wf,'r-.^','LineWidth',2);
% plot(N_values,rate_results_eqMM,'g-s','LineWidth',2);
% plot(N_values,rate_eq_center,'c-v','LineWidth',2);
% plot(N_values,rate_eq_quantized,'m:*','LineWidth',2);
 
% semilogy(N_values,rate_results_WFMM,'b-o','LineWidth',3); hold on;
% semilogy(N_values,rate_center_wf,'k-.d','LineWidth',2);
% semilogy(N_values,rate_quantized_wf,'r-.^','LineWidth',2);
% semilogy(N_values,rate_results_eqMM,'g--s','LineWidth',2);
% semilogy(N_values,rate_eq_center,'c--v','LineWidth',2);
% semilogy(N_values,rate_eq_quantized,'m:*','LineWidth',2);
% semilogy(N_values,rate_benchmark,'k--','LineWidth',3);
grid on;
xlabel('Number of Subcarriers (N)');
ylabel('Sum Rate (bps/Hz)');
legend( 'Genie aided upper bound','AO (WF + MM)','Center+WF','Quantized+WF','Equal+MM','Center+Eq','Quantized+Eq');
   
set(gca,'FontSize',12);

%% ================= WATERFILLING =================
function p_opt = waterfilling(P_total, g_n, sigma2)
g_n=g_n(:);
[g_sorted,idx]=sort(g_n,'descend');
K=length(g_n);
while K>0
    mu=(P_total+sum(sigma2./g_sorted(1:K)))/K;
    if mu>sigma2/g_sorted(K) 
        break; 
    end
    K=K-1;
end
p_opt=zeros(size(g_n));
mu=(P_total+sum(sigma2./g_sorted(1:K)))/K;
for i=1:K
    p_opt(idx(i))=max(0,mu-sigma2/g_sorted(i));
end
end
