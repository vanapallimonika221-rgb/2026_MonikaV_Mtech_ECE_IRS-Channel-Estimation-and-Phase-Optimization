clc;
close all;
clear all;
rng(2);

%% ================= SYSTEM PARAMETERS =================
fc = 28e9;
B  = 500e6;
lambda_c = 3e8/fc;
d = 0.5*lambda_c;

max_iter = 10; 
num_iterations_mm = 30;
epsilon = 1e-4;

sigma2_dBm = -104.7;
sigma2 = 10^((sigma2_dBm - 30)/10);

P_tot_dBW = 10;
P_tot = 10^(P_tot_dBW/10);

%% ================= FIX N =================
N = 256;   % Fixed number of subcarriers

%% ================= M VALUES =================
% M_values = [512 1024 2048 4096 8092];
M_values=[512,1024,2048,4096];
%% ================= GEOMETRY & PATHLOSS =================
C0=(lambda_c/(4*pi))^2;
d_BS_IRS = 50;
d_IRS_UE = 20;
chi_1 = 2;
chi_2 = 2.2;

L1 = 2;  
L2 = 2;  
L  = L1*L2;

d1_paths = d_BS_IRS + (rand(L1,1) - 0.5) * 20;
rho1_paths = C0 * (d1_paths.^-chi_1);
alpha_small = (randn(L1,1) + 1j*randn(L1,1))/sqrt(2); 
alpha_total = alpha_small .* sqrt(rho1_paths);

phi_TR = -0.5 + rand(L1,1); 
tau_TR = rand(L1,1) * 100e-9;

d2_paths = d_IRS_UE + (rand(L2,1) - 0.5) * 10;
rho2_paths = C0 * (d2_paths.^-chi_2);
beta_small = (randn(L2,1) + 1j*randn(L2,1))/sqrt(2);
beta_total = beta_small .* sqrt(rho2_paths);

phi_RR = -0.5 + rand(L2,1); 
tau_RR = rand(L2,1) * 100e-9;

c_gain = zeros(L,1); 
phi_C  = zeros(L,1); 
tau_C  = zeros(L,1);

idxL = 1;
for l1 = 1:L1
    for l2 = 1:L2
        c_gain(idxL) = alpha_total(l1) * beta_total(l2);
        phi_C(idxL) = phi_TR(l1) - phi_RR(l2);
        tau_C(idxL) = tau_TR(l1) + tau_RR(l2);
        idxL = idxL + 1;
    end
end

%% ================= RESULTS ARRAYS =================
rate_results_WFMM = zeros(1,length(M_values));
rate_results_eqMM = zeros(1,length(M_values));
rate_quantized_wf = zeros(1,length(M_values));
rate_eq_quantized = zeros(1,length(M_values));
rate_center_wf = zeros(1,length(M_values));
rate_eq_center = zeros(1,length(M_values));
rate_benchmark = zeros(1,length(M_values));

%% ================= FREQUENCY GRID =================
n_sc = 0:N-1;
f_vec = (n_sc * (B/N))- (B/2)-(B/(2*N));

%% ================= MAIN LOOP OVER M =================
for idxM = 1:length(M_values)
    M = M_values(idxM);

    a_ula = @(phi_eff) exp(-1j*2*pi*(0:M-1)'*phi_eff);

    %% Channel
    h = zeros(M, N);
    for k = 1:N
        fk = f_vec(k);
        for l = 1:L
            phi_squinted = (1 + fk/fc) * phi_C(l); 
            h(:,k) = h(:,k) + c_gain(l)*a_ula(phi_squinted)*exp(-1j*2*pi*fk*tau_C(l));
        end
    end

    Theta_init = exp(1j*2*pi*rand(M,1));

    %% ===== METHOD 1: WF + MM =====
    Theta=Theta_init; R_prev=0;
    for iter=1:max_iter
        eff_h_sq=abs(Theta'*h).^2;
        p_opt=waterfilling(P_tot,eff_h_sq(:),sigma2);
        e_curr=Theta;
        gamma_vals=p_opt(:)/sigma2;

        for mm_iter=1:num_iterations_mm
            q_sum=zeros(M,1);
            for n_sc_i=1:N
                gn=h(:,n_sc_i);
                gn_tilde=gamma_vals(n_sc_i)*gn*(gn'*e_curr);
                denom=1-gamma_vals(n_sc_i)*abs(e_curr'*gn)^2+2*real(e_curr'*gn_tilde);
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
        if abs(R_curr-R_prev)<epsilon, break; end
        R_prev=R_curr;
    end
    rate_results_WFMM(idxM)=real(R_curr);

    %% ===== METHOD 2: Equal + MM =====
    Theta=Theta_init; R_prev=0;
    p_eq=P_tot/N; gamma_eq=p_eq/sigma2;
    for iter=1:max_iter
        e_curr=Theta;
        for mm_iter=1:num_iterations_mm
            q_sum=zeros(M,1);
            for n_sc_i=1:N
                gn=h(:,n_sc_i);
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
        if abs(R_curr_eq-R_prev)<epsilon, break; end
        R_prev=R_curr_eq;
    end
    rate_results_eqMM(idxM)=real(R_curr_eq);

    %% ===== METHOD 3: Quantized + WF =====
    energy_sc = sum(abs(h).^2,1);
    [~, best_sc] = max(energy_sc);
    Theta_ideal = exp(1j*angle(h(:,best_sc)));

    num_bits = 2;
    phase_step = 2*pi/(2^num_bits);
    phases_quantized = round(angle(Theta_ideal)/phase_step)*phase_step;
    Theta_quantized = exp(1j*phases_quantized);

    eff_quantized = abs(Theta_quantized'*h).^2;
    p_quantized = waterfilling(P_tot,eff_quantized(:),sigma2);
    rate_quantized_wf(idxM)=sum(log2(1+(eff_quantized.*p_quantized')/sigma2));

    %% ===== METHOD 4: Quantized + Equal =====
    rate_eq_quantized(idxM)=sum(log2(1+(eff_quantized*gamma_eq)));

    %% ===== METHOD 5: Center + WF =====
    center_idx=floor(N/2);
    Theta_center=exp(1j*angle(h(:,center_idx)));
    eff_center=abs(Theta_center'*h).^2;
    p_center=waterfilling(P_tot,eff_center(:),sigma2);
    rate_center_wf(idxM)=sum(log2(1+(eff_center.*p_center')/sigma2));

    %% ===== METHOD 6: Center + Equal =====
    rate_eq_center(idxM)=sum(log2(1+(eff_center*gamma_eq)));

    %% ===== METHOD 7: Benchmark =====
    H_upper=sum(abs(h),1);
    snr_upper=(H_upper.^2.*p_opt')/sigma2;
    rate_benchmark(idxM)=sum(log2(1+snr_upper));

    fprintf('Completed M = %d\n',M);
end

%% ================= PLOT =================
figure;
x_axis = log2(M_values);
% x_axis=M_values;
plot(x_axis,rate_benchmark,'k--','LineWidth',2); hold on;
plot(x_axis,rate_results_WFMM,'b-o','LineWidth',3); 
plot(x_axis,rate_center_wf,'r-d','LineWidth',2);
plot(x_axis,rate_quantized_wf,'g-^','LineWidth',2);
plot(x_axis,rate_results_eqMM,'b--o','LineWidth',2);
plot(x_axis,rate_eq_center,'r--d','LineWidth',2);
plot(x_axis,rate_eq_quantized,'g--^','LineWidth',2);
 
% semilogy(x_axis,rate_results_WFMM,'b-o','LineWidth',3); hold on;
% semilogy(x_axis,rate_center_wf,'k-.d','LineWidth',2);
% semilogy(x_axis,rate_quantized_wf,'r-.^','LineWidth',2);
% semilogy(x_axis,rate_results_eqMM,'g--s','LineWidth',2);
% semilogy(x_axis,rate_eq_center,'c--v','LineWidth',2);
% semilogy(x_axis,rate_eq_quantized,'m:*','LineWidth',2);
% semilogy(x_axis,rate_benchmark,'k--','LineWidth',3);

grid on;
xlabel('log_2(M)  (IRS Elements)');
ylabel('Sum Rate (bps/Hz)');
legend('Genie aided upper bound','AO (WF + MM)','Center+WF','Quantized+WF','Equal+MM','Center+Eq','Quantized+Eq');
set(gca,'FontSize',12);

%% ================= WATERFILLING =================
function p_opt = waterfilling(P_total, g_n, sigma2)
g_n=g_n(:);
[g_sorted,idx]=sort(g_n,'descend');
K=length(g_n);
while K>0
    mu=(P_total+sum(sigma2./g_sorted(1:K)))/K;
    if mu>sigma2/g_sorted(K), break; end
    K=K-1;
end
p_opt=zeros(size(g_n));
mu=(P_total+sum(sigma2./g_sorted(1:K)))/K;
for i=1:K
    p_opt(idx(i))=max(0,mu-sigma2/g_sorted(i));
end
end
