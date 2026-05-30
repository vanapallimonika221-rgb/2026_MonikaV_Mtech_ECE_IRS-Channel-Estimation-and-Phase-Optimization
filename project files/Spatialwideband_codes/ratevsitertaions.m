% clc; close all; clear all;
% rng(2);
% 
% %% ================= SYSTEM PARAMETERS =================
% fc = 28e9;
% B  = 500e6;
% lambda_c = 3e8/fc;
% 
% sigma2_dBm = -104.7;
% sigma2 = 10^((sigma2_dBm - 30)/10);
% 
% P_tot_dBW = 10;
% P_tot = 10^(P_tot_dBW/10);
% 
% max_iter = 20;      
% num_MM_iter = 30;
% epsilon = 1e-4;
% 
% %% ================= SWEEP VALUES =================
% M_list = [512 1024 2048];
% N_list = [256,512];
% 
% %% ================= GEOMETRY & PATHLOSS =================
% C0=(lambda_c/(4*pi))^2;
% d_BS_IRS = 50;
% d_IRS_UE = 20;
% chi_1 = 2; 
% chi_2 = 2.2;
% 
% L1 = 2;  
% L2 = 2;  
% L  = L1*L2;
% 
% d1_paths = d_BS_IRS + (rand(L1,1) - 0.5) * 20;
% rho1_paths = C0 * (d1_paths.^-chi_1);
% alpha_small = (randn(L1,1) + 1j*randn(L1,1))/sqrt(2); 
% alpha_total = alpha_small .* sqrt(rho1_paths);
% 
% phi_TR = -0.5 + rand(L1,1); 
% tau_TR = rand(L1,1) * 100e-9;
% 
% d2_paths = d_IRS_UE + (rand(L2,1) - 0.5) * 10;
% rho2_paths = C0 * (d2_paths.^-chi_2);
% beta_small = (randn(L2,1) + 1j*randn(L2,1))/sqrt(2);
% beta_total = beta_small .* sqrt(rho2_paths);
% 
% phi_RR = -0.5 + rand(L2,1); 
% tau_RR = rand(L2,1) * 100e-9;
% 
% c_gain = zeros(L,1); 
% phi_C  = zeros(L,1); 
% tau_C  = zeros(L,1);
% 
% idxL = 1;
% for l1 = 1:L1
%     for l2 = 1:L2
%         c_gain(idxL) = alpha_total(l1) * beta_total(l2);
%         phi_C(idxL) = phi_TR(l1) - phi_RR(l2);
%         tau_C(idxL) = tau_TR(l1) + tau_RR(l2);
%         idxL = idxL + 1;
%     end
% end
% 
% figure; hold on; grid on;
% legend_entries = {};
% 
% %% ================= OUTER LOOPS =================
% for m_idx = 1:length(M_list)
% for n_idx = 1:length(N_list)
% 
% M = M_list(m_idx);
% N = N_list(n_idx);
% d = 0.5*lambda_c;
% 
% a_ula = @(phi_eff) exp(-1j*2*pi*(0:M-1)'*phi_eff);
% 
% %% ===== Frequency Grid =====
% n_sc = 0:N-1;
% f_vec = (n_sc * (B/N))- (B/2)-(B/(2*N));
% 
% %% ===== Channel =====
% h = zeros(M,N);
% for k = 1:N
%     fk = f_vec(k);
%     for l = 1:L
%         phi_squinted = (1 + fk/fc) * phi_C(l); 
%         h(:,k) = h(:,k) + c_gain(l)*a_ula(phi_squinted)*exp(-1j*2*pi*fk*tau_C(l));
%     end
% end
% 
% %% ================= AO SIMULATION =================
% Theta = exp(1j*2*pi*rand(M,1));
% rate_AO = zeros(1,max_iter);
% 
% for iter=1:max_iter
%     eff_h_sq=abs(Theta'*h).^2;
%     p_opt=waterfilling(P_tot,eff_h_sq(:),sigma2);
%     gamma_vals=p_opt(:)/sigma2;
%     e_curr=Theta;
% 
%     for mm=1:num_MM_iter
%         q_sum=zeros(M,1);
%         for k=1:N
%             gn=h(:,k);
%             gt=gamma_vals(k)*gn*(gn'*e_curr);
%             denom=1-gamma_vals(k)*abs(e_curr'*gn)^2+2*real(e_curr'*gt);
%             denom=max(denom,1e-10);
%             q_sum=q_sum+gt/denom;
%         end
%         e_curr=exp(1j*angle(q_sum));
%     end
% 
%     Theta=e_curr;
%     snr=(abs(Theta'*h).^2.*p_opt')/sigma2;
%     rate_AO(iter)=sum(log2(1+snr));
%     fprintf('M=%d, N=%d, Iter=%d, Rate=%.4f\n', M, N, iter, rate_AO(iter));
% 
% end
% 
% %% ================= FIXED-POINT THEORY =================
% % Theta_fp = Theta;
% % rate_prev = -inf;
% % 
% % for ao = 1:100
% %     eff_h_sq=abs(Theta_fp'*h).^2;
% %     p_opt=waterfilling(P_tot,eff_h_sq(:),sigma2);
% %     gamma_vals=p_opt(:)/sigma2;
% %     e_curr=Theta_fp;
% % 
% %     for mm=1:40
% %         q_sum=zeros(M,1);
% %         for k=1:N
% %             gn=h(:,k);
% %             gt=gamma_vals(k)*gn*(gn'*e_curr);
% %             denom=1-gamma_vals(k)*abs(e_curr'*gn)^2+2*real(e_curr'*gt);
% %             denom=max(denom,1e-10);
% %             q_sum=q_sum+gt/denom;
% %         end
% %         e_curr=exp(1j*angle(q_sum));
% %     end
% % 
% %     Theta_fp=e_curr;
% %     snr=(abs(Theta_fp'*h).^2.*p_opt')/sigma2;
% %     rate_fp=sum(log2(1+snr));
% % 
% %     if abs(rate_fp-rate_prev)<1e-7
% %         break;
% %     end
% %     rate_prev=rate_fp;
% % end
% 
% %% ================= PLOT =================
% plot(1:max_iter,rate_AO,'LineWidth',2);
% %yline(rate_fp,'--','LineWidth',2,'HandleVisibility','off');
% 
% 
% legend_entries{end+1}=['AO M=' num2str(M) ',N=' num2str(N)];
% % legend_entries{end+1}=['Theory M=' num2str(M) ',N=' num2str(N)];
% 
% end
% end
% 
% xlabel('AO Iteration');
% ylabel('Sum Rate (bps/Hz)');
% % title('AO vs Fixed-Point Convergence for Different (M,N)');
% legend(legend_entries,'Location','SouthEast');
% set(gca,'FontSize',12);
% 
% %% ================= WATERFILLING =================
% function p_opt = waterfilling(P_total, g_n, sigma2)
% g_n=g_n(:);
% [g_sorted,idx]=sort(g_n,'descend');
% K=length(g_n);
% while K>0
%     mu=(P_total+sum(sigma2./g_sorted(1:K)))/K;
%     if mu>sigma2/g_sorted(K), break; end
%     K=K-1;
% end
% p_opt=zeros(size(g_n));
% mu=(P_total+sum(sigma2./g_sorted(1:K)))/K;
% for i=1:K
%     p_opt(idx(i))=max(0,mu-sigma2/g_sorted(i));
% end
% end


 clc; close all; clear; rng(2);

%% ================= SYSTEM PARAMETERS =================
fc = 28e9;
B  = 500e6;
lambda_c = 3e8/fc;

sigma2_dBm = -104.7;
sigma2 = 10^((sigma2_dBm - 30)/10);

P_tot_dBW = 10;
P_tot = 10^(P_tot_dBW/10);

max_iter = 20;
num_MM_iter = 30;

%% ================= SWEEP VALUES =================
M_list = [512 1024 2048];
N_list = [256 512];

%% ================= GEOMETRY & PATHLOSS =================
C0 = (lambda_c/(4*pi))^2;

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
        phi_C(idxL)  = phi_TR(l1) - phi_RR(l2);
        tau_C(idxL)  = tau_TR(l1) + tau_RR(l2);
        idxL = idxL + 1;
    end
end

%% ================= FIGURE SETTINGS =================
figure; hold on; grid on;

colors = lines(length(M_list));         % one color per M
line_styles = {'--','-'};               % solid/dashed per N
markers = {'o','s','^','d','v','>'};    % 6 distinct markers
mark_every = 3;

legend_entries = {};
plot_handles = [];
final_rates = [];

curve_counter = 1;

%% ================= OUTER LOOPS =================
for m_idx = 1:length(M_list)
for n_idx = 1:length(N_list)

M = M_list(m_idx);
N = N_list(n_idx);

a_ula = @(phi_eff) exp(-1j*2*pi*(0:M-1)'*phi_eff);

%% ===== Frequency Grid =====
n_sc = 0:N-1;
f_vec = (n_sc * (B/N)) - (B/2) - (B/(2*N));

%% ===== Channel Construction =====
h = zeros(M,N);
for k = 1:N
    fk = f_vec(k);
    for l = 1:L
        phi_squinted = (1 + fk/fc) * phi_C(l);
        h(:,k) = h(:,k) + ...
            c_gain(l)*a_ula(phi_squinted)*exp(-1j*2*pi*fk*tau_C(l));
    end
end

%% ================= AO SIMULATION =================
Theta = exp(1j*2*pi*rand(M,1));
rate_AO = zeros(1,max_iter);

for iter = 1:max_iter
    
    eff_h_sq = abs(Theta'*h).^2;
    p_opt = waterfilling(P_tot,eff_h_sq(:),sigma2);
    gamma_vals = p_opt(:)/sigma2;
    e_curr = Theta;

    for mm = 1:num_MM_iter
        q_sum = zeros(M,1);
        for k = 1:N
            gn = h(:,k);
            gt = gamma_vals(k)*gn*(gn'*e_curr);
            denom = 1 - gamma_vals(k)*abs(e_curr'*gn)^2 ...
                    + 2*real(e_curr'*gt);
            denom = max(denom,1e-10);
            q_sum = q_sum + gt/denom;
        end
        e_curr = exp(1j*angle(q_sum));
    end

    Theta = e_curr;
    snr = (abs(Theta'*h).^2 .* p_opt')/sigma2;
    rate_AO(iter) = sum(log2(1+snr));

    fprintf('M=%d, N=%d, Iter=%d, Rate=%.4f\n',...
        M, N, iter, rate_AO(iter));
end

%% ================= PLOT =================
h_plot = plot(1:max_iter, rate_AO, ...
     'Color', colors(m_idx,:), ...
     'LineStyle', line_styles{n_idx}, ...
     'LineWidth', 2, ...
     'Marker', markers{curve_counter}, ...
     'MarkerIndices', 1:mark_every:max_iter, ...
     'MarkerSize', 6);

plot_handles = [plot_handles; h_plot];
final_rates  = [final_rates; rate_AO(end)];

legend_entries{end+1} = ...
    ['M=' num2str(M) ', N=' num2str(N)];

curve_counter = curve_counter + 1;

end
end

%% ===== SORT LEGEND FROM TOP CURVE =====
[~, sort_idx] = sort(final_rates,'descend');

legend(plot_handles(sort_idx), ...
       legend_entries(sort_idx), ...
       'Location','SouthEast', ...
       'FontSize',11);

xlabel('AO Iteration','FontSize',13);
ylabel('Sum Rate (bps/Hz)','FontSize',13);
set(gca,'FontSize',12);
box on;

%% ================= WATERFILLING FUNCTION =================
function p_opt = waterfilling(P_total, g_n, sigma2)

g_n = g_n(:);
[g_sorted, idx] = sort(g_n,'descend');
K = length(g_n);

while K > 0
    mu = (P_total + sum(sigma2./g_sorted(1:K))) / K;
    if mu > sigma2/g_sorted(K)
        break;
    end
    K = K - 1;
end

p_opt = zeros(size(g_n));
mu = (P_total + sum(sigma2./g_sorted(1:K))) / K;

for i = 1:K
    p_opt(idx(i)) = max(0, mu - sigma2/g_sorted(i));
end

end