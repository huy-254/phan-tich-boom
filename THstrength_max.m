function f = THstrength_max(E1_layer,E2_layer,theta_layer,G12_layer,nju_layer,...
    E1_tens_layer_strength,E2_tens_layer_strength,E1_compr_layer_strength,...
    E2_compr_layer_strength,G12_layer_strength,Q_lam,sigma_x,tau_xy)
% Tsai-Hill cho tung lop, lay gia tri lon nhat khi doi dau sigma_x va tau_xy
% (2 phia doi xung cua mat cat chiu keo/nen nguoc nhau).
% Vao: Q_lam = A_lam/t (ma tran do cung trung binh cua lop ghep)
%      sigma_x, tau_xy: ung suat trung binh trong lop ghep (Pa)
f = zeros(length(theta_layer),1);
for sg = [-1 1]
    for st = [-1 1]
        strain_xy0 = Q_lam\[sg*sigma_x; 0; st*tau_xy];
        f = max(f, THstrength(E1_layer,E2_layer,theta_layer,G12_layer,nju_layer,...
            E1_tens_layer_strength,E2_tens_layer_strength,E1_compr_layer_strength,...
            E2_compr_layer_strength,G12_layer_strength,strain_xy0));
    end
end
end
