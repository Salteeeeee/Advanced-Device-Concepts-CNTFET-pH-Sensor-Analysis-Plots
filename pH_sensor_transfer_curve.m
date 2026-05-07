% AIDAN-BALLPARK VALUES
gate_area = (2*10^-9) * (50*10^-9); %100 nm^2 = 1*10^-16 m^2
Ns = 5 * 10^18; %OH/m^2
% ASSUME Ka = Kb from PZC
Ka = 4*10^-8;
Kb = Ka;
Cdl = 0.067 * 10^4 / 10^3; % Cdl in F/m^2
pH = [1.34 2.17 3.27 4.22 5.54 7.40 8.76 10.29 11.30 12.68];
q = 1.60218 * 10^-19; % elementary charge in coulombs
kB = 1.380649 * 10^-23; % the boltzmann constant

% CONDITIONS GIVEN FROM PAPER
T = 20.9; %temp in celcius
T = T + 273.15; %temperature in Kelvin
vds = -0.2;

v_thermal = (kB*T)/q; % simplify the exponents in psi 0 equation

psi_list = zeros(1, length(pH));
i = 1;
for p = pH
    H_bulk = 10^(-p);

    % define function handle
    f = @(psi) Cdl*psi - q*Ns * ( ...
        ((H_bulk*exp(-psi/v_thermal))/Ka - (Kb/(H_bulk*exp(-psi/v_thermal)))) ./ ...
        (1 + (H_bulk*exp(-psi/v_thermal))/Ka + (Kb/(H_bulk*exp(-psi/v_thermal)))) );

    % initial guess
    psi_init = 0;
    
    % solve
%     options = optimoptions('fsolve','Display','off');
    options = optimset('Display','off');
    psi0 = fsolve(f, psi_init, options); %man, idk if this is right. this shit makes no sense
    psi_list(i) = psi0;
    i = i+1;
end

% REGULAR TRANSFER CHARACTERISTIC STUFF
tox = 10 * 10^-9; % gate oxide thickness = 10 nm
W = 50 * 10^-6; % channel width
L = 20 * 10^-6; % channel length
e0 = 8.854e-14; %vacuum permittivity
permittivity = 25; %permittivity of HfO2
mu = 10000 / 10^4; % surface carrier mobility of CNTs in m^2/(V*s)
v_threshold = -0.56; %ballpark guess from paper

Cox = (permittivity*e0)/tox;
% beta = ((mu*permittivity)/tox) * (W/L);

j = 1;
labels = strings(1, length(pH));
for p = psi_list
    vgs = 0:-0.01:-1.5;
    ids = zeros(size(vgs));
    n = size(vgs);
    for i = 1:n(2)
        Vgs_eff = -(vgs(i) + p);
        Vds_eff = -vds;
        Vth_eff = -v_threshold;

        Vgt = Vgs_eff - Vth_eff;
        if Vgt <= 0
            ids(i) = 0;
        elseif Vds_eff < Vgt
            ids(i) = iLin(Vgs_eff, mu, Cox, W, L, Vds_eff, Vth_eff);
        else
            ids(i) = iSat(Vgs_eff, mu, Cox, W, L, Vth_eff);
        end
    end
    % plotting
    plot(vgs, ids);
    xlabel('Vgs (V)');
    ylabel('Ids (A)');
    title('TFT Transfer Characteristics');
    hold on;
    % end plotting
    lab = "pH " + pH(j);
    labels(j) = lab;
    j = j+1;
end

legend(labels, 'Location', 'best');



%%%%%% PLOTTING IDS vs pH FOR A CONSTANT VGS %%%%%%%%%
figure;
iph = zeros(size(pH));
i = 1;
vgph = -1.0;
for p = psi_list
    Vgs_eff = -(vgph + p);
    Vds_eff = -vds;
    Vth_eff = -v_threshold;

    Vgt = Vgs_eff - Vth_eff;
    if Vgt <= 0
        iph(i) = 0;
    elseif Vds_eff < Vgt
        iph(i) = iLin(Vgs_eff, mu, Cox, W, L, Vds_eff, Vth_eff);
    else
        iph(i) = iSat(Vgs_eff, mu, Cox, W, L, Vth_eff);
    end
    i = i+1;
end

grid on;
plot(pH, iph, 'marker', 'o');
xticks(0:1:14);
xlabel('pH');
ylabel('Ids (A)');
title('Ids vs. pH for constant Vgs = -1V');


%%%% Plotting pH vs Vth %%%%%%%%%%%%%%%%%%%%%
figure;
grid on;
eff_vth = -psi_list + v_threshold;
plot(pH, eff_vth, 'marker', 'o');
xticks(0:3:14);
yticks(-1:0.2:-0.2);
xlabel('pH');
ylabel('Vth (V)');
title('Vth vs. pH');
