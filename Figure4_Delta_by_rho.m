%%Alice Henman%%
%%Evolutionary Branching Paper - Figure 7%%

%%Default graphing layout from Denis
set(0,'defaultTextFontName', 'Arial');
set(0,'defaultaxesfontsize', 20); % 25 for 1X3, 20 for 1X2 figures
%set(0,'defaultLegendInterpreter','latex');
set(0,'defaultAxesTickLabelInterpreter','none');
set(0,'defaulttextinterpreter','none');
set(0,'defaultAxesXGrid','off');
set(0,'defaultAxesYGrid','off');
set(0,'defaultAxesTickDir','out');
set(0,'defaultAxesLineWidth',1.5);

%C = orderedcolors("gem12");
C = turbo(8 + 2);   % numel(gs) + 2 evenly spaced colours along turbo
C= C(2:end-1, :); 

G = readtable("C:\Users\alice\OneDrive - Durham University\Documents\GitKraken\Evolutionary branching paper\delta_vs_rho.csv", 'TextType', 'char');

gamma01 = G(G.gamma==0.1 & G.seed==1,{'rho','mean_delta'});
gamma02 = G(G.gamma==0.2 & G.seed==1,{'rho','mean_delta'});
gamma03 = G(G.gamma==0.3 & G.seed==1,{'rho','mean_delta'});
gamma04 = G(G.gamma==0.4 & G.seed==1,{'rho','mean_delta'});
gamma05 = G(G.gamma==0.5 & G.seed==1,{'rho','mean_delta'});
gamma06 = G(G.gamma==0.6 & G.seed==1,{'rho','mean_delta'});
gamma075= G(G.gamma==0.75& G.seed==1,{'rho','mean_delta'});
gamma09 = G(G.gamma==0.9 & G.seed==1,{'rho','mean_delta'});

figure;
hold on;
plot(gamma01.rho, gamma01.mean_delta, '-','LineWidth',3,'DisplayName',"$\gamma=0.1$",'Color',C(1,:));
plot(gamma02.rho, gamma02.mean_delta, '-','LineWidth',3,'DisplayName',"$\gamma=0.2$",'Color',C(2,:));
plot(gamma03.rho, gamma03.mean_delta, '-','LineWidth',3,'DisplayName',"$\gamma=0.3$",'Color',C(3,:));
plot(gamma04.rho, gamma04.mean_delta, '-','LineWidth',3,'DisplayName',"$\gamma=0.4$",'Color',C(4,:));
plot(gamma05.rho, gamma05.mean_delta, '-','LineWidth',3,'DisplayName',"$\gamma=0.5$",'Color',C(5,:));
plot(gamma06.rho, gamma06.mean_delta, '-','LineWidth',3,'DisplayName',"$\gamma=0.6$",'Color',C(6,:));
plot(gamma075.rho,gamma075.mean_delta,'-','LineWidth',3,'DisplayName',"$\gamma=0.75$",'Color',C(7,:));
plot(gamma09.rho, gamma09.mean_delta, '-','LineWidth',3,'DisplayName',"$\gamma=0.9$",'Color',C(8,:));
xlabel("$\rho = \frac{\sigma_\alpha^2}{\sigma_k^2}$",Interpreter="latex");
ylabel("$\frac{\Delta^*}{\sigma_\alpha}$",Interpreter="latex");
legend('Interpreter','latex','Location','eastoutside');
grid on;
box on;
