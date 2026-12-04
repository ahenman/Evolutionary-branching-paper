%%Alice Henman%%
%%Evolutionary Branching with facilitation - Figure 1%%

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

C = orderedcolors("gem12");

%% parameters
C1 = 1;%2.5;
C2 = 0;%2;
sigma1 = 0.55;%0.5;%sqrt(0.5/(1+2gamma))
sigma2 = 0.15;%0.35;%
x0 = 1.5;
sigma = 0.5; %0.25;%width
beta0 = 0;   %symmetric
gamma = 0.5;
r=0.5;

%% (Mexican hat) Wavelet Competition function

% z represents x-y
z=linspace(-2,2,500);

function alpha=alpha(x,y,sigma,beta,gamma)
    alpha = exp(sigma.^2.*beta.^2/2).* ...
(1-gamma*((x-y+sigma.^2.*beta)./sigma).^2).*exp(-(x-y+sigma.^2.*beta).^2./(2*sigma.^2));
end
%The beta parameter can add asymmetry to the competition
%beta=0 is symmetric
%% Plot C
%
figure;
%Plots of competition for 2 different widths
plot(z,alpha(z,0,sigma,beta0,0),'DisplayName', '$\gamma$ = 0', ...
    "LineWidth",2);
hold on;
plot(z,alpha(z,0,sigma,beta0,0.25),'DisplayName', '$\gamma$ = 0.25', ...
    "LineWidth",2);
plot(z,alpha(z,0,sigma,beta0,0.5),'DisplayName', '$\gamma$ = 0.5', ...
    "LineWidth",2);
plot(z,alpha(z,0,sigma,beta0,0.75),'DisplayName', '$\gamma$ = 0.75', ...
    "LineWidth",2);
plot(z,alpha(z,0,sigma,beta0,1),'DisplayName', '$\gamma$ = 1', ...
    "LineWidth",2);
xlabel('Difference in trait value (x-y)');
ylabel('Strength of competition α(x − y)');
grid on;
ax=gca;
ax.FontSize = 20;
legend(FontSize=20,Interpreter="latex");
legend('boxoff');
axis square;
%}
%% Carrying capacity K(x)
%Gaussian centred on x0
function Gauss=G(sigma,x0,x)
    Gauss = exp(-(x-x0).^2./(2*sigma.^2));
end
%derivative of gaussian
function dGauss=dG(sigma,x0,x)
    dGauss = -(x-x0)./(sigma.^2).*exp(-(x-x0).^2./(2*sigma.^2));
end
%K is sum of 2 gaussians (We use C2=0 for plain Gaussian K)
function K=K(C1,C2,sigma1,sigma2,x0,x)
    K = C1*G(sigma1,x0,x)-C2*G(sigma2,x0,x);
end

%% PIP with trait substitution sequence added (Plot A)
f = @(x,y) r*(1-alpha(y,x,sigma,beta0,gamma).*K(C1,C2,sigma1,sigma2,x0,x) ...
    ./(alpha(0,0,sigma,beta0,gamma).*K(C1,C2,sigma1,sigma2,x0,y)));

% Parameters
n_steps = 10; % number of mutations
step_size = 0.2;
initial_trait = 1.1;%x;
initial_trait2 = 1.9;%x;

% Trait values and meshgrid
traits = linspace(1,2,1000);
[X,Y] = meshgrid(traits, traits);

% Simulate TSS
[residents, mutants] = simulate_tss_single_mutant(initial_trait, n_steps, step_size, traits, f);
[residents2, mutants2] = simulate_tss_single_mutant(initial_trait2, n_steps, step_size, traits, f);

% Compute PIP
F = f(X,Y);

% Plot PIP and TSS
figure;
hold on;
contourf(X,Y,F>0,1,'LineStyle','none');
contour(X,Y,F,[0 0],'k','LineWidth',2); %black line for f=0
colormap([1 1 1; 0.6 0.9 0.3]); %green for f>0 white for f<0

scatter(residents(1), residents(1), 250, 'k','filled',...
    'MarkerEdgeColor','k'); %plots initial value in black
scatter(residents(1:end-1), mutants, 110,'filled'); % Mutant steps
scatter(residents(2:end), residents(2:end), 110,'filled'); % Resident steps
%scatter(residents(end), residents(end), 180, 'red','filled',...
%    'MarkerEdgeColor','k');

scatter(residents2(1), residents2(1), 250, 'k','filled',...
    'MarkerEdgeColor','k'); %plots initial value in black
scatter(residents2(1:end-1), mutants2, 110,C(2,:),'filled'); % Mutant steps
scatter(residents2(2:end), residents2(2:end),110, C(3,:),'filled'); % Resident steps
%scatter(residents2(end), residents2(end), 180, 'red','filled',...
%    'MarkerEdgeColor','k');
xline(x0,'--','f_x(y)>0','FontSize',20,'LabelOrientation','horizontal','LabelHorizontalAlignment','left','LineWidth',2);
xline(x0,'--','f_x(y)>0','FontSize',20,'LabelOrientation','horizontal','LabelHorizontalAlignment','left','LabelVerticalAlignment','bottom','LineWidth',2);
xlabel('$\textsf{Resident trait value}$ ($x$)','Interpreter','latex');
ylabel('$\textsf{Mutant trait value}$ ($y$)','Interpreter','latex');
legend('','','Starting trait value','Mutant trait','Resident trait', ...
    '','','','','','Location','southeast');
axis equal;
set(gca,'XTick',x0);
set(gca,'XTickLabel',"x*",'YTickLabel',[]);
box on;
hold off;

% Compute the PIP
function [residents, mutants] = simulate_tss_single_mutant(initial_trait, n_steps, step_size, traits, f)
    residents = zeros(n_steps+1, 1);
    mutants = zeros(n_steps, 1);
    residents(1) = initial_trait;
    for i = 1:n_steps
        res = residents(i);
        % Generate a single candidate mutant nearby
        mut = res + (2*rand-1) * step_size;
        mut = min(max(mut, traits(1)), traits(end));%makes sure mutant value is in range of the trait values
        mutants(i) = mut;
        % If mutant is successful, update resident; else, resident doesn't change
        if f(res, mut) > 0
            residents(i+1) = mut;
        else
            residents(i+1) = res;
        end
    end
end

%}

%% 2 residents

N1 = @(x) K(C1,C2,sigma1,sigma2,x0,x)/alpha(0,0,sigma,beta0,gamma); %1 resident equilibrium
%The equilibrium pop density of resident with trait x1, swap x1 and x2 to
%get pop dens of resident with trait x2
function N = N(x1,C1,C2,sigma1,sigma2,x0,sigma,beta,gamma,x2)
N = (K(C1,C2,sigma1,sigma2,x0,x1).*alpha(0,0,sigma,beta,gamma)- ...
    K(C1,C2,sigma1,sigma2,x0,x2).*alpha(x1,x2,sigma,beta,gamma))./( ...
    alpha(0,0,sigma,beta,gamma).^2-alpha(x1,x2,sigma,beta,gamma).*alpha(x2,x1,sigma,beta,gamma));
end
Nfun = @(x,xb) N(x,C1,C2,sigma1,sigma2,x0,sigma,beta0,gamma,xb);

%fitness for 2 residents
function fit12 =fit12(r,sigma,beta,gamma,C1,C2,sigma1,sigma2,x0,y,x1,x2)
fit12 = r*(1-(alpha(y,x1,sigma,beta,gamma).*N(x1,C1,C2,sigma1,sigma2,x0,sigma,beta,gamma,x2)+ ...
    alpha(y,x2,sigma,beta,gamma).*N(x2,C1,C2,sigma1,sigma2,x0,sigma,beta,gamma,x1))./K(C1,C2,sigma1,sigma2,x0,y));
end

f2 = @(x1,x2,y) fit12(r,sigma,beta0,gamma,C1,C2,sigma1,sigma2,x0,y,x1,x2);
%% Numerical Simulation (up to 2 branches)

%
numberofrealisations = 5;%12; % number of sample paths
T = 500;%1000 % end time for simulation
m=0.02;%0.01
xinitial = 0.5;%1 %initial resident trait value
% matrix to hold trait value at each timestep, for each realisation
xplot = zeros(T+1,numberofrealisations);
Nplot = zeros(T+1,numberofrealisations);
Nbplot = zeros(T+1,numberofrealisations);
xbplot = zeros(T+1,numberofrealisations);
timeplot = zeros(T+1,numberofrealisations);
for i = 1:numberofrealisations %Run numberofrealisations simulations
    x=xinitial;
    xb=xinitial; %resident of the branch
    Nr=N1(x);
    Nb=Nr;        %initially there is no branch population
    time=0;
    j=1;
    xplot(j,i)=x;       %To keep track of trait values for simulation i at "time" j
    xbplot(j,i)=xb;     %To keep track of branched trait values for simulation i at "time" j
    Nplot(j,i)=Nr;       %To keep track of population density for simulation i at "time" j
    Nbplot(j,i)=Nb;
    timeplot(j,i)=0;    %To keep track of time that trait x is obtained for simulation i
    branch = false;     %means the trait hasn't branched yet

    while time<T        %goes until specified time T
        %only runs for the trait value sufficiently far from x*
        if branch==false
            y = x+2*m*rand-m; %mutant value is resident +-random number <= m
            if f(x,y) > 0
                if f(y,x)>0
                    xb=y; %update branch value if mutally invasive
                    Nr=Nfun(x,xb);  %branch point affects both equilibrium densitities
                    Nb=Nfun(xb,x);
                    branch=true;
                else
                    x=y; %update trait value if y has positive invasion fitness
                    xb=x;
                    Nr=N1(x); %update new population
                    Nb=Nr;
                end
            end
        %This runs once we have got sufficiently close to "branching" point
        else
            if rand<=Nr/(Nr+Nb) %pick which subpopulation is mutating weighted by its frequency in the population
                y = x+2*m*rand-m;
                if f2(x,xb,y)>0
                    x=y;
                    Nr=Nfun(x,xb);
                    Nb=Nfun(xb,x);
                    %need to check mutations don't push traits outside of
                    %mutual invasibility zone
                    if Nr<=0 %branch with trait x dies, only xb remains
                        x=xb;
                        Nr=N1(x);
                        Nb=Nr;
                        branch = false;
                    elseif Nb<=0
                        xb=x;
                        Nr=N1(x);
                        Nb=Nr;
                        branch = false;
                    end
                end
            else
                yb = xb+2*m*rand-m;
                if f2(x,xb,yb)>0
                    xb=yb;
                    Nr=Nfun(x,xb);
                    Nb=Nfun(xb,x);
                    if Nr<=0 %branch with trait x dies, only xb remains
                        x=xb;
                        Nr=N1(x);
                        Nb=Nr;
                        branch = false;
                    elseif Nb<=0
                        xb=x;
                        Nr=N1(x);
                        Nb=Nr;
                        branch = false;
                    end
                end
            end
        end
        time=time+1;%update timestep
        %update matrices
        j=j+1;
        xplot(j,i)=x;
        xbplot(j,i)=xb;
        Nplot(j,i)=Nr;
        Nbplot(j,i)=Nb;
        timeplot(j,i)=time;
    end
end

%Plotting
figure;
C = orderedcolors("gem");
hold on;
%plot trait value by time for each realisation
for i=1:numberofrealisations
    h=stairs(timeplot(:,i),xplot(:,i),'Color',C(mod(i,7)+1,:));
    k=stairs(timeplot(:,i),xbplot(:,i),'Color',C(mod(i,7)+1,:));
    set(h,'Linewidth',3);
    set(k,'Linewidth',3);
end
hold on;
%plots singular strategies
hx1=yline(x0,'--',LineWidth=2);
legend(Location="southeast")
legend(hx1,sprintf('x* = x_0'))
xlabel('Time');
ylabel('Trait value');
axis([0 T 0 max(x0+1,xinitial)]);
set(gca,'linewidth',1.5);
grid on;
axis square;
box on;