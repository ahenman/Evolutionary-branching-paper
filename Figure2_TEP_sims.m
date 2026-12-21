%%Alice Henman%%
%%Evolutionary Branching paper - Figure 2 TEP and simulation%%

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
C1 = 1;
C2 = 0;
%sigma1 = 0.5; %For case I
sigma1 = 0.3; %For case II and III
sigma2 = 0.15;
x0 = 1.5;
sigma = 0.5; 
beta0 = 0;   %symmetrical
gamma = 1;
r=0.5; %growth rate
xmin=0.5;
xmax=2.5;

%% (Mexican hat) Wavelet Competition function

function alpha=alpha(x,y,sigma,beta,gamma)
    alpha = exp(sigma.^2.*beta.^2/2).* ...
(1-gamma*((x-y+sigma.^2.*beta)./sigma).^2).*exp(-(x-y+sigma.^2.*beta).^2./(2*sigma.^2));
end
%The beta parameter can add asymmetry to the competition
%but I'm just keeping it as beta=0 for now

%dalpha(x-y)/dx, dalpha(y,x,...) = dalpha(y-x)/dy = -dalpha(y-x)/dx
function dalpha=dalpha(x,y,sigma,beta,gamma)
    dalpha = exp(sigma.^2.*beta.^2/2).* ...
(-1-2*gamma+gamma*((x-y+sigma.^2.*beta)./sigma).^2).*exp(-(x-y+sigma.^2.*beta).^2./(2*sigma.^2)).*(x-y+sigma.^2.*beta)./sigma.^2;
end
%d^2alpha(x-y)/dx^2, ddalpha(y,x,...) = d^2alpha(y-x)/dy^2
function ddalpha=ddalpha(x,y,sigma,beta,gamma)
z = (x-y+sigma^2*beta);
    ddalpha = exp(sigma.^2.*beta.^2/2-z.^2./(2*sigma.^2)).* ...
(-1-2*gamma+(z./sigma).^2.*(1+5*gamma-gamma*(z./sigma).^2))./sigma.^2;
end

%% Double Gaussian Carrying capacity K(x)
%Gaussian centred on x0
function Gauss=G(sigma,x0,x)
    Gauss = exp(-(x-x0).^2./(2*sigma.^2));
end
%derivative of gaussian
function dGauss=dG(sigma,x0,x)
    dGauss = -(x-x0)./(sigma.^2).*exp(-(x-x0).^2./(2*sigma.^2));
end
%second derivative of gaussian
function ddGauss=ddG(sigma,x0,x)
    ddGauss = 1./(sigma.^2).*(-1+(x-x0).^2/(sigma.^2)).*exp(-(x-x0).^2./(2*sigma.^2));
end
%K is sum of 2 gaussians
function K=K(C1,C2,sigma1,sigma2,x0,x)
    K = C1*G(sigma1,x0,x)-C2*G(sigma2,x0,x);
end
%derivative of K (when alpha peaks at y=x, the solutions to this are x*)
function dK=dK(C1,C2,sigma1,sigma2,x0,x)
    dK = C1*dG(sigma1,x0,x)-C2*dG(sigma2,x0,x);
end

dKx = @(x) dK(C1,C2,sigma1,sigma2,x0,x);
%second derivative of K
function ddK=ddK(C1,C2,sigma1,sigma2,x0,x)
    ddK = C1*ddG(sigma1,x0,x)-C2*ddG(sigma2,x0,x);
end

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
%selection gradient for branch with resident x1
function secgrad1 = secgrad1(r,sigma,beta,gamma,C1,C2,sigma1,sigma2,x0,x1,x2)
    secgrad1 = r*(-(dalpha(0,0,sigma,beta,gamma).*N(x1,C1,C2,sigma1,sigma2,x0,sigma,beta,gamma,x2)+ ...
        dalpha(x1,x2,sigma,beta,gamma).*N(x2,C1,C2,sigma1,sigma2,x0,sigma,beta,gamma,x1))./K(C1,C2,sigma1,sigma2,x0,x1)+ ...
        dK(C1,C2,sigma1,sigma2,x0,x1).*(alpha(0,0,sigma,beta,gamma).*N(x1,C1,C2,sigma1,sigma2,x0,sigma,beta,gamma,x2)+ ...
        alpha(x1,x2,sigma,beta,gamma).*N(x2,C1,C2,sigma1,sigma2,x0,sigma,beta,gamma,x1))./K(C1,C2,sigma1,sigma2,x0,x1).^2);
end
%selection gradient for branch with resident x2
function secgrad2 = secgrad2(r,sigma,beta,gamma,C1,C2,sigma1,sigma2,x0,x1,x2)
    secgrad2 = r*(-(dalpha(x2,x1,sigma,beta,gamma).*N(x1,C1,C2,sigma1,sigma2,x0,sigma,beta,gamma,x2)+ ...
        dalpha(0,0,sigma,beta,gamma).*N(x2,C1,C2,sigma1,sigma2,x0,sigma,beta,gamma,x1))./K(C1,C2,sigma1,sigma2,x0,x2)+ ...
        dK(C1,C2,sigma1,sigma2,x0,x2).*(alpha(x2,x1,sigma,beta,gamma).*N(x1,C1,C2,sigma1,sigma2,x0,sigma,beta,gamma,x2)+ ...
        alpha(0,0,sigma,beta,gamma).*N(x2,C1,C2,sigma1,sigma2,x0,sigma,beta,gamma,x1))./K(C1,C2,sigma1,sigma2,x0,x2).^2);
end

sx1 = @(x1,x2) secgrad1(r,sigma,beta0,gamma,C1,C2,sigma1,sigma2,x0,x1,x2);
sx2 = @(x1,x2) secgrad2(r,sigma,beta0,gamma,C1,C2,sigma1,sigma2,x0,x1,x2);

%% TEP

%Invasion fitness
f = @(x,y) r*(1-alpha(y,x,sigma,beta0,gamma).*K(C1,C2,sigma1,sigma2,x0,x) ...
    ./(alpha(0,0,sigma,beta0,gamma).*K(C1,C2,sigma1,sigma2,x0,y)));
z=linspace(xmin,xmax,2000);
[X1,X2] = meshgrid(z, z);

F1 = f(X1,X2); %x1 resident, x2 mutant
F2 = f(X2,X1); %x2 resident, x1 mutant
S1 = sx1(X1,X2);
S2 = sx2(X1,X2);

F = zeros(size(X1));
F(F1>0)=1;   %fx(y)>0
F(F2>0)=2;   %fy(x)>0
F(F1>0&F2>0)=3;   %mutual invasibility
F(X1>X2)=0;       %shows upper half only
S1(X1>=X2)=0;       %shows upper half only
S2(X1>=X2)=0;       %shows upper half only

%don't care about direction outside of coexistence region
%S1(f(X1,X2)<0|f(X2,X1)<0)=0;
%S2(f(X1,X2)<0|f(X2,X1)<0)=0;
%
figure;
hold on
% TEP
contourf(X1,X2,F,'LineStyle','none');
contour(X1,X2,F,[0.5 1.5 2.5],'k','LineWidth',2); %black line for f=0
colormap([1 1 1; 0.8 0.9 0.9; 1 0.9 0.7; 0.6 0.9 0.3]); %blue for fx(y)>0, yellow for fy(x)>0, green for both
title('TEP for case I');
%colormap([1 1 1; 0.7 0.8 0.8; 1 0.8 0.5; 0.5 0.8 0.1]); %darker blue for fx(y)>0, darker yellow for fy(x)>0, darker green for both
%title('TEP for case II and III')
xlabel('$\textsf{Resident trait value}$ ($x_1$)','Interpreter','latex','FontSize',20);
ylabel('$\textsf{Resident trait value}$ ($x_2$)','Interpreter','latex','FontSize',20);
axis equal
%
%so we can have sparse arrows even if lots of data collected for accuracy
step = 80;%(stepsize of z)/25
X11= X1(1:step:end,1:step:end);
X22= X2(1:step:end,1:step:end);
S11=S1(1:step:end,1:step:end);
S22=S2(1:step:end,1:step:end);

%normalise arrow size
normy = sqrt(S11.^2+S22.^2);
normy(normy==0) = 1;
L = 0.08;
%vector field
quiver(X11,X22,S11./normy,S22./normy,0.6,"LineWidth",1,"Color","k","Alignment","center");
legend('','');
%selection gradient nullclines
contour(X1,X2,S1,[0 0],'r:','LineWidth',2,'DisplayName','s_{x_1,x_2}(x_1)=0');
contour(X1,X2,S2,[0 0],'b:','LineWidth',2,'DisplayName','s_{x_1,x_2}(x_2)=0');

legend(Location="southeast",AutoUpdate="off");
%Case I
%
plot(1.1362,1.8638,'k.',MarkerSize=25);
text(1.1362,1.8638,"C","FontSize",25,'VerticalAlignment','top',"FontWeight","bold");
%}
%Case II and III
%{
plot(1.31572944071, 1.68427055929,'k.',MarkerSize=25);
text(1.31572944071, 1.68427055929,"D","FontSize",25,'VerticalAlignment','top',"FontWeight","bold");
plot(1.49158600048, 2.32892273892,'k.',MarkerSize=25);
text(1.49158600048, 2.32892273892,"C","FontSize",25,'VerticalAlignment','top',"FontWeight","bold");
plot(0.67107726108, 1.50841399952,'k.',MarkerSize=25);
text(0.67107726108, 1.50841399952,"C","FontSize",25,'VerticalAlignment','top',"FontWeight","bold");
%}
axis equal
box on
xlim([xmin xmax]);
%}

%% Numerical Simulation (up to 2 branches)

%
numberofrealisations = 1; % number of sample paths
T = 1500;% end time for simulation
m = 0.01;
xinitial = 1; %initial resident trait value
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
    set(h,'Linewidth',5);
    set(k,'Linewidth',5);
end
hold on;
%plots singular strategies
hx1=yline(x0,'--',LineWidth=2);
legend(Location="east")
legend(hx1,sprintf('x* = x_0'))
xlabel('Mutation steps');
ylabel('Trait value');
%axis([0 T 0 max(x0+1,xinitial)]);
set(gca,'FontSize',30);
grid on;
pbaspect([3 1 1]);
box on;