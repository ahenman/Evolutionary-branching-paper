%%Alice Henman%%
%%Evolutionary Branching in Models for Symmetric Competition%%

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

C = orderedcolors("gem");

%% functions

%(Mexican hat) Wavelet Competition function
function alpha=alpha(x,y,sigma,beta,gamma)
    alpha = (1-gamma*((x-y)./sigma).^2).*exp(-(x-y).^2./(2*sigma.^2));
end

%dalpha(x-y)/dx, dalpha(y,x,...) = dalpha(y-x)/dy = -dalpha(y-x)/dx
function dalpha=dalpha(x,y,sigma,beta,gamma)
    dalpha = (-1-2*gamma+gamma*((x-y)./sigma).^2).*exp(-(x-y).^2./(2*sigma.^2)).*(x-y)./sigma.^2;
end
%d^2alpha(x-y)/dx^2, ddalpha(y,x,...) = d^2alpha(y-x)/dy^2
function ddalpha=ddalpha(x,y,sigma,beta,gamma)
z = (x-y);
    ddalpha = exp(-z.^2./(2*sigma.^2)).* ...
(-1-2*gamma+(z./sigma).^2.*(1+5*gamma-gamma*(z./sigma).^2))./sigma.^2;
end
%{
%(Mexican hat) Wavelet Competition function
function alpha=alpha(x,y,sigma,beta,gamma)
    alpha = exp(sigma.^2.*beta.^2/2).* ...
(1-gamma*((x-y+sigma.^2.*beta)./sigma).^2).*exp(-(x-y+sigma.^2.*beta).^2./(2*sigma.^2));
end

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
%}
% Bounded facilitation Competition function
function alphab=alphab(x,y,sigma,c,l)
z=x-y;
alphab = (alpha(x,y,sigma,0,1)+c./(1+z.^2./l.^2))./(1+c);
end

%dalphab(x-y)/dx, dalphab(y,x,...) = dalphab(y-x)/dy = -dalphab(y-x)/dx
function dalphab=dalphab(x,y,sigma,c,l)
z=x-y;
dalphab = (dalpha(x,y,sigma,0,1)-2*c*z./(l+z.^2./l).^2)./(1+c);
end
%d^2alpha(x-y)/dx^2, ddalpha(y,x,...) = d^2alpha(y-x)/dy^2
function ddalphab=ddalphab(x,y,sigma,c,l)
z = x-y;
ddalphab = (ddalpha(x,y,sigma,0,1)+2*c./(l+z.^2./l).^2.*(4*z.^2./(l^2+z.^2)-1))./(1+c);
end
%Pure Competition function with interior minimum
function alpha=alphac(x,y,sigma,h,L)
    z=x-y;
    alpha = (G(sigma,0,z)+h.*G(sigma,0,z-L)+h.*G(sigma,0,z+L))./(1+2*h.*G(sigma,0,L));
end

%dalpha(x-y)/dx, dalpha(y,x,...) = dalpha(y-x)/dy = -dalpha(y-x)/dx
function dalpha=dalphac(x,y,sigma,h,L)
    z=x-y;
    dalpha = -(z.*G(sigma,0,z)+h.*(z-L).*G(sigma,0,z-L)+h.*(z+L).*G(sigma,0,z+L))./(sigma.^2.*(1+2*h.*G(sigma,0,L)));
end
%d^2alpha(x-y)/dx^2, ddalpha(y,x,...) = d^2alpha(y-x)/dy^2
function ddalpha=ddalphac(x,y,sigma,h,L)
z=x-y;
    ddalpha = -alphac(x,y,sigma,h,L)./sigma.^2+(z.^2.*G(sigma,0,z)+h.*(z-L).^2.*G(sigma,0,z-L)+h.*(z+L).^2.*G(sigma,0,z+L))./(sigma.^4.*(1+2*h.*G(sigma,0,L)));
end

%Gaussian centred on x0
function Gauss=G(sigma,x0,x)
    Gauss = exp(-(x-x0).^2./(2*sigma^2));
end
%derivative of gaussian
function dGauss=dG(sigma,x0,x)
    dGauss = -(x-x0)./(sigma^2).*exp(-(x-x0).^2./(2*sigma^2));
end
%second derivative of gaussian
function ddGauss=ddG(sigma,x0,x)
    ddGauss = 1/(sigma^2)*(-1+(x-x0).^2/(sigma^2)).*exp(-(x-x0).^2./(2*sigma^2));
end
%K is sum of 2 gaussians
function K=K(C1,C2,sigma1,sigma2,x0,x)
    K = C1*G(sigma1,x0,x)-C2*G(sigma2,x0,x);
end
%derivative of K (when alpha peaks at y=x, the solutions to this are x*)
function dK=dK(C1,C2,sigma1,sigma2,x0,x)
    dK = C1*dG(sigma1,x0,x)-C2*dG(sigma2,x0,x);
end

%second derivative of K
function ddK=ddK(C1,C2,sigma1,sigma2,x0,x)
    ddK = C1*ddG(sigma1,x0,x)-C2*ddG(sigma2,x0,x);
end

%% Parameters
C1 = 1;%2.5;%5*rand;
C2 = 0;%2;%C1*rand;
rho=0.5;
%1.5,1.75,2,0.7,0.5
sigma = sqrt(rho)*0.5;%sqrt(1.5/4.5);%A=(1+2gamma)/sigma^2=4.5>4
sigma1 = 0.5;%sqrt(0.27/(1+2gamma))%sqrt(0.5/(1+2gamma))
sigma2 = 0.35;%sigma1*sqrt(C2/C1)*rand; % condition for there to be 2 humps
x0 = 1.5;%10;%1+5*rand;
beta=0;
gamma=0.6;
%0.1,0.4,0.75,0.2,0.6
r=0.5;
m=0.01; %max size of mutation
epsM = 1e-6; %fraction of population that mutates
xinitial=1; %initial resident trait value
xmin=0;
xmax=3;
%alphab
c=0.5;
l=max(1,sqrt(2*c*sigma^2/(3*(1+c))+0.1)) %needs l^2>2*c*sigma^2/(3*(1+c))
sigmab = sqrt(3*l^2*sigma^2/((1+2*gamma)*l^2*(1+c)-2*c*sigma^2));
%l=sqrt(2*c*sigma^2*sigmab^2/(sigmab^2*(1+2*gamma)*(1+c)-3*sigma^2));
%c=(3*sigma^2*l^2-sigmab^2*l^2*(1+2*gamma)/(sigmab^2*l^2*(1+2*gamma)-2*sigma^2*sigmab^2)
%alphac
h=0.5;
p=4;
sigmac=sqrt(sigma^2*(1-2*h*p^2*exp(-p^2/2)/(1+2*h*exp(-p^2/2)))/(1+2*gamma));
L=p*sigmac;

alphchoice = 1;%0 for MH, 1 for bounded, 2 for pure competition
T = 1e4; % end time for simulation


alphabfun = @(u) alphab(u,0,sigmab,c,l);
dalphabfun = @(u) dalphab(u,0,sigmab,c,l);

alphacfun = @(u) alphac(u,0,sigmac,h,L);
dalphacfun = @(u) dalphac(u,0,sigmac,h,L);

%% Equilibria
%equilibrium for 2 residents 
%The equilibrium pop density of resident with trait x1, swap x1 and x2 to
%get pop dens of resident with trait x2
function N = N(x1,C1,C2,sigma1,sigma2,x0,sigma,beta,gamma,x2)
    N = (K(C1,C2,sigma1,sigma2,x0,x1).*alpha(0,0,sigma,beta,gamma)- ...
        K(C1,C2,sigma1,sigma2,x0,x2).*alpha(x1,x2,sigma,beta,gamma))./( ...
        alpha(0,0,sigma,beta,gamma).^2-alpha(x1,x2,sigma,beta,gamma).*alpha(x2,x1,sigma,beta,gamma));
end

%popdens vector for n traits, traits must be a column vector [x1;x2;...;xn]
function Nn = Nn(traits,C1,C2,sigma1,sigma2,x0,sigma,beta,gamma)

    A = alpha(traits,traits.',sigma,beta,gamma);%vector Aij=alpha(xi-xj)
    Kvec = K(C1,C2,sigma1,sigma2,x0,traits);
    Kvec = Kvec(:);%turns Kvec into column vector

    Nn = A\Kvec; %finds vector N=[N1;N2;...Nn] by solving K=AN
    if ~all(isfinite(Nn)) %A singular to working precision (e.g. a tight cluster of branches)
        Nn = lsqminnorm(A,Kvec); %smallest solution of A*N=K, shares density within the cluster
    end
end
function Nn = Nnb(traits,C1,C2,sigma1,sigma2,x0,sigma,c,l)

A = alphab(traits,traits.',sigma,c,l);%vector Aij=alpha(xi-xj)
Kvec = K(C1,C2,sigma1,sigma2,x0,traits);
Kvec = Kvec(:);%turns Kvec into column vector

Nn = A\Kvec; %finds vector N=[N1;N2;...Nn] by solving K=AN
if ~all(isfinite(Nn)) %A singular to working precision (e.g. a tight cluster of branches)
    Nn = lsqminnorm(A,Kvec); %smallest solution of A*N=K, shares density within the cluster
end
end
function Nn = Nnc(traits,C1,C2,sigma1,sigma2,x0,sigma,h,L)

A = alphac(traits,traits.',sigma,h,L);%vector Aij=alpha(xi-xj)
Kvec = K(C1,C2,sigma1,sigma2,x0,traits);
Kvec = Kvec(:);%turns Kvec into column vector

Nn = A\Kvec; %finds vector N=[N1;N2;...Nn] by solving K=AN
if ~all(isfinite(Nn)) %A singular to working precision (e.g. a tight cluster of branches)
    Nn = lsqminnorm(A,Kvec); %smallest solution of A*N=K, shares density within the cluster
end
end

%this method ensures the branch removed was the correct choice
%(one negative N means the eqm system is wrong not just that it should be removed)
function [Nnew,traits] = Npos(Nnew,traits,C1,C2,sigma1,sigma2,x0,sigma,beta,gamma,fn)
    removed = []; %traits of branches removed this step
    for pass = 1:50 %cap on passes, in case near-twins flip back and forth
        while any(Nnew<=0) %checks if any branches died
            [~,w] = min(Nnew);              %remove only the most negative branch,
            removed = [removed; traits(w)]; %others may survive once it's gone
            traits(w) = [];
            Nnew = Nn(traits,C1,C2,sigma1,sigma2,x0,sigma,beta,gamma);%find new densities
        end
        if isempty(removed), break; end
        fitBack = arrayfun(@(z) fn(Nnew,z,traits), removed); %could a removed branch grow back?
        [fbest,w] = max(fitBack);
        if fbest <= 1e-6, break; end        %no (ignoring rounding-level twin cases)
        traits = [traits; removed(w)];      %yes: put it back and re-solve
        removed(w) = [];
        Nnew = Nn(traits,C1,C2,sigma1,sigma2,x0,sigma,beta,gamma);
    end
    while any(Nnew<=0) %checks if any branches died
        [~,w] = min(Nnew);              %remove only the most negative branch,
        traits(w) = [];
        Nnew = Nn(traits,C1,C2,sigma1,sigma2,x0,sigma,beta,gamma);%find new densities
    end
end
function [Nnew,traits] = Nbpos(Nnew,traits,C1,C2,sigma1,sigma2,x0,sigma,c,l,fn)
removed = []; %traits of branches removed this step
for pass = 1:50 %cap on passes, in case near-twins flip back and forth
    while any(Nnew<=0) %checks if any branches died
        [~,w] = min(Nnew);              %remove only the most negative branch,
        removed = [removed; traits(w)]; %others may survive once it's gone
        traits(w) = [];
        Nnew = Nnb(traits,C1,C2,sigma1,sigma2,x0,sigma,c,l);%find new densities
    end
    if isempty(removed), break; end
    fitBack = arrayfun(@(z) fn(Nnew,z,traits), removed); %could a removed branch grow back?
    [fbest,w] = max(fitBack);
    if fbest <= 1e-6, break; end        %no (ignoring rounding-level twin cases)
    traits = [traits; removed(w)];      %yes: put it back and re-solve
    removed(w) = [];
    Nnew = Nnb(traits,C1,C2,sigma1,sigma2,x0,sigma,c,l);
end
while any(Nnew<=0) %checks if any branches died
    [~,w] = min(Nnew);              %remove only the most negative branch,
    traits(w) = [];
    Nnew = Nnb(traits,C1,C2,sigma1,sigma2,x0,sigma,c,l);%find new densities
end
end
function [Nnew,traits] = Ncpos(Nnew,traits,C1,C2,sigma1,sigma2,x0,sigma,h,L,fn)
removed = []; %traits of branches removed this step
for pass = 1:50 %cap on passes, in case near-twins flip back and forth
    while any(Nnew<=0) %checks if any branches died
        [~,w] = min(Nnew);              %remove only the most negative branch,
        removed = [removed; traits(w)]; %others may survive once it's gone
        traits(w) = [];
        Nnew = Nnc(traits,C1,C2,sigma1,sigma2,x0,sigma,h,L);%find new densities
    end
    if isempty(removed), break; end
    fitBack = arrayfun(@(z) fn(Nnew,z,traits), removed); %could a removed branch grow back?
    [fbest,w] = max(fitBack);
    if fbest <= 1e-6, break; end        %no (ignoring rounding-level twin cases)
    traits = [traits; removed(w)];      %yes: put it back and re-solve
    removed(w) = [];
    Nnew = Nnc(traits,C1,C2,sigma1,sigma2,x0,sigma,h,L);
end
while any(Nnew<=0) %checks if any branches died
    [~,w] = min(Nnew);              %remove only the most negative branch,
    traits(w) = [];
    Nnew = Nnc(traits,C1,C2,sigma1,sigma2,x0,sigma,h,L);%find new densities
end
end
%% Invasion fitness

%fitness for 2 residents
function fit12 =fit12(r,sigma,beta,gamma,C1,C2,sigma1,sigma2,x0,y,x1,x2)
    fit12 = r*(1-(alpha(y,x1,sigma,beta,gamma).*N(x1,C1,C2,sigma1,sigma2,x0,sigma,beta,gamma,x2)+ ...
        alpha(y,x2,sigma,beta,gamma).*N(x2,C1,C2,sigma1,sigma2,x0,sigma,beta,gamma,x1))./K(C1,C2,sigma1,sigma2,x0,y));
end

% fitness for n residents
function fitn=fitn(r,sigma,beta,gamma,C1,C2,sigma1,sigma2,x0,Nvec,y,traits)
    A = alpha(y,traits,sigma,beta,gamma);
    Ky = K(C1,C2,sigma1,sigma2,x0,y);
    fitn = r*(1-sum(A.*Nvec)./Ky);
end
function fitn=fitnb(r,sigma,c,l,C1,C2,sigma1,sigma2,x0,Nvec,y,traits)
A = alphab(y,traits,sigma,c,l);
Ky = K(C1,C2,sigma1,sigma2,x0,y);
fitn = r*(1-sum(A.*Nvec)./Ky);
end
function fitn=fitnc(r,sigma,h,L,C1,C2,sigma1,sigma2,x0,Nvec,y,traits)
A = alphac(y,traits,sigma,h,L);
Ky = K(C1,C2,sigma1,sigma2,x0,y);
fitn = r*(1-sum(A.*Nvec)./Ky);
end
%produces a vector of the values of fyy*K(x) at each branch value
function fityyn = fityyn(r,sigma,beta,gamma,C1,C2,sigma1,sigma2,x0,Nvec,traits)
    ddA = ddalpha(traits,traits.',sigma,beta,gamma);
    ddKx = ddK(C1,C2,sigma1,sigma2,x0,traits);
    Kx = K(C1,C2,sigma1,sigma2,x0,traits);
    fityyn = r*(ddKx-ddA*Nvec);
end

%% Selection gradient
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

%Evolutionary singular strategies
x1=x0;
%x2=x0+sqrt(2*sigma1^2*sigma2^2*log(C1*sigma2^2/(C2*sigma1^2))/(sigma2^2-sigma1^2));
%x3=x0-sqrt(2*sigma1^2*sigma2^2*log(C1*sigma2^2/(C2*sigma1^2))/(sigma2^2-sigma1^2));

%produces a vector of the values of s(x) at each branch value, using observed N
function secgradn = secgradn(r,sigma,beta,gamma,C1,C2,sigma1,sigma2,x0,Nvec,traits)
    dKx = dK(C1,C2,sigma1,sigma2,x0,traits);
    dA = dalpha(traits,traits.',sigma,beta,gamma);
    secgradn = r*(dKx - dA*Nvec);
end

%produces a vector of the values of s(x) at each branch value, calculating N
function sxn_fun = sxn_fun(X, r, sigma, beta, gamma, C1, C2, sigma1,sigma2, x0)
    X  = X(:);
    A  = alpha(X,X.',sigma,beta,gamma);
    dA = dalpha(X,X.',sigma,beta,gamma);
    Kx = K(C1,C2,sigma1,sigma2,x0,X);
    dKx = dK(C1,C2,sigma1,sigma2,x0,X);
    Nn = A\Kx; %finds vector N=[N1;N2;...Nn] by solving K=AN
    if ~all(isfinite(Nn)) %A singular to working precision (e.g. a tight cluster of branches)
        Nn = lsqminnorm(A,Kx); %smallest solution of A*N=K, shares density within the cluster
    end
    sxn_fun  = r*(dKx - dA*Nn);        % = K .* s(x)
end

if alphchoice == 0
    f = @(x,y) r*(1-alpha(y,x,sigma,beta,gamma).*K(C1,C2,sigma1,sigma2,x0,x) ...
        ./(alpha(0,0,sigma,beta,gamma).*K(C1,C2,sigma1,sigma2,x0,y)));
    N1 = @(x) K(C1,C2,sigma1,sigma2,x0,x)/alpha(0,0,sigma,beta,gamma); %1 resident equilibrium
    Nfun = @(x,xb) N(x,C1,C2,sigma1,sigma2,x0,sigma,beta,gamma,xb);
    f2 = @(x1,x2,y) fit12(r,sigma,beta,gamma,C1,C2,sigma1,sigma2,x0,y,x1,x2);
    fn = @(Nvec,y,traits) fitn(r,sigma,beta,gamma,C1,C2,sigma1,sigma2,x0,Nvec,y,traits);
    sx1 = @(x1,x2) secgrad1(r,sigma,beta,gamma,C1,C2,sigma1,sigma2,x0,x1,x2);
    sx2 = @(x1,x2) secgrad2(r,sigma,beta,gamma,C1,C2,sigma1,sigma2,x0,x1,x2);
elseif alphchoice ==1
    f = @(x,y) r*(1-alphab(y,x,sigmab,c,l).*K(C1,C2,sigma1,sigma2,x0,x) ...
        ./(alphab(0,0,sigmab,c,l).*K(C1,C2,sigma1,sigma2,x0,y)));
    N1 = @(x) K(C1,C2,sigma1,sigma2,x0,x)/alphab(0,0,sigmab,c,l); %1 resident equilibrium
    fn = @(Nvec,y,traits) fitnb(r,sigmab,c,l,C1,C2,sigma1,sigma2,x0,Nvec,y,traits);
    u0=roots(chebfun(alphabfun,[1e-6 10]))%range between which there is facilitation
    u1=roots(chebfun(dalphabfun,u0.'))%point where the facilitation is a minimum
elseif alphchoice ==2
    f = @(x,y) r*(1-alphac(y,x,sigmac,h,L).*K(C1,C2,sigma1,sigma2,x0,x) ...
        ./(alphac(0,0,sigmac,h,L).*K(C1,C2,sigma1,sigma2,x0,y)));
    N1 = @(x) K(C1,C2,sigma1,sigma2,x0,x)/alphac(0,0,sigmac,h,L); %1 resident equilibrium
    fn = @(Nvec,y,traits) fitnc(r,sigmac,h,L,C1,C2,sigma1,sigma2,x0,Nvec,y,traits);
    u1=roots(chebfun(dalphacfun,[1e-6 10]))%point where the facilitation is an interior minimum
end
%% Numerical Simulation (up to 2 branches)

%{
numberofrealisations = 5;%12; % number of sample paths
T = 500; % end time for simulation
m=0.02;
xinitial = 0.5; %initial resident trait value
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
                    %mutualinvasibility zone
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
%{
%green colour theme for poster
C=[0.757 0.820 0.122
    0.596 0.788 0.169
    0.431 0.753 0.027
    0.318 0.694 0.020
    0.204 0.635 0.012
    0.224 0.580 0.027
    0.239 0.525 0.043
    0.122 0.455 0.051
    0.000 0.380 0.055];
%}
hold on;
%plot trait value by time for each realisation
for i=1:numberofrealisations
    h=stairs(timeplot(:,i),xplot(:,i),'Color',C(mod(i,7)+1,:));
    k=stairs(timeplot(:,i),xbplot(:,i),'Color',C(mod(i,7)+1,:));
    set(h,'Linewidth',3);
    set(k,'Linewidth',3);
end
%mean(mean(abs(xplot(end-200:end,:)-xbplot(end-200:end,:)))) %finds mean separation between branches
hold on;
%plots singular strategies
hx1=yline(x1,'--',LineWidth=2);
%hx2=plot([0,T],x2*ones(1,2),'r-.',LineWidth=2);
%hx3=plot([0,T],x3*ones(1,2),'b--',LineWidth=2);
legend(Location="southeast")
%legend([hx2 hx1 hx3], {sprintf('x_0+x_1 = %.2f', x2), sprintf('x_0 = %.2f', x1), sprintf('x_0-x_1 = %.2f', x3)});
%legend([hx1 hx3], {sprintf('x_0   = Repeller'), sprintf('x_0-x_1 = Branch point')});
%legend(hx1,sprintf('x* = %.2f', x1))
legend(hx1,sprintf('x* = x_0'))
xlabel('Time');
ylabel('Trait value');
axis([0 T 0 max(x0+1,xinitial)]);
set(gca,'linewidth',1.5);
grid on;
axis square;
box on;

%pop dens
%{
figure;
Cb = orderedcolors("glow");
hold on;
%plots population density of each branch over time
for i=1:numberofrealisations
    h=stairs(timeplot(:,i),Nplot(:,i),'Color',C(mod(i,7)+1,:));
    k=stairs(timeplot(:,i),Nbplot(:,i),'Color',Cb(mod(i,7)+1,:));
    set(h,'Linewidth',2);
    set(k,'Linewidth',2);
end
hold on;
xlabel('Time','FontSize',25);
ylabel('Population Density','FontSize',25);
set(gca,'linewidth',1.5);
set(gca,'FontSize',20);
grid on;
axis square;
%}
%total pop dens
%{
figure;
hold on;
%plots population density of each branch over time
for i=1:numberofrealisations
    h=stairs(timeplot(:,i),Nplot(:,i)+Nbplot(:,i),'Color',C(mod(i,7)+1,:));
    set(h,'Linewidth',2);
end
hold on;
xlabel('Time','FontSize',25);
ylabel('Population Density','FontSize',25);
set(gca,'linewidth',1.5);
set(gca,'FontSize',20);
grid on;
axis square;
%}
%trait evolution on a TEP
%{
z=linspace(xmin,xmax,2000);
[X1,X2] = meshgrid(z, z);

F1 = f(X1,X2); %x1 resident, x2 mutant
F2 = f(X2,X1); %x2 resident, x1 mutant
S1 = sx1(X1,X2);
S2 = sx2(X1,X2);
%selection gradient
sx = @(x) r*(-dalpha(0,0,sigma,beta,gamma)./alpha(0,0,sigma,beta,gamma)+dK(C1,C2,sigma1,sigma2,x0,x) ...
    ./K(C1,C2,sigma1,sigma2,x0,x));
xstar=roots(chebfun(sx,[1e-6 5])); %singular strategies

F = zeros(size(X1));
F(F1>0)=1;   %fx(y)>0
F(F2>0)=2;   %fy(x)>0
F(F1>0&F2>0)=3;   %mutual invasibility

%don't care about direction outside of coexistence region
%S1(f(X1,X2)<0|f(X2,X1)<0)=0;
%S2(f(X1,X2)<0|f(X2,X1)<0)=0;

figure;
hold on
% TEP
contourf(X1,X2,F,'LineStyle','none');
contour(X1,X2,F,[0.5 1.5 2.5],'k','LineWidth',2); %black line for f=0
colormap([1 1 1; 0.8 0.9 0.9; 1 0.9 0.7; 0.6 0.9 0.3]); %blue for fx(y)>0, yellow for fy(x)>0, green for both
xlabel('$\textsf{Resident trait value}$ ($x_1$)','Interpreter','latex','FontSize',20);
ylabel('$\textsf{Resident trait value}$ ($x_2$)','Interpreter','latex','FontSize',20);
axis equal
%selection gradient nullclines
contour(X1,X2,S1,[0 0],'r:','LineWidth',2,'DisplayName','s_{x_1,x_2}(x_1)=0');
contour(X1,X2,S2,[0 0],'b:','LineWidth',2,'DisplayName','s_{x_1,x_2}(x_2)=0');
%singular strategies
xline(xstar(1),'LineStyle','--','LineWidth',1.5,'Color',C(3,:),'DisplayName',['B1=',num2str(xstar(1),3)])
%xline(xstar(2),'LineStyle','--','LineWidth',1.5,'Color',C(2,:),'DisplayName',['D=',num2str(xstar(2),3)])
xline(xstar(end),'LineStyle','--','LineWidth',1.5,'Color',C(1,:),'DisplayName',['B2=',num2str(xstar(end),3)])

hold on;
%plots population density of each branch over time
for i=1:numberofrealisations
    h=stairs(xplot(:,i),xbplot(:,i),'Color',C(mod(i,7)+1,:));
    set(h,'Linewidth',2);
end
hold on;

legend("off");
axis equal
box on
%}
%}
%% Numerical Simulation (up to n branches)
%
numberofrealisations = 1; % number of sample paths
% matrix to hold trait values at each timestep, for each realisation for
% each branch
traitHistories = cell(numberofrealisations,1);%starts  with 1 for 1 branch
densityHistories = cell(numberofrealisations,1);
timeHistories = cell(numberofrealisations,1);
warning('off','MATLAB:nearlySingularMatrix');%to stop flooding command window
warning('off','MATLAB:singularMatrix');
numberofpoints = min(T,3e3);%5;%
stride = max(1,floor((T+1)/numberofpoints)); %plot at most ~50000 time points
numberofrows = floor(T/stride) + 1;
%{
for i = 1:numberofrealisations %Run numberofrealisations simulations
    traits=xinitial; %vector column of all current traits
    Nlist=N1(xinitial); %vector column of all current densities
    Nnew=Nlist; %initial density
    time=0;
    j=1;
    branch = 1; %initially 1 branch only
    
    %list of all traits and densities for all time
    xplot = nan(numberofrows,1); %xplot(1,1)=trait value of branch 1 at time 0
    Nplot = nan(numberofrows,1); %Nplot(T,5)=trait value of branch 5 at time T-1
    %keeps track of time each trait/density held at
    timeplot = nan(numberofrows,1);

    xplot(j,1)=traits;       %To keep track of trait values at "time" j
    Nplot(j,1)=Nlist;       %To keep track of population densities at "time" j
    timeplot(j)=time;    %To keep track of time that trait x is obtained
    
    while time<T        %goes until specified time T
        %only runs for the trait value sufficiently far from x*
        k = find(rand<=cumsum(Nlist./sum(Nlist)),1);%adds each density to fraction until it passes rand, this is the branch that mutates
        x=traits(k);
        y = x+m*(2*rand-1);
        if fn(Nlist,y,traits)>0 %if y has a positive invasion fitness in environment of residents
            swappedtrait = traits;
            swappedtrait(k) = y; %replaces x with y
            Nswapped = Nn(swappedtrait,C1,C2,sigma1,sigma2,x0,sigma,beta,gamma);
            %find what actually survives if y replaces x
            [Nswapped,swappedtrait]=Npos(Nswapped,swappedtrait,C1,C2,sigma1,sigma2,x0,sigma,beta,gamma,fn);
            if fn(Nswapped,x,swappedtrait)>0 %if x has +ve f when mutant is resident
                %we have mutual invasibility, add y to list of branches
                traits = [traits;y];
                Nnew = Nn(traits,C1,C2,sigma1,sigma2,x0,sigma,beta,gamma);%find new densities
                [Nnew,traits]=Npos(Nnew,traits,C1,C2,sigma1,sigma2,x0,sigma,beta,gamma,fn);
                branch = numel(traits);
                if branch > size(xplot,2) %only add a column if needed, don't wipe an existing one
                    xplot(:,branch)=nan;
                    Nplot(:,branch)=nan;
                end
            else %not mutual invasibility
                traits = swappedtrait;%y replaces x
                Nnew=Nswapped;
            end
        %else x doesn't change
        end
        Nlist = Nnew;
        time=time+1;%update timestep
        if mod(time,500000)==0, fprintf('\n %.3f',100*time/T); end %progress every 5000 steps
        %update matrices (reduces points being stored)
        if mod(time,stride)==0
            j=j+1;
            xplot(j,:)=nan;
            Nplot(j,:)=nan;
            branch=numel(traits);
            for b=1:branch
                xplot(j,b)=traits(b);
                Nplot(j,b) = Nlist(b);
            end
            timeplot(j)=time;
        end
        
    end
    traitHistories{i} = xplot(1:j,:);
    densityHistories{i} = Nplot(1:j,:);
    timeHistories{i} = timeplot(1:j);
end
%}
for i = 1:numberofrealisations %Run numberofrealisations simulations
    traits=xinitial; %vector column of all current traits
    Nlist=N1(xinitial); %vector column of all current densities
    Nnew=Nlist; %initial density
    time=0;
    j=1;
    branch = 1; %initially 1 branch only
    
    %list of all traits and densities for all time
    xplot = nan(numberofrows,1); %xplot(1,1)=trait value of branch 1 at time 0
    Nplot = nan(numberofrows,1); %Nplot(T,5)=trait value of branch 5 at time T-1
    %keeps track of time each trait/density held at
    timeplot = nan(numberofrows,1);

    xplot(j,1)=traits;       %To keep track of trait values at "time" j
    Nplot(j,1)=Nlist;       %To keep track of population densities at "time" j
    timeplot(j)=time;    %To keep track of time that trait x is obtained
    
    while time<T        %goes until specified time T
        %only runs for the trait value sufficiently far from x*
        k = find(rand<=cumsum(Nlist./sum(Nlist)),1);%adds each density to fraction until it passes rand, this is the branch that mutates
        x=traits(k);
        y = x+m*(2*rand-1);
        if fn(Nlist,y,traits)>0
            traits = [traits;y];
            if alphchoice == 0
                Nnew = Nn(traits,C1,C2,sigma1,sigma2,x0,sigma,beta,gamma);%find new densities
                [Nnew,traits]=Npos(Nnew,traits,C1,C2,sigma1,sigma2,x0,sigma,beta,gamma,fn);
            elseif alphchoice ==1
                Nnew = Nnb(traits,C1,C2,sigma1,sigma2,x0,sigmab,c,l);%find new densities
                [Nnew,traits]=Nbpos(Nnew,traits,C1,C2,sigma1,sigma2,x0,sigmab,c,l,fn);
            elseif alphchoice ==2
                Nnew = Nnc(traits,C1,C2,sigma1,sigma2,x0,sigmac,h,L);%find new densities
                [Nnew,traits]=Ncpos(Nnew,traits,C1,C2,sigma1,sigma2,x0,sigmac,h,L,fn);
            end
            branch = numel(traits);
            if branch > size(xplot,2) %only add a column if needed, don't wipe an existing one
                xplot(:,branch)=nan;
                Nplot(:,branch)=nan;
            end
            Nlist = Nnew;
        end
        time=time+1;%update timestep
        if mod(time,500000)==0, fprintf('\n %.3f',100*time/T); end %progress every 5000 steps
        %update matrices (reduces points being stored)
        if mod(time,stride)==0
            j=j+1;
            xplot(j,:)=nan;
            Nplot(j,:)=nan;
            branch=numel(traits);
            for b=1:branch
                xplot(j,b)=traits(b);
                Nplot(j,b) = Nlist(b);
            end
            timeplot(j)=time;
        end
        
    end
    traitHistories{i} = xplot(1:j,:);
    densityHistories{i} = Nplot(1:j,:);
    timeHistories{i} = timeplot(1:j);
end
%}
%Plotting

tol=0.01;
%merges traits closer than tol into one: density = sum, trait = density-weighted mean
function [xc,Nc] = mergeClose(x,N,tol)
    [x,o] = sort(x(:)); N = N(o); N = N(:);
    edges = [0; find(diff(x) > tol); numel(x)]; %a gap bigger than tol starts a new cluster
    nc = numel(edges)-1;
    xc = zeros(nc,1); Nc = zeros(nc,1);
    for k = 1:nc
        idx = edges(k)+1:edges(k+1);
        Nc(k) = sum(N(idx));
        xc(k) = sum(x(idx).*N(idx))/Nc(k);
    end
end

figure;
hold on;
cmap=jet;
%plot trait value by time for each branch
%
for i=1:numberofrealisations
    X = traitHistories{i}; Nh = densityHistories{i}; t = timeHistories{i};
    tp = nan(numel(X),1); xp = tp; np = tp; c = 0; %preallocated, filled row by row
    for j = 1:size(X,1)
        keep = ~isnan(X(j,:));
        if isnan(t(j)) || ~any(keep), continue, end
        [xc,Nc] = mergeClose(X(j,keep),Nh(j,keep),tol);
        n = numel(xc);
        tp(c+1:c+n) = t(j); xp(c+1:c+n) = xc; np(c+1:c+n) = Nc; c = c+n;
    end
    scatter(tp(1:c),xp(1:c),25,log10(np(1:c)),"filled");
    %scatter(tp(1:c),xp(1:c),4,log10(np(1:c)./K(C1,C2,sigma1,sigma2,x0,xp(1:c))),"filled");
end
colormap("turbo");
cb=colorbar;
cb.Label.String = "log_{10}(Density)";
%cb.Label.String = "log(Density/K)";
%
%{
for i=1:numberofrealisations
    traitHistory = traitHistories{i};
    timeHistory = timeHistories{i};
    densityHistory = densityHistories{i};
    colour = C(mod(i,size(C,1))+1,:);
    tt = repmat(timeHistory,1,size(traitHistory,2)); %matching time for every branch column
    plot(tt(:),traitHistory(:),'.','Color',colour,'MarkerSize',4); %one object for all branches
end
%}
%plots singular strategies
hx1=yline(x0,'--',LineWidth=2);
%legend(Location="northwest")
%legend(hx1,sprintf('x* = x_0'))
xlabel('Time');
ylabel('Trait value');
xlim([0 T]);
%axis([0 T 0 max(x0+1,xinitial)]);
grid on;
axis square;

figure;
hold on;
for i=1:numberofrealisations
    X = traitHistories{i}; Nh = densityHistories{i}; t = timeHistories{i};
    totalN = nan(size(t));
    for j = 1:size(X,1)
        keep = ~isnan(X(j,:));
        if isnan(t(j)) || ~any(keep), continue, end
        [xc,Nc] = mergeClose(X(j,keep),Nh(j,keep),tol);
        totalN(j)=sum(Nc);
    end
    plot(t,totalN,'LineWidth',2)
end
xlabel('Time');
ylabel('Total population density');
grid on;
axis square;

%show value of s(x) and final derivative of each branch
%{
keep=~isnan(X(end,:));
finalx=X(end,keep);
finalN=Nh(end,keep);
[finalx,o] = sort(finalx(:))
finalN = finalN(o);
finalN = finalN(:);
secgradn(r,sigma,beta,gamma,C1,C2,sigma1,sigma2,x0,finalN,finalx)
fityyn(r,sigma,beta,gamma,C1,C2,sigma1,sigma2,x0,finalN,finalx)

[finalx,finalN] = mergeClose(finalx,finalN,tol);
finalx
secgradn(r,sigma,beta,gamma,C1,C2,sigma1,sigma2,x0,finalN,finalx)
fityyn(r,sigma,beta,gamma,C1,C2,sigma1,sigma2,x0,finalN,finalx)

opts = optimset('Display','off', 'TolX',1e-12, 'TolFun',1e-12, 'MaxIter',20000, 'MaxFunEvals',100000);
sx = @(X) sxn_fun(X, r, sigma, beta, gamma, C1, C2, sigma1,sigma2, x0);
S=fsolve(sx,finalx,opts)
secgradn(r,sigma,beta,gamma,C1,C2,sigma1,sigma2,x0,finalN,finalx)
fityyn(r,sigma,beta,gamma,C1,C2,sigma1,sigma2,x0,finalN,finalx)
%}
%}
%% N/K by xi
%{
figure;
hold on;
%k=11000;%170,350,600,2000,3000,4000,5000
for i=1:numberofrealisations
    traitHistory=traitHistories{i};
    densityHistory=densityHistories{i};
    keep=~isnan(traitHistory(end,:));
    finalx=traitHistory(end,keep);
    %finalsep=diff(sort(finalx));
    %finalsep=finalsep(finalsep>0.1);
    %mean(finalsep)
    %range(finalsep)
    finalN=densityHistory(end,keep);
    stem(finalx,finalN./K(C1,C2,sigma1,sigma2,x0,finalx),'filled','LineWidth',1.5);
end
xlabel("Final trait values of each branch (x_i)","Interpreter","tex");
ylabel("Relative density (N(x_i,t)/K(x_i))","Interpreter","tex");
%}
%% Neff by xi
%{
function Neff = Neff(allx,allN,sigma,beta,gamma)
    Neff=nan(size(allx));
    for i=1:numel(allx)
        Neff(i)=sum(alpha(allx(i),allx,sigma,beta,gamma).*allN)-alpha(0,0,sigma,beta,gamma).*allN(i);
    end
end
figure;
hold on;
for i=1:numberofrealisations
    traitHistory=traitHistories{i};
    densityHistory=densityHistories{i};
    keep=~isnan(traitHistory(k,:));
    finalx=traitHistory(k,keep);
    finalN=densityHistory(k,keep);
    stem(finalx,Neff(finalx,finalN,sigma,beta,gamma),'filled','LineWidth',1.5);
end
xlabel("Final trait values of each branch (x_i)","Interpreter","tex");
ylabel("Effective density (N_{eff}(x_i, t))","Interpreter","tex");
%}
%% histogram for branch separation
%
allsep=[];
for i=1:numberofrealisations
    traitHistory = traitHistories{i};
    keep=~isnan(traitHistory(end,:));
    finalx=traitHistory(end,keep);%final trait values
    sep = diff(sort(finalx));
    allsep = [allsep,sep];
end
figure;
histogram(allsep,"BinWidth",0.01);
if alphchoice == 0
    xline(sigma/sqrt(gamma),'--','α=0');
    xline(sigma*sqrt(1/gamma+2),'r--',"α<0, α'=0");
elseif alphchoice ==1
    xline(u0(1),'--','α=0');
    xline(u0(2),'--','α=0');
    xline(u1(1),'r--',"α'=0 (min)");
elseif alphchoice ==2
    xline(u1(1),'r--',"α'=0 (min)");
end
xlabel("Branch separation")
ylabel("Number")

%}
%% ODE N sim (very slow)

%{
% PARAMETERS FOR THE SIMULATION

numberofrealisations = 1;
T = 500;                % total evolutionary time
TecoStart = 100;          % initial ecological integration time
tolEco = 1e-10;           % tolerance for ecological equilibrium
maxEcoExtensions = 10;   % maximum times to extend ecological integration
extinctionTol = 1e-8;     % density below this is treated as extinct

% ODE OPTIONS
% AbsTol is made much smaller than the initial mutant density
odeOptionsBase = odeset( ...
    'RelTol',1e-9, ...
    'AbsTol',1e-12);
% STORAGE FOR ALL REALISATIONS
traitHistories = cell(numberofrealisations,1);
densityHistories = cell(numberofrealisations,1);
timeHistories = cell(numberofrealisations,1);
finalTraitValues = cell(numberofrealisations,1);
finalDensityValues = cell(numberofrealisations,1);

% RUN ALL REALISATIONS
for realisation = 1:numberofrealisations
    % INITIAL POPULATION
    % Start with one resident
    traits = xinitial;

    % Start the ecological dynamics from a positive density.
    % It does not have to be the exact equilibrium because ode45 will
    % relax the population to equilibrium.
    initialDensity = K(C1,C2,sigma1,sigma2,x0,xinitial);
    initialDensities = initialDensity;

    % Find the actual ecological equilibrium using ode45
    densities = getEquilibriumDensities( ...
        traits,...
        initialDensities,...
        C1,C2,sigma1,sigma2,x0,sigma,beta,gamma,r,...
        TecoStart,tolEco,maxEcoExtensions,odeOptionsBase);

    % HISTORY ARRAYS
    % Maximum possible number of evolutionary time steps
    maxSteps = ceil(T) + 1;
    % Start with one column because initially there is one branch.
    % New columns are automatically added when new branches appear.
    traitHistory = nan(maxSteps,1);
    densityHistory = nan(maxSteps,1);
    timeHistory = nan(maxSteps,1);

    % RECORD INITIAL STATE
    step = 1;
    time = 0;
    traitHistory(step,1) = traits;
    densityHistory(step,1) = densities;
    timeHistory(step) = time;

    % EVOLUTIONARY SIMULATION
    while time < T
        % CHOOSE WHICH EXISTING BRANCH MUTATES
        % Mutation is more likely to come from a branch with a larger
        % population.
        mutationProbability = densities ./ sum(densities);
        cumulativeProbability = cumsum(mutationProbability);
        cumulativeProbability(end)=1;
        parentIndex = find(rand <= cumulativeProbability,1);

        % Trait of the branch that produced the mutant
        parentTrait = traits(parentIndex);

        % GENERATE MUTANT
        % Mutant lies uniformly within +/- m of parent trait
        mutantTrait = parentTrait + 2*m*rand - m;

        % CALCULATE INVASION FITNESS
        invasionFitnessValue = calcInvasionFitness( ...
            mutantTrait,...
            traits,...
            densities,...
            C1,C2,sigma1,sigma2,x0,sigma,beta,gamma,r);

        % MUTANT CAN ONLY ESTABLISH IF ITS INVASION FITNESS IS POSITIVE
        if invasionFitnessValue > 0
            % TEMPORARILY ADD MUTANT TO THE COMMUNITY
            % Add mutant to the list of resident traits
            trialTraits = [traits; mutantTrait];
            % Existing branches retain their current densities.
            %
            % Mutant starts at a very small density.
            mutantInitialDensity = epsM * densities(parentIndex);
            trialDensities0 = [densities; mutantInitialDensity];

            % RUN ECOLOGICAL DYNAMICS WITH MUTANT INCLUDED
            [trialTraits,trialDensities] = ...
                getEquilibriumWithExtinction( ...
                trialTraits,...
                trialDensities0,...
                C1,C2,sigma1,sigma2,x0,sigma,beta,gamma,r,...
                TecoStart,tolEco,maxEcoExtensions,...
                extinctionTol,odeOptionsBase);

            % ACCEPT THE NEW ECOLOGICAL STATE
            traits = trialTraits;
            densities = trialDensities;
        end

        % ADVANCE EVOLUTIONARY TIME
        time = time + 1

        % RECORD THE CURRENT STATE
        % Clear this row first.
        % This means extinct branches become NaN from this point onward.
        if numel(traits) > size(traitHistory,2) %add a column only if needed, filled with NaN not 0
            traitHistory(:,end+1:numel(traits)) = nan;
            densityHistory(:,end+1:numel(traits)) = nan;
        end

        % Put every currently existing branch in its permanent column
        traitHistory(step+1,1:numel(traits)) = traits;
        densityHistory(step+1,1:numel(traits)) = densities;
        % Record time
        timeHistory(step+1) = time;
        % Move to next row
        step = step + 1;
    end


    % REMOVE UNUSED ROWS
    traitHistory = traitHistory(1:step,:);
    densityHistory = densityHistory(1:step,:);
    timeHistory = timeHistory(1:step);

    % SAVE THIS REALISATION
    traitHistories{realisation} = traitHistory;
    densityHistories{realisation} = densityHistory;
    timeHistories{realisation} = timeHistory;

    % SAVE FINAL STATE
    finalTraitValues{realisation} = traits;
    finalDensityValues{realisation} = densities;
end



% PLOT TRAIT VALUES USING STAIRS
figure;
hold on;
for realisation = 1:numberofrealisations
    traitHistory = traitHistories{realisation};
    timeHistory = timeHistories{realisation};
    % Use the same colour for all branches belonging to the same
    % realisation
    colour = C(mod(realisation-1,size(C,1))+1,:);
    for branch = 1:size(traitHistory,2)
        plot( ...
            timeHistory,...
            traitHistory(:,branch),'.',...
            'Color',colour,...
            'LineWidth',1);
    end
end
xlabel('Time');
ylabel('Trait value');
yline(x0,'--',LineWidth=2);
grid on;
axis square;
hold off;

% PLOT POPULATION DENSITIES USING STAIRS
figure;
hold on;
for realisation = 1:numberofrealisations
    densityHistory = densityHistories{realisation};
    timeHistory = timeHistories{realisation};
    colour = C(mod(realisation-1,size(C,1))+1,:);
    for branch = 1:size(densityHistory,2)
        plot( ...
            timeHistory,...
            densityHistory(:,branch),'.',...
            'Color',colour,...
            'LineWidth',1);
    end
end
xlabel('Time');
ylabel('Population density');
box on;
hold off;

%% ========================================================================
%                       LOCAL FUNCTIONS
%  ========================================================================
% INVASION FITNESS

function s = calcInvasionFitness( ...
    mutantTrait,...
    traits,...
    densities,...
    C1,C2,sigma1,sigma2,x0,sigma,beta,gamma,r)
    % Carrying capacity of the mutant
    mutantK = K( ...
        C1,C2,sigma1,sigma2,x0,mutantTrait);
    % Competition exerted on the mutant by EVERY resident
    competitionFromResidents = ...
        alpha(mutantTrait,traits,sigma,beta,gamma) .* densities;
    % Integral approximated by a sum
    totalCompetition = sum(competitionFromResidents);
    % Invasion fitness
    s = r * ...
        (1 - totalCompetition ./ mutantK);
end



% ECOLOGICAL ODE

function dDdt = ecologicalODEGeneral(t,densities,traits,C1,C2,sigma1,sigma2,x0,sigma,beta,gamma,r)
    % Competition matrix
    %
    % A(i,j) = alpha(trait_i,trait_j)
    competitionMatrix = ...
        alpha(traits,traits.',sigma,beta,gamma);
    % Carrying capacity of every resident
    Kvec = K( ...
        C1,C2,sigma1,sigma2,x0,traits);
    % Ecological dynamics
    %
    % dN_i/dt =
    % r*N_i*(1 - sum_j alpha(x_i,x_j)*N_j/K_i)
    dDdt = r .* densities .* ...
        (1 - (competitionMatrix * densities) ./ Kvec);
end

% FIND ECOLOGICAL EQUILIBRIUM USING ODE45
function equilibriumDensities = getEquilibriumDensities( ...
    traits,...
    initialDensities,...
    C1,C2,sigma1,sigma2,x0,sigma,beta,gamma,r,...
    TecoStart,tolEco,maxEcoExtensions,odeOptionsBase)
    % Make sure both are columns
    traits = traits(:);
    initialDensities = initialDensities(:);
    % Start with the initial ecological time
    Teco = TecoStart;
    % Repeatedly integrate until equilibrium is reached
    for extension = 1:maxEcoExtensions
        % Number of resident branches
        numberOfBranches = numel(traits);
        % Prevent ode45 from producing negative densities
        odeOptions = odeset( ...
            odeOptionsBase,...
            'NonNegative',1:numberOfBranches);
        % Integrate ecological dynamics
        [~,densityTrajectory] = ode45( ...
            @(t,densities) ecologicalODEGeneral( ...
                t,...
                densities,...
                traits,...
                C1,C2,sigma1,sigma2,x0,sigma,beta,gamma,r),...
            [0 Teco],...
            initialDensities,...
            odeOptions);
        % Take the final density as the candidate equilibrium
        equilibriumDensities = ...
            densityTrajectory(end,:).';
        % Evaluate the ecological derivative at this point
        dDdt = ecologicalODEGeneral( ...
            0,...
            equilibriumDensities,...
            traits,...
            C1,C2,sigma1,sigma2,x0,sigma,beta,gamma,r);
        % Measure how far we are from equilibrium
        equilibriumError = max(abs(dDdt));
        % Stop if sufficiently close to equilibrium
        if equilibriumError < tolEco
            return
        end
        % If equilibrium has not been reached,
        % use the current final state as the new initial state
        initialDensities = equilibriumDensities;
        % Double the integration time
        Teco = 2*Teco;
    end
    % Warn if equilibrium still has not been reached
    warning( ...
        'Ecological equilibrium was not reached within the allowed integration time.');
end

% ECOLOGICAL EQUILIBRIUM WHILE REMOVING EXTINCT BRANCHES

function [remainingTraits,remainingDensities] = ...
    getEquilibriumWithExtinction( ...
    traits,...
    initialDensities,...
    C1,C2,sigma1,sigma2,x0,sigma,beta,gamma,r,...
    TecoStart,tolEco,maxEcoExtensions,...
    extinctionTol,odeOptionsBase)
    % Force vectors to be columns
    traits = traits(:);
    initialDensities = initialDensities(:);
    while true

        % FIND ECOLOGICAL EQUILIBRIUM

        equilibriumDensities = getEquilibriumDensities( ...
            traits,...
            initialDensities,...
            C1,C2,sigma1,sigma2,x0,sigma,beta,gamma,r,...
            TecoStart,tolEco,maxEcoExtensions,...
            odeOptionsBase);


        % IDENTIFY EXTINCT BRANCHES
        extinct = equilibriumDensities <= extinctionTol;

        % IF NO BRANCHES ARE EXTINCT, WE ARE DONE
        if ~any(extinct)
            remainingTraits = traits;
            remainingDensities = equilibriumDensities;
            return
        end

        % REMOVE EXTINCT BRANCHES
        traits(extinct) = [];
        initialDensities = ...
            equilibriumDensities(~extinct);
        % CHECK WHETHER ANY BRANCHES REMAIN
        if isempty(traits)
            remainingTraits = [];
            remainingDensities = [];
            return
        end
    end
end
%}

%% Branching video n=2
%{
 vidfile = VideoWriter('testmovie.mp4(2)','MPEG-4');
 vidfile.FrameRate=40;
 open(vidfile);
 f=figure;
 step=2;
 for j = 1:step:T-step %because I plot 3 steps at a time
    f.Name = ['Simulation time: t = ', num2str((j-1))];
    %Plotting
    hold on;
    for i=1:numberofrealisations
        h=stairs(timeplot([j:j+step],i),xplot([j:j+step],i),'Color',C(mod(i,7)+1,:));
        k=stairs(timeplot([j:j+step],i),xbplot([j:j+step],i),'Color',C(mod(i,7)+1,:));
        set(h,'Linewidth',2);
        set(k,'Linewidth',2);
    end
    hold on;
    hx1=yline(x1,'--',LineWidth=2);
    %hx2=plot([0,T],x2*ones(1,2),'r-.',LineWidth=2);
    %hx3=plot([0,T],x3*ones(1,2),'b--',LineWidth=2);
    legend(Location="southeast")
    %legend([hx2 hx1 hx3], {sprintf('x_0+x_1 = %.2f', x2), sprintf('x_0 = %.2f', x1), sprintf('x_0-x_1 = %.2f', x3)});
    %legend([hx1 hx3], {sprintf('x_0   = repeller'), sprintf('x_0-x_1 = branch point')});
    legend(hx1, sprintf('x*'));
    xlabel('time','FontSize',25);
    ylabel('Trait value','FontSize',25);
    axis([0 T 0 x0+1]);
    %set(gca,'linewidth',1.5);
    set(gca,'FontSize',20);
    grid on;
    axis square;
    writeVideo(vidfile, getframe(gcf));%takes screenshot of the 3 new steps each time
 end
close(vidfile)
%}

%% Branching video
%{
 vidfile = VideoWriter('testmovie(5).mp4','MPEG-4');
 vidfile.FrameRate=40;
 nFrames = 600;

P = cell(numberofrealisations,1);
for i = 1:numberofrealisations
    X = traitHistories{i}; Nh = densityHistories{i}; t = timeHistories{i};
    tp = nan(numel(X),1); xp = tp; np = tp; c = 0;
    for j = 1:size(X,1)
        keep = ~isnan(X(j,:));
        if isnan(t(j)) || ~any(keep), continue, end
        [xc,Nc] = mergeClose(X(j,keep),Nh(j,keep),tol);
        n = numel(xc);
        tp(c+1:c+n) = t(j); xp(c+1:c+n) = xc; np(c+1:c+n) = Nc; c = c+n;
    end
    P{i} = [tp(1:c), xp(1:c), log10(np(1:c))];   % columns: time, trait, log10 density
end
allP = vertcat(P{:});
tEnd = max(allP(:,1));

 f=figure;
 ax=axes(f);
 hold(ax,'on');
 colormap(ax,"turbo"); clim(ax,[min(allP(:,3)) max(allP(:,3))]);
 cb = colorbar(ax); cb.Label.String = "log_{10}(Density)";
 hx1=yline(ax,x0,'--',LineWidth=2);
 legend(hx1, sprintf('x*'),Location="northwest", AutoUpdate="off");
 xlabel(ax,'time','FontSize',25);
 ylabel(ax,'Trait value','FontSize',25);
 %axis(ax,[0 tEnd floor(min(allP(:,2))) ceil(max(allP(:,2)))]); 
 set(ax,'FontSize',20); grid(ax,'on'); axis(ax,'square');
 h = gobjects(numberofrealisations,1);
 for i = 1:numberofrealisations
    h(i) = scatter(ax,nan,nan,25,nan,"filled");    % empty for now, filled in each frame
 end

 open(vidfile);
 for tf = linspace(tEnd/nFrames, tEnd, nFrames)
    for i = 1:numberofrealisations
        s = P{i}(:,1) <= tf;
        set(h(i),'XData',P{i}(s,1),'YData',P{i}(s,2),'CData',P{i}(s,3));
    end
    f.Name = ['Simulation time: t = ', num2str((tf-1))];
    drawnow;
    writeVideo(vidfile,getframe(f));
end
close(vidfile)
%}