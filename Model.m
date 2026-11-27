% ONE-DIMENSIONAL FINITE DIFFERENCE TIME DOMAIN ALGORITHM

close all;
clc;
clear all;

c0 = 299792458;
fmax = 2.4*(10^9); % max freq
nmax = 1.86; % highest refractive index
nsrc = 1; % source refractive index
lambda = c0/fmax*nmax; % shortest wavelength
NRes = 20;
fmax=10e9;  
d=0.05; 
w=0.03; 
L=0.1;
k_x1=1/3;    
k_x2=2/3;    
k_z1=1/2;    
k_v1=1/4;    
k_v2=3/4;

%c0=3e8;
T=1/(2*fmax);
t0=3*T;
lamda=c0/fmax;
dz=lamda/20;
dx=dz/2;


niu=4*pi*1e-7;
eku=1/(36*pi)*1e-9;
dt=dx/(2*c0);
Nz=round(L/dz);
Nx=round(d/dx);

dt=dx/(2*c0);
Nz=round(L/dz);
Nx=round(d/dx);

x1=d*k_x1;
x2=d*k_x2;
z1=L*k_z1;
v1=L*k_v1;
v2=L*k_v2;
% NDRes = 10;
% dmin = 1;
nbc = 1; % Boundary condition refractive index





% Compute Grid Resolution
dz1 = lambda/NRes; % using minimum lambda and largest refractive index in the grid
% dz2 = dmin/NDRes; % using smallest feature size in the grid
% dz = min(dz1,dz2); 
dz = dz1;

% Snap Grid to Critical Dimensions
dc = 0.3048; %critical dimension (lattice constant/grating period/layer thickness)
N = ceil(dc/dz);
dz = dc/N;
Nz = N+(2*40)+3;
% Nz = 200; % Number of grid cells in 1-D

ER = ones(1,Nz);  % free space permittivity
UR = ones(1,Nz);  % free space permeability
nz1=37;
nz2=nz1+N-1;
er=12;
ur=1;
ER(nz1:nz2)=er;
UR(nz1:nz2)=ur;

x1=d*k_x1;x2=d*k_x2;z1=L*k_z1;v1=L*k_v1;v2=L*k_v2;

nx1=round(x1/dx);  
nx2=round(x2/dx); 
nz1=round(z1/dz);  
nv1=round(v1/dz); 
nv2=round(v2/dz);    
nw=round(w/dz);

Ex=zeros(Nx,Nz+1);
Hy=zeros(Nx,Nz);
Ez=zeros(Nx+1,Nz);
Ex1=zeros(Nx,1);
Ex2=zeros(Nx,1);


dt = (nbc*dz)/(2*c0); % wave travels 1 grid cell in 2 time steps

tau = 0.5/fmax;
t0 = 5*tau; % delay for source injection

MEy = (c0*dt)./ER; % update coefficient for Ey
MHx = (c0*dt)./UR; % update coefficient for Hx

tprop = (nmax*Nz*dz)/(c0); % time taken for a wave to propagate across the grid
T = (12*tau)+(5*tprop); % total simulation time 
STEPS = ceil(T/dt); % Number of iterations

Hx = zeros(1,Nz); % Magnetic field vector
Ey = zeros(1,Nz); % Electric field vector


% Source calculations:
nz_src = ceil(Nz/12); % position for source injection
t = [0:STEPS-1]*dt; % time array
delt = ((nsrc*dz)/(2*c0)) + dt/2; % delay between E and H
A = -sqrt(ER(nz_src)/UR(nz_src)); % amplitude factor of H
Esrc = exp(-((t-t0)/tau).^2); % Source Electric field
Hsrc = A*exp(-((t-t0+delt)/tau).^2); % Source Magnetic Field


% Define a wave packet source
f_src = 700e6; % Center frequency of the sinusoidal wave packet
omega_src = 2 * pi * f_src; % Angular frequency
tau = 0.5 / f_src; % Adjusted temporal width for the Gaussian envelope
t0 = 5 * tau; % Delay for wave packet injection
Esrc1 = sin(omega_src * t) .* exp(-((t - t0) / tau).^2); % Wave packet electric field
Hsrc1 = A * sin(omega_src * t + delt) .* exp(-((t - t0 + delt) / tau).^2); % Magnetic field

t = (0:STEPS-1) * dt; % Time array, each step increments by dt


% Source calculations for sinusoidal wave
f_src = 700e6; % Starting frequency for the sinusoidal source
omega_src = 2 * pi * f_src; % Angular frequency
Esrc1 = sin(omega_src * t); % Sinusoidal electric field source
Hsrc1 = A * sin(omega_src * t + delt); % Corresponding sinusoidal magnetic field source

% Initialize Fourier Transform
NFREQ = 24001;
FREQ = linspace(0, fmax, NFREQ);
K = exp(-1i*2*pi*dt*FREQ); % Kernels for each frequency
REF = zeros(1,NFREQ); % array for Reflectance spectrum
TRN = zeros(1,NFREQ); % array for transmittance spectrum
SRC = zeros(1,NFREQ); % array for Source spectrum

z = linspace(0,Nz*dz,Nz); % 1-D position array

E3=0;E2=0;E1=0;H3=0;H2=0;H1=0;


for T = 1:STEPS


    % Update H from E using Dirichlet Boundary condition
    for nz = 1:Nz-1
        Hx(nz) = Hx(nz)+MHx(nz)*(Ey(nz+1)-Ey(nz))/dz;
    end
    Hx(Nz) = Hx(Nz)+MHx(Nz)*(E3-Ey(Nz))/dz;
    
    Hx(nz_src-1) = Hx(nz_src-1) - MHx(nz_src-1)*Esrc(T)/dz; % H-field source inject
    
    H3 = H2; H2 = H1; H1 = Hx(1); % Record H at Perfect Absorbing Boundary
    
    % Update E from H using Dirichlet Boundary condition
    Ey(1) = Ey(1)+MEy(1)*(Hx(1)-H3)/dz;
    
    for nz = 2:Nz
        Ey(nz) = Ey(nz)+MEy(nz)*(Hx(nz)-Hx(nz-1))/dz;
    end
    
    Ey(nz_src) = Ey(nz_src) - MEy(nz_src)*Hsrc(T)/dz; % E-field source inject
    E3 = E2; E2 = E1; E1 = Ey(Nz); % Record E at Perfect Absorbing Boundary
    
    % Compute Fourier Transforms
    for nf=1:NFREQ
        REF(nf) = REF(nf)+(K(nf)^T)*Ey(1);
        TRN(nf) = TRN(nf)+(K(nf)^T)*Ey(Nz);
        SRC(nf) = SRC(nf)+(K(nf)^T)*Esrc(T);
    end
   
   figure(1)
   set(gcf,'doublebuffer','on');
   if ~mod(T,5)
   x = [nz1*dz nz2*dz nz2*dz nz1*dz nz1*dz];
   y = [-3 -3 3 3 -3];
   fill(x,y,'g');
   hold on
   grid on;
   axis([0 Nz*dz -3 3]);
   plot(z,Ey,'b');
   hold on
   plot(z,Hx,'r');
   hold off
   axis([0 Nz*dz -3 3]);
   title(['Iteration: ',num2str(T)]);
   xlabel('z (m)');
   ylabel('Field Amplitude');
   end
   
   T
end

REF = REF*dt;
TRN = TRN*dt;
SRC = SRC*dt;

REF = abs(REF./SRC).^2;
TRN = abs(TRN./SRC).^2;

%% 2D Simulation. 
for tt=0:4500
%     tt
    t=tt*dt;
    F=exp(-(t-1*t0)^2./T^2);

    for i=1:Nx
        for j=1:Nz
            Hy(i,j)=Hy(i,j)+dt./niu.*((Ez(i+1,j)-Ez(i,j))./dx+(Ex(i,j)-Ex(i,j+1))./dz);
        end
    end
    
    for i=1:Nx
        for j=2:Nz
            if j==4
                Ex(i,j)=Ex(i,j)+dt./eku.*(Hy(i,j-1)-Hy(i,j))./dz+F;
            else
                Ex(i,j)=Ex(i,j)+dt./eku.*(Hy(i,j-1)-Hy(i,j))./dz;
            end
        end
    end
     
    Ex(1:Nx,1)=Ex1(1:Nx)+(c0*dt-dz)/(c0*dt+dz)*(Ex(1:Nx,2)-Ex(1:Nx,1));
    Ex(1:Nx,Nz+1)=Ex2(1:Nx)+(c0*dt-dz)/(c0*dt+dz)*(Ex(1:Nx,Nz)-Ex(1:Nx,Nz+1));

    for i=2:Nx
        for j=1:Nz
            Ez(i,j)=Ez(i,j)+dt./eku.*(Hy(i,j)-Hy(i-1,j))./dx;
        end
    end
    Ez(1,1:Nz)=0;
    Ez(Nx+1,1:Nz)=0;
    Ez(nx1,nz1:nz1+nw)=0;
    Ez(nx2,nz1:nz1+nw)=0;
    
           mesh(Ex)
           axis([1,Nz,1,Nx,-2,2])
%            mesh(nnx,nnz,Ex)
           pause(0.01)

    Ex1=Ex(:,2);
    Ex2=Ex(:,Nz);
end


frequencies = 700e6:300e6:10e9; % Frequencies from 700 MHz to 10 GHz in 300 MHz steps

for f_src = frequencies
    omega_src = 2 * pi * f_src; % Update angular frequency
    Esrc = sin(omega_src * t); % Update sinusoidal source
    Hsrc = A * sin(omega_src * t + delt); % Update magnetic field source

    % Rerun the FDTD simulation (reuse the existing loop code)
    for T = 1:STEPS
        % The main FDTD update code for Ey and Hx remains unchanged
    end

    % Plot or save reflectance/transmittance for the current frequency
    figure(3);
    plot(FREQ, REF, '-b', FREQ, TRN, '-r', FREQ, REF + TRN, '-g');
    xlim([FREQ(1) FREQ(NFREQ)]);
    ylim([0 2]);
    xlabel('Frequency (Hz)');
    title(['REFLECTANCE AND TRANSMITTANCE at f_{src} = ', num2str(f_src / 1e6), ' MHz']);
    hold off;
end

figure(2);
plot(FREQ,REF,'-b');
hold on;
plot(FREQ,TRN,'-r');
plot(FREQ,REF+TRN,'-g');
xlim([FREQ(1) FREQ(NFREQ)]);
ylim([0 2]);
xlabel('Frequency (Hz)');
title('REFLECTANCE AND TRANSMITANCE');
hold off;

