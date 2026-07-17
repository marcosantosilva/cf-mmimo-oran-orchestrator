function R = localScatteringR(M,theta,ASDdeg,antennaSpacing,distribution)
%Generate the spatial correlation matrix for the local scattering model,
%defined in (2.23) for different angular distributions.
%
%INPUT:
%M              = Number of antennas
%theta          = Nominal angle
%ASDdeg         = Angular standard deviation around the nominal angle
%                 (measured in degrees)
%antennaSpacing = (Optional) Spacing between antennas (in wavelengths)
%distribution   = (Optional) Choose between 'Gaussian', 'Uniform', and
%                'Laplace' angular distribution. Gaussian is default
%
%OUTPUT:
%R              = M x M spatial correlation matrix
%
%
%This Matlab function was developed to generate simulation results to:
%
%Marco Silva, José Santos, Marilia Curado, Chan-Tong Lam, and
%  Benjamin K. Ng. *SCENE: Serving cluster formation in cell-free
%  dynamic environments.* Internet of Things, 36:101873, 2026.
%  ISSN 2542-6605.
% [DOI: 10.1016/j.iot.2026.101873](https://doi.org/10.1016/j.iot.2026.101873)
%
%
%This is version 2.1 (Last edited: 2025-11-16)
%
%License: This code is licensed under the GPLv2 license. If you in any way
%use this code for research that results in publications, please cite our
%monograph as described above.


%Set the antenna spacing if not specified by input
if  nargin < 4
    
    %Half a wavelength distance
    antennaSpacing = 1/2;
    
end

%Set angular distribution to Gaussian if not specified by input
if nargin<5
    distribution = 'Gaussian';
end


%Compute the ASD in radians based on input
ASD = ASDdeg*pi/180;


%The correlation matrix has a Toeplitz structure, so we only need to
%compute the first row of the matrix
firstRow = zeros(M,1);


%Go through all the columns of the first row
for column = 1:M
    
    %Distance from the first antenna
    distance = antennaSpacing*(column-1);
    
    
    %For Gaussian angular distribution
    if strcmp(distribution,'Gaussian')
        
        %Define integrand of (2.23)
        F = @(Delta)exp(1i*2*pi*distance*sin(theta+Delta)).*exp(-Delta.^2/(2*ASD^2))/(sqrt(2*pi)*ASD);
        
        %Compute the integral in (2.23) by including 20 standard deviations
        firstRow(column) = integral(F,-20*ASD,20*ASD);
        
        
    %For uniform angular distribution
    elseif strcmp(distribution,'Uniform')
        
        %Set the upper and lower limit of the uniform distribution
        limits = sqrt(3)*ASD;
        
        %Define integrand of (2.23)
        F = @(Delta)exp(1i*2*pi*distance*sin(theta+Delta))/(2*limits);
        
        %Compute the integral in (2.23) over the entire interval
        firstRow(column) = integral(F,-limits,limits);
        
        
    %For Laplace angular distribution
    elseif strcmp(distribution,'Laplace')
        
        %Set the scale parameter of the Laplace distribution
        LaplaceScale = ASD/sqrt(2);
        
        %Define integrand of (2.23)
        F = @(Delta)exp(1i*2*pi*distance*sin(theta+Delta)).*exp(-abs(Delta)/LaplaceScale)/(2*LaplaceScale);
        
        %Compute the integral in (2.23) by including 20 standard deviations
        firstRow(column) = integral(F,-20*ASD,20*ASD);
        
    end
    
end

%Compute the spatial correlation matrix by utilizing the Toeplitz structure
R = toeplitz(firstRow);
