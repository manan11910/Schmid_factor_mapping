clear all; close all; clc; %#ok<CLALL>
% Load CSV file
data = readmatrix('309L_Canmet_2 Specimen 1 Site 1_Face1_separated.csv'); % Replace with your file name

% Columns in CSV: X, Y, phi1, phi, phi2
X = data(:, 1);            % Pixel X-coordinate
Y = data(:, 2);            % Pixel Y-coordinate
phi1_all  = deg2rad(data(:, 3));% Euler angle phi1 in radians
phi_all   = deg2rad(data(:, 4));% Euler angle phi in radians
phi2_all  = deg2rad(data(:, 5));% Euler angle phi2 in radians

r1 = 1/sqrt(3);
r2 = 1/sqrt(2);

for i=1:3
    cmt(1,i)=r1;
    cmt(2,i)=r1;
    cmt(3,i)=r1;
end

for i=4:6
    cmt(1,i)=-r1;
    cmt(2,i)=r1;
    cmt(3,i)=r1;
end

for i=7:9
    cmt(1,i)=r1;
    cmt(2,i)=-r1;
    cmt(3,i)=r1;
end

for i=10:12
    cmt(1,i)=-r1;
    cmt(2,i)=-r1;
    cmt(3,i)=r1;
end

islipi=0;

islipi=islipi+1;
cst(1,islipi)=r2;
cst(2,islipi)=-r2;
cst(3,islipi)=0;

islipi=islipi+1;
cst(1,islipi)=-r2;
cst(2,islipi)=0;
cst(3,islipi)=r2;

islipi=islipi+1;
cst(1,islipi)=0;
cst(2,islipi)=r2;
cst(3,islipi)=-r2;

islipi=islipi+1;
cst(1,islipi)=r2;
cst(2,islipi)=0;
cst(3,islipi)=r2;

islipi=islipi+1;
cst(1,islipi)=-r2;
cst(2,islipi)=-r2;
cst(3,islipi)=0;

islipi=islipi+1;
cst(1,islipi)=0;
cst(2,islipi)=r2;
cst(3,islipi)=-r2;

islipi=islipi+1;
cst(1,islipi)=-r2;
cst(2,islipi)=0;
cst(3,islipi)=r2;

islipi=islipi+1;
cst(1,islipi)=0;
cst(2,islipi)=-r2;
cst(3,islipi)=-r2;

islipi=islipi+1;
cst(1,islipi)=r2;
cst(2,islipi)=r2;
cst(3,islipi)=0;

islipi=islipi+1;
cst(1,islipi)=-r2;
cst(2,islipi)=r2;
cst(3,islipi)=0;

islipi=islipi+1;
cst(1,islipi)=r2;
cst(2,islipi)=0;
cst(3,islipi)=r2;

islipi=islipi+1;
cst(1,islipi)=0;
cst(2,islipi)=-r2;
cst(3,islipi)=-r2;

islip=12;
sigma = [0 0 0; 0 0 0; 0 0 1];   % Stress tensor

n_data = size(data, 1);

schmid_factors1 = zeros(n_data, islip);
schmid_factors2 = zeros(n_data, islip);
schmid_factors3 = zeros(n_data, islip);
schmid_factors4 = zeros(n_data, islip);
schmid_factors5 = zeros(n_data, islip);
schmid_factors6 = zeros(n_data, islip);

schmid_factor1  = zeros(n_data, 1);
schmid_factor2  = zeros(n_data, 1);
schmid_factor3  = zeros(n_data, 1);
schmid_factor4  = zeros(n_data, 1);
schmid_factor5  = zeros(n_data, 1);
schmid_factor6  = zeros(n_data, 1);

for idata = 1:n_data
    % Extract Euler angles
    phi1 = phi1_all(idata);
    phi  = phi_all(idata);
    phi2 = phi2_all(idata);

    % Get rotation matrix from Euler angles
    [tlgt1,tlgt2,tlgt3,tlgt4,tlgt5,tlgt6] = euler_slip(phi1, phi, phi2);  % 3x3

    % Rotate slip directions and normals
    gst1 = tlgt1 * cst;  % 3 x islip
    gmt1 = tlgt1 * cmt;  % 3 x islip
    gst2 = tlgt2 * cst;  
    gmt2 = tlgt2 * cmt;  
    gst3 = tlgt3 * cst;  
    gmt3 = tlgt3 * cmt;  
    gst4 = tlgt4 * cst;  
    gmt4 = tlgt4 * cmt;  
    gst5 = tlgt5 * cst; 
    gmt5 = tlgt5 * cmt;  
    gst6 = tlgt6 * cst;  
    gmt6 = tlgt6 * cmt;  

    % Schmid tensor and factor computation (vectorized)
    for isys = 1:islip
        s1 = gst1(:, isys);         % slip direction
        m1 = gmt1(:, isys);         % slip plane normal
        s2 = gst2(:, isys);         
        m2 = gmt2(:, isys);         
        s3 = gst3(:, isys);         
        m3 = gmt3(:, isys); 
        s4 = gst4(:, isys);         
        m4 = gmt4(:, isys); 
        s5 = gst5(:, isys);         
        m5 = gmt5(:, isys);
        s6 = gst6(:, isys);         
        m6 = gmt6(:, isys);

        s_tan1 = s1 * m1';        % outer product (3x3)
        s_tan2 = s2 * m2';
        s_tan3 = s3 * m3';
        s_tan4 = s4 * m4';
        s_tan5 = s5 * m5';
        s_tan6 = s6 * m6';

%         schmid_factors(idata, isys) = sum(sum(s_tan .* sigma));  % double contraction
        dir_comp=3;  %% it can be 1,2,3

        schmid_factors1(idata, isys)=s_tan1(dir_comp,dir_comp);
        schmid_factors2(idata, isys)=s_tan2(dir_comp,dir_comp);
        schmid_factors3(idata, isys)=s_tan3(dir_comp,dir_comp);
        schmid_factors4(idata, isys)=s_tan4(dir_comp,dir_comp);
        schmid_factors5(idata, isys)=s_tan5(dir_comp,dir_comp);
        schmid_factors6(idata, isys)=s_tan6(dir_comp,dir_comp);
    end

    % Store max absolute Schmid factor
    schmid_factor1(idata) = max(abs(schmid_factors1(idata, :)));
    schmid_factor2(idata) = max(abs(schmid_factors2(idata, :)));
    schmid_factor3(idata) = max(abs(schmid_factors3(idata, :)));
    schmid_factor4(idata) = max(abs(schmid_factors4(idata, :)));
    schmid_factor5(idata) = max(abs(schmid_factors5(idata, :)));
    schmid_factor6(idata) = max(abs(schmid_factors6(idata, :)));
%     schmid_factor(idata) = sqrt(mean(schmid_factors(idata, :).^2));
    %schmid_factor(idata) = max(schmid_factors(idata, :));
end

function [tlgt1,tlgt2,tlgt3,tlgt4,tlgt5,tlgt6] = euler_slip(a,b,c)
% euler_slip_perms  Return 6 orientation matrices for all permutations
% Inputs (radians): a, b, c  (these will be permuted)
% Outputs: tlgt1..tlgt6 each 3x3 (crystal -> sample form)
%
% Permutation mapping (index -> (phi1,Phi,phi2)):
% 1: (a,b,c)
% 2: (a,c,b)
% 3: (b,a,c)
% 4: (b,c,a)
% 5: (c,a,b)
% 6: (c,b,a)

angles = [a, b, c];
perms_idx = [1 2 3;
             1 3 2;
             2 1 3;
             2 3 1;
             3 1 2;
             3 2 1];

TL = zeros(3,3,6);
for k = 1:6
    idx = perms_idx(k,:);
    phi1 = angles(idx(1));
    Phi  = angles(idx(2));
    phi2 = angles(idx(3));

    Rz1 = [ cos(phi1), -sin(phi1), 0;
            sin(phi1),  cos(phi1), 0;
                 0    ,       0   , 1 ];

    RxP = [ 1,       0      ,      0;
            0,  cos(Phi)  , -sin(Phi);
            0,  sin(Phi)  ,  cos(Phi) ];

    Rz2 = [ cos(phi2), -sin(phi2), 0;
            sin(phi2),  cos(phi2), 0;
                 0   ,       0   , 1 ];

    TL(:,:,k) = Rz1 * RxP * Rz2;   % crystal -> sample
end

tlgt1 = TL(:,:,1);
tlgt2 = TL(:,:,2);
tlgt3 = TL(:,:,3);
tlgt4 = TL(:,:,4);
tlgt5 = TL(:,:,5);
tlgt6 = TL(:,:,6);
end



schmid_factor=schmid_factor6;


% Define a tolerance for numerical comparisons
tol_val = 1e-6;

% Create an index to filter out SF_max values that equal (or are nearly equal) to 0.408248
valid_max_idx = abs(schmid_factor - 0.408248) > tol_val;

% Now, use the filtered index to plot the maximum Schmid factor
figure;
scatter(X(valid_max_idx), Y(valid_max_idx), 100, schmid_factor(valid_max_idx), 'filled');
title('Scatter Plot of Schmid Factor calculated');
xlabel('X');
ylabel('Y');
cb = colorbar;
ylabel(cb, 'Schmid Factor');

% Apply grayscale colormap (min = black, max = white)
colormap('gray');

% Annotate the colorbar with filtered min and max values
annotation('textbox', [0.85, 0.05, 0.1, 0.05], ...
           'String', ['Min: ', num2str(min(schmid_factor(valid_max_idx)))], 'EdgeColor', 'none');
annotation('textbox', [0.85, 0.92, 0.1, 0.05], ...
           'String', ['Max: ', num2str(max(schmid_factor(valid_max_idx)))], 'EdgeColor', 'none');

% Comparison
%% --- New: Experimental Data and Error Calculation ---

% Load experimental CSV file (assumed to contain: [Schmid Factor, X, Y])
exp_data = readmatrix('309L_Canmet_2 Specimen 1 Site 1 Map Data 1-SF.csv'); % adjust file path as needed
exp_SF = exp_data(:, 11);  % Experimental Schmid Factor 11     6
exp_X  = exp_data(:, 4);  % Experimental X-coordinate    4    2
exp_Y  = exp_data(:, 7);  % Experimental Y-coordinate    7    3

% Define a tolerance for matching the (X,Y) coordinates -- adjust as necessary
tol = 1e-3;  

% Initialize arrays for storing matched calculated SF and error
n_exp = length(exp_X);
matched_calc_SF = nan(n_exp, 1);
error_SF       = nan(n_exp, 1);
matched_X      = nan(n_exp, 1);
matched_Y      = nan(n_exp, 1);
errorPerce_SF = nan(n_exp, 1); 

% Loop over each experimental data point to match with calculated data
for i = 1:n_exp
    % Find indices where the calculated X and Y match the experimental ones within tolerance
    idx = find(abs(X - exp_X(i)) < tol & abs(Y - exp_Y(i)) < tol);
    if ~isempty(idx)
         % If multiple matches are found, take the first one
         matched_calc_SF(i) = schmid_factor(idx(1));
         matched_X(i) = X(idx(1));
         matched_Y(i) = Y(idx(1));
         % Compute error: Experimental - Calculated Schmid Factor
         error_SF(i) = exp_SF(i) - schmid_factor(idx(1));
         errorPerce_SF(i) = (abs(exp_SF(i) - schmid_factor(idx(1)))/exp_SF(i))*100;
    end
end

% Remove any unmatched (NaN) points if needed
valid_idx = ~isnan(error_SF);
matched_X   = matched_X(valid_idx);
matched_Y   = matched_Y(valid_idx);
error_SF    = error_SF(valid_idx);
errorPerce_SF = errorPerce_SF(valid_idx);

%% --- Plotting the Error Scatter Plot ---
tol_val = 1e-6;
valid_max_idx1 = abs(error_SF + 0.408248) > tol_val;

figure;
scatter(matched_X(valid_max_idx1), matched_Y(valid_max_idx1), 100, error_SF(valid_max_idx1), 'filled');
title('Scatter Plot of Schmid Factor Error (Experimental - Calculated)');
xlabel('X Coordinate');
ylabel('Y Coordinate');
cb = colorbar;
ylabel(cb, 'Error in Schmid Factor');
colormap('jet');   % Use a color map that highlights differences
grid on;
annotation('textbox', [0.15, 0.85, 0.3, 0.05], 'String', ['Error Range: ', num2str(min(error_SF(valid_max_idx1))), ' to ', num2str(max(error_SF(valid_max_idx1)))], 'EdgeColor', 'none');

%% --- scatter plot of percentage error ---
tol_val = 1e-6;
valid_max_idx2 = abs(errorPerce_SF - Inf) > tol_val;

figure;
scatter(matched_X(valid_max_idx2), matched_Y(valid_max_idx2), 100, errorPerce_SF(valid_max_idx2), 'filled');
title('Scatter Plot of Schmid Factor Percentage Error');
xlabel('X Coordinate');
ylabel('Y Coordinate');
cb = colorbar;
ylabel(cb, 'Error in Schmid Factor');
grid on;

% Define a tolerance if needed (e.g., to treat near-zero values as zero)
tol = 1e-6;

%% --- Scatter Plot for Experimental Data Schmid Factor (Ignoring 0) ---
nonzero_idx = exp_SF > tol;  % Filter out zero values

figure;
scatter(exp_X(nonzero_idx), exp_Y(nonzero_idx), 100, exp_SF(nonzero_idx), 'filled');
title('Scatter Plot for Experimental Schmid Factor');
xlabel('X Coordinate');
ylabel('Y Coordinate');
cb = colorbar;
ylabel(cb, 'Schmid Factor');

% Apply grayscale colormap so that min values are black and max values are white
colormap('gray');
grid on;
% Optionally, annotate the colorbar with minimum and maximum Schmid factor values over the filtered data
annotation('textbox', [0.85, 0.05, 0.1, 0.05], 'String', ['Min: ', num2str(min(exp_SF(nonzero_idx)))], 'EdgeColor', 'none');
annotation('textbox', [0.85, 0.92, 0.1, 0.05], 'String', ['Max: ', num2str(max(exp_SF(nonzero_idx)))], 'EdgeColor', 'none');

