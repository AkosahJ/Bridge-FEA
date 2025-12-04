% Steel Bridge Analysis in MATLAB
%%FEA Setup
% Select STL file
[filename, pathname] = uigetfile('*.stl', 'Select an STL File');
assert(~isequal(filename, 0), 'No file selected. Please select an STL file.');
stlFileName = fullfile(pathname, filename);

modelData = stlread(stlFileName); % Load STL file
vertices = modelData.Points; % Vertex data
faces = modelData.ConnectivityList; % Face data

figure; % Bridge deck visualization
trisurf(faces, vertices(:,1), vertices(:,2), vertices(:,3), ...
    'FaceColor', 'blue', 'EdgeColor', 'black', 'FaceAlpha', 0.3);
title('Aesthetic STL Visualization');
xlabel('X'); ylabel('Y'); zlabel('Z');
axis equal;
grid on;

boundingBox = [min(vertices); max(vertices)]; % Compute the dimensions of the model
xRange = boundingBox(2,1) - boundingBox(1,1); % Length in X-direction
yRange = boundingBox(2,2) - boundingBox(1,2); % Length in Y-direction
zRange = boundingBox(2,3) - boundingBox(1,3); % Length in Z-direction

fprintf('Span Lengths:\n'); % Display Results (to estimates units of dimensions of bridge in STL file)
fprintf('  X-Direction: %.0f\n', xRange);
fprintf('  Y-Direction: %.0f\n', yRange);
fprintf('  Z-Direction: %.0f\n', zRange);

spanLength = xRange; % Assign the span Length for analysis
fprintf('Selected Span Length for Analysis: %.0f\n', spanLength);

model = createpde(); % Create a PDE model and import the geometry
geometryFromMesh(model, vertices', faces');

% Analytical STL Visualizations
figure; % Plot geometry
pdegplot(model);
title('STL Geometry');
xlabel('X'); ylabel('Y'); zlabel('Z');
axis equal;
grid on;

figure; % Plot faces
pdegplot(model, 'FaceLabels', 'on');
title('Faces of STL Geometry');
xlabel('X'); ylabel('Y'); zlabel('Z');
axis equal;
grid on;

figure; % Plot edges
pdegplot(model, 'EdgeLabels', 'on');
title('Edges of STL Geometry');
xlabel('X'); ylabel('Y'); zlabel('Z');
axis equal;
grid on;

figure; % Plot vertices
scatter3(vertices(:,1), vertices(:,2), vertices(:,3), 'filled');
title('Vertices of STL Geometry');
xlabel('X'); ylabel('Y'); zlabel('Z');
grid on;
axis equal;
hold on;
for i = 1:size(vertices, 1) % Add labels to vertices
    text(vertices(i,1), vertices(i,2), vertices(i,3), sprintf('%d', i), ...
         'FontSize', 8, 'Color', 'red');
end
hold off;

% Define Parameters for h-Refinement
if max([xRange, yRange, zRange]) > 1000 % In case units are mm
    conversionFactor = 0.001;        
    meshSizes = [3, 2.5, 2, 1.5, 1.2, 1, 0.5] * conversionFactor; % Convert mm to meters
else    
    meshSizes = [3, 2.5, 2, 1.5, 1.2, 1, 0.5]; % Geometry is assumed to be in meters
end

fprintf('Final Mesh Sizes (in meters): %.0f, %.1f, %.0f, %.1f, %.1f, %.0f, %.1f\n', meshSizes); % Print the adjusted mesh sizes

generateMesh(model, 'Hmax', meshSizes(1));
figure; % Visualize the mesh
pdemesh(model);
title(sprintf('FEA Model Mesh (Mesh Size = %.2f)', meshSizes(1)));
xlabel('X'); ylabel('Y'); zlabel('Z');
axis equal;
grid on;

optimalMeshSize = meshSizes(end); % Select the smallest mesh size;
fixedOrder = 'quadratic'; %fixed order of interpolation
converged = false;
convergenceData = []; % Stores [MeshSize, MaxVonMisesStress, MaxDisplacement]

for h = meshSizes
    structuralModel = createpde('structural', 'static-solid'); % Define Structural Model
    geometryFromMesh(structuralModel, vertices', faces');
    structuralProperties(structuralModel, 'YoungsModulus', 200e9, ...
        'PoissonsRatio', 0.3, 'MassDensity', 7850);

    mesh = generateMesh(structuralModel, 'Hmax', h, 'GeometricOrder', fixedOrder); % Generate Mesh
    
    fixedFaces = 5:10;
    structuralBC(structuralModel, 'Face', fixedFaces , 'Constraint', 'fixed'); % Apply Boundary Conditions

    loadMagnitude = 100; % Uniform External load in N/m^2
    faceIndex = 4; % Label of top surface
    structuralBoundaryLoad(structuralModel, 'Face', faceIndex, 'Pressure', loadMagnitude); % Apply Loading Conditions

    g = 9.81; % Acceleration due to gravity (m/s^2)
    gravityLoad = [0; -g; 0]; % Gravity in the -Y direction
    structuralBodyLoad(structuralModel, 'GravitationalAcceleration', gravityLoad); % Apply Self-Weight

    results = solve(structuralModel); % Solve the FEA Model

    vonMisesStress = sqrt(results.Stress.sxx.^2 - results.Stress.sxx .* results.Stress.syy + ...
        results.Stress.syy.^2 + 3 * results.Stress.sxy.^2);
    maxVonMisesStress = max(vonMisesStress); % Compute Maximum Von Mises Stress

    totalDisplacement = sqrt(results.Displacement.ux.^2 + ...
                             results.Displacement.uy.^2 + ...
                             results.Displacement.uz.^2);
    maxDisplacement = max(totalDisplacement); % Compute Maximum Displacement

    convergenceData = [convergenceData; struct('MeshSize', h, ...
        'MaxVonMisesStress', maxVonMisesStress, 'MaxDisplacement', maxDisplacement)];

    fprintf('h = %.3f -> Max Von Mises Stress = %.2f MPa, Max Displacement = %.6f m\n', ...
        h, maxVonMisesStress / 1e6, maxDisplacement); % Display iteration results
end

fprintf('Optimal Mesh Size for a Quadratic Order of Interpolation: %.3f (Smallest Mesh Size)\n', optimalMeshSize); % Display Final Results

% Plot Convergence
figure;
plot([convergenceData.MeshSize], [convergenceData.MaxVonMisesStress] / 1e6, '-o');
xlabel('Mesh Size (Hmax)');
ylabel('Max Von Mises Stress (MPa)');
title('Von Mises Stress vs. Mesh Size');
grid on;

figure;
plot([convergenceData.MeshSize], [convergenceData.MaxDisplacement], '-o');
xlabel('Mesh Size (Hmax)');
ylabel('Max Displacement (m)');
title('Displacement vs. Mesh Size');
grid on;
%% Patch Test with Simple Rectangular Geometry
L = 2; % Side length of the cube
gm = multicuboid(L, L, L); % Define a Simple 3D Rectangular Geometry

structuralModel = createpde('structural', 'static-solid'); % Create a Structural Model
structuralModel.Geometry = gm;

figure; % Plot Geometry
pdegplot(structuralModel);
title('Rectangular Geometry Visualization');
xlabel('X'); ylabel('Y'); zlabel('Z');
axis equal;
grid on;

figure; % Plot Faces
pdegplot(structuralModel, 'FaceLabels', 'on');
title('Rectangular Geometry with Face Labels');
xlabel('X'); ylabel('Y'); zlabel('Z');
axis equal;
grid on;

meshSize = 0.5; % Mesh size for patch test
generateMesh(structuralModel, 'Hmax', meshSize); % Generate Mesh
figure; % Plot Meshed Geometry
pdemesh(structuralModel);
title('Meshed Geometry');
xlabel('X'); ylabel('Y'); zlabel('Z');
axis equal;
grid on;

structuralProperties(structuralModel, 'YoungsModulus', 200e9, 'PoissonsRatio', 0.3, 'MassDensity', 7850); % Define Material Properties
U_analytical = @(location, state) [2 * location.x'; 3 * location.y'; sqrt(5) * location.z']; % Define the analytical solution for displacement
structuralBC(structuralModel, 'Face', [1, 2, 3, 4, 5, 6], 'Displacement', U_analytical); % Apply boundary conditions
results = solve(structuralModel); % Solve the Model

% Extract FEM displacement solution
FEMDisplacement = sqrt(results.Displacement.ux.^2 + ...
                       results.Displacement.uy.^2 + ...
                       results.Displacement.uz.^2);

% Analytical displacement at nodal locations
nodes = structuralModel.Mesh.Nodes;
x = nodes(1, :)';
y = nodes(2, :)';
z = nodes(3, :)';
AnalyticalDisplacement = sqrt((2 * x).^2 + (3 * y).^2 + (sqrt(5) * z).^2);

figure; % Plot FEM displacement in the X-direction
pdeplot3D(structuralModel, 'ColorMapData', results.Displacement.ux);
title('FEM Displacement in X-Direction (u_x)');
colorbar;
xlabel('X'); ylabel('Y'); zlabel('Z');

figure; % Plot FEM displacement in the Y-direction
pdeplot3D(structuralModel, 'ColorMapData', results.Displacement.uy);
title('FEM Displacement in Y-Direction (u_y)');
colorbar;
xlabel('X'); ylabel('Y'); zlabel('Z');

figure; % Plot FEM displacement in the Z-direction
pdeplot3D(structuralModel, 'ColorMapData', results.Displacement.uz);
title('FEM Displacement in Z-Direction (u_z)');
colorbar;
xlabel('X'); ylabel('Y'); zlabel('Z');

disp('\nNodal Comparison of Analytical vs FEM Displacements from Patch Test:\n');
disp(table(AnalyticalDisplacement, FEMDisplacement)); % Compare FEM and Analytical displacements at nodal locations
%% Test Different Steel Grades with Verified Setup
steelGrades = {'Mild Steel', 'High Strength Steel', 'Stainless Steel', 'Tool Steel'}; % Selected Steel Grades
yieldStrengths = [250e6, 500e6, 300e6, 700e6]; % Yield strengths in Pascals
FoS = 1.5; % Factor of Safety

structuralModel = createpde('structural', 'static-solid'); % Define Structural Model
geometryFromMesh(structuralModel, vertices', faces');
structuralProperties(structuralModel, 'YoungsModulus', 200e9, ...
    'PoissonsRatio', 0.3, 'MassDensity', 7850);

structuralBC(structuralModel, 'Face', fixedFaces, 'Constraint', 'fixed'); % Apply Boundary Conditions
structuralBoundaryLoad(structuralModel, 'Face', faceIndex, 'Pressure', loadMagnitude); % Apply Loading Conditions
structuralBodyLoad(structuralModel, 'GravitationalAcceleration', gravityLoad); % Apply Self-Weight

mesh = generateMesh(structuralModel, 'Hmax', optimalMeshSize, 'GeometricOrder', fixedOrder); % Generate Optimal Mesh
results = solve(structuralModel); % Solve the FEA Model

% Compute Maximum Displacement
totalDisplacement = sqrt(results.Displacement.ux.^2 + ...
                         results.Displacement.uy.^2 + ...
                         results.Displacement.uz.^2);
maxDisplacement = max(totalDisplacement);

% Displacement Safety Check
allowableDisplacement = spanLength / 360; % Allowable Displacement Based on L/360
isDisplacementSafe = maxDisplacement <= allowableDisplacement;
if ~isDisplacementSafe
    warning('\nMaximum displacement %.6f m exceeds allowable displacement of %.6f m. Geometry is UNSAFE for displacement.\n', ...
        maxDisplacement, allowableDisplacement);
else
    fprintf('\nMaximum displacement %.6f m is within allowable displacement of %.6f m. Geometry is SAFE for displacement.\n', ...
        maxDisplacement, allowableDisplacement);
end

figure; % Plot the displacement distribution
pdeplot3D(structuralModel, 'ColorMapData', totalDisplacement);
title('FEA Displacement Distribution');
xlabel('X'); ylabel('Y'); zlabel('Z');
colorbar;
minValue = 0; % Minimum displacement value
maxValue = max(totalDisplacement); % Maximum displacement value
clim([minValue, maxValue]); % Set specific color bar limits for visualization

% Compute Maximum Von Mises Stress
vonMisesStress = sqrt(results.Stress.sxx.^2 - results.Stress.sxx .* results.Stress.syy + ...
    results.Stress.syy.^2 + 3 * results.Stress.sxy.^2);
maxVonMisesStress = max(vonMisesStress);

resultsTable = []; % Results Storage

for gradeIndex = 1:length(steelGrades) % Loop Over Steel Grades for Safety Checks
    grade = steelGrades{gradeIndex};
    yieldStrength = yieldStrengths(gradeIndex);
    allowableStress = yieldStrength / FoS;
   
    isStressSafe = maxVonMisesStress <= allowableStress;
    safetyStatus = "SAFE";
    if ~isStressSafe
        safetyStatus = "UNSAFE";
    end

    resultsTable = [resultsTable; struct('SteelGrade', grade, 'AllowableStress', allowableStress, ...
        'SafetyStatus', safetyStatus)];
end

figure; % Plot the stress distribution
pdeplot3D(structuralModel, 'ColorMapData', vonMisesStress);
title('FEA Stress Distribution (Von Mises)');
xlabel('X'); ylabel('Y'); zlabel('Z');
colorbar;
minValue = 0; % Minimum Stress value
maxValue = max(vonMisesStress); % Maximum Stress value
clim([minValue, maxValue]); % Set specific color bar limits for visualization

resultsTable = struct2table(resultsTable); % Convert resultsTable from struct array to table

fprintf('Testing different steel grades using the optimal model (h = %.3f, p = %s)...\n', ...
    optimalMeshSize, fixedOrder);

fprintf('Summary of Results: For a maximum Von Mises Stress of %.2f MPa;\n', maxVonMisesStress / 1e6); % Display Final Results
for i = 1:height(resultsTable)
    fprintf('Steel: %s, Allowable Stress: %.2f MPa, Status: %s\n', ...
        resultsTable.SteelGrade{i}, resultsTable.AllowableStress(i) / 1e6, ...
        resultsTable.SafetyStatus{i});
end