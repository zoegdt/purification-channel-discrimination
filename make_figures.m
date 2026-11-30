function make_figures(outputDirectory)
%MAKE_FIGURES Solve all 50 instances and export Supplemental Figures S5-S7.
if nargin == 0
    outputDirectory = fullfile(fileparts(mfilename('fullpath')),'output');
end
results = solve_points();
plot_figures(results,outputDirectory);
end
